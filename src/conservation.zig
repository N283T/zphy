//! Site-wise evolutionary conservation analysis:
//!   - Shannon entropy (bits and normalized [0, 1] conservation score)
//!   - Jensen-Shannon divergence (Capra & Singh 2007, Bioinformatics 23:1875-1882)
//!     with optional Henikoff (1994) position-based sequence weighting
//!   - Empirical-Bayes discrete Gamma (+G4) posterior site rate (Rate4Site-style;
//!     Pupko et al. 2002, Bioinformatics 18:S71-S77)

const std = @import("std");
const alpha = @import("alphabet.zig");
const models = @import("models.zig");
const newick = @import("newick.zig");
const dist = @import("dist.zig");
const nj = @import("nj.zig");
const ml = @import("ml.zig");
const Allocator = std.mem.Allocator;

pub const BackgroundKind = enum {
    lg,
    wag,
    jtt,
    uniform,

    pub fn parse(s: []const u8) ?BackgroundKind {
        if (std.ascii.eqlIgnoreCase(s, "lg") or std.ascii.eqlIgnoreCase(s, "blosum62")) return .lg;
        if (std.ascii.eqlIgnoreCase(s, "wag")) return .wag;
        if (std.ascii.eqlIgnoreCase(s, "jtt")) return .jtt;
        if (std.ascii.eqlIgnoreCase(s, "uniform")) return .uniform;
        return null;
    }
};

pub const SiteScore = struct {
    site: usize,
    consensus: u8,
    gap_frac: f64,
    entropy_bits: f64,
    entropy_cons: f64,
    jsd: f64,
    jsd_weighted: f64,
    eb_rate: ?f64,
    eb_zscore: ?f64,
};

pub const ConservationOptions = struct {
    use_henikoff_weights: bool = true,
    background: BackgroundKind = .lg,
    compute_eb_rate: bool = false,
    tree: ?*newick.Tree = null,
    model: models.ModelKind = .lg,
    n_cats: usize = 4,
    gamma_alpha: f64 = 0.5,
    n_threads: usize = 0,
};

pub const ConservationResult = struct {
    allocator: Allocator,
    sites: []SiteScore,
    alpha_shape: ?f64,

    pub fn deinit(self: *ConservationResult) void {
        self.allocator.free(self.sites);
        self.* = undefined;
    }

    pub fn writeTsv(self: *const ConservationResult, w: *std.Io.Writer) !void {
        try w.writeAll("site\tconsensus\tgap_frac\tentropy_bits\tentropy_cons\tjsd\tjsd_gap_weighted\teb_rate\teb_zscore\n");
        for (self.sites) |s| {
            try w.print("{d}\t{c}\t{d:.6}\t{d:.6}\t{d:.6}\t{d:.6}\t{d:.6}\t", .{
                s.site + 1,
                s.consensus,
                s.gap_frac,
                s.entropy_bits,
                s.entropy_cons,
                s.jsd,
                s.jsd_weighted,
            });
            if (s.eb_rate) |r| {
                try w.print("{d:.6}\t", .{r});
            } else {
                try w.writeAll("NA\t");
            }
            if (s.eb_zscore) |z| {
                try w.print("{d:.6}\n", .{z});
            } else {
                try w.writeAll("NA\n");
            }
        }
    }
};

/// Henikoff & Henikoff (1994) position-based sequence weights, normalized to sum to `n_taxa`.
pub fn henikoffWeights(allocator: Allocator, msa: *const alpha.Msa) ![]f64 {
    const n = msa.n_taxa;
    const l = msa.n_sites;
    const k = msa.alphabet.numStates();
    const w = try allocator.alloc(f64, n);
    @memset(w, 0.0);
    if (n == 0 or l == 0) return w;

    var counts: [models.max_states]usize = undefined;
    for (0..l) |site| {
        @memset(counts[0..k], 0);
        var distinct: usize = 0;
        for (0..n) |t| {
            const st = msa.states[t * l + site];
            if (st < k) {
                if (counts[st] == 0) distinct += 1;
                counts[st] += 1;
            }
        }
        if (distinct == 0) continue;
        const df: f64 = @floatFromInt(distinct);
        for (0..n) |t| {
            const st = msa.states[t * l + site];
            if (st < k) {
                w[t] += 1.0 / (df * @as(f64, @floatFromInt(counts[st])));
            }
        }
    }

    var sum: f64 = 0.0;
    for (w) |x| sum += x;
    if (sum > 0.0) {
        const scale = @as(f64, @floatFromInt(n)) / sum;
        for (w) |*x| x.* *= scale;
    } else {
        for (w) |*x| x.* = 1.0;
    }
    return w;
}

fn fillBackground(msa_alpha: alpha.Alphabet, kind: BackgroundKind, out: []f64) void {
    const k = msa_alpha.numStates();
    if (msa_alpha == .dna or kind == .uniform) {
        for (0..k) |i| out[i] = 1.0 / @as(f64, @floatFromInt(k));
        return;
    }
    const src = switch (kind) {
        .lg => &models.lg_pi,
        .wag => &models.wag_pi,
        .jtt => &models.jtt_pi,
        .uniform => unreachable,
    };
    var sum: f64 = 0.0;
    for (0..20) |i| {
        out[i] = src[i];
        sum += src[i];
    }
    for (0..20) |i| out[i] /= sum;
}

fn logSumExp(vals: []const f64) f64 {
    var m: f64 = -std.math.inf(f64);
    for (vals) |x| {
        if (x > m) m = x;
    }
    if (!std.math.isFinite(m)) return m;
    var s: f64 = 0.0;
    for (vals) |x| s += @exp(x - m);
    return m + @log(s);
}

pub fn analyzeConservation(
    allocator: Allocator,
    msa: *const alpha.Msa,
    opts: ConservationOptions,
) !ConservationResult {
    const n = msa.n_taxa;
    const l = msa.n_sites;
    const k = msa.alphabet.numStates();

    const seq_w = if (opts.use_henikoff_weights)
        try henikoffWeights(allocator, msa)
    else blk: {
        const uw = try allocator.alloc(f64, n);
        for (uw) |*x| x.* = 1.0;
        break :blk uw;
    };
    defer allocator.free(seq_w);

    var bg: [models.max_states]f64 = @splat(0.0);
    fillBackground(msa.alphabet, opts.background, bg[0..k]);

    const sites = try allocator.alloc(SiteScore, l);
    errdefer allocator.free(sites);

    const log2_k = @log2(@as(f64, @floatFromInt(k)));
    var freq: [models.max_states]f64 = undefined;

    for (0..l) |site| {
        @memset(freq[0..k], 0.0);
        var w_valid: f64 = 0.0;
        var w_total: f64 = 0.0;
        var gap_count: usize = 0;

        for (0..n) |t| {
            const wt = seq_w[t];
            w_total += wt;
            const st = msa.states[t * l + site];
            if (st < k) {
                freq[st] += wt;
                w_valid += wt;
            } else {
                gap_count += 1;
            }
        }

        const gap_frac = if (n > 0) @as(f64, @floatFromInt(gap_count)) / @as(f64, @floatFromInt(n)) else 1.0;
        var consensus: u8 = '-';
        var best_f: f64 = -1.0;
        var h_bits: f64 = 0.0;
        var jsd: f64 = 0.0;

        if (w_valid > 0.0) {
            for (0..k) |a| {
                const pa = freq[a] / w_valid;
                if (pa > best_f) {
                    best_f = pa;
                    consensus = msa.alphabet.stateChar(a);
                }
                if (pa > 0.0) {
                    h_bits -= pa * @log2(pa);
                }
                // Capra & Singh (2007) Jensen-Shannon divergence (base-2, bounded in [0, 1]).
                const qa = bg[a];
                const ma = 0.5 * (pa + qa);
                if (pa > 0.0 and ma > 0.0) jsd += 0.5 * pa * @log2(pa / ma);
                if (qa > 0.0 and ma > 0.0) jsd += 0.5 * qa * @log2(qa / ma);
            }
            jsd = std.math.clamp(jsd, 0.0, 1.0);
        }

        const h_cons = if (w_valid > 0.0 and log2_k > 0.0)
            std.math.clamp(1.0 - h_bits / log2_k, 0.0, 1.0)
        else
            0.0;

        sites[site] = .{
            .site = site,
            .consensus = consensus,
            .gap_frac = gap_frac,
            .entropy_bits = h_bits,
            .entropy_cons = h_cons,
            .jsd = jsd,
            .jsd_weighted = jsd * (1.0 - gap_frac),
            .eb_rate = null,
            .eb_zscore = null,
        };
    }

    var fitted_alpha: ?f64 = null;
    if (opts.compute_eb_rate and n >= 3) {
        var owned_tree: ?newick.Tree = null;
        defer if (owned_tree) |*tr| tr.deinit();

        const tree_ptr: *newick.Tree = if (opts.tree) |tp| tp else blk: {
            const dmodel = dist.DistModel.defaultForAlphabet(msa.alphabet);
            var dm = try dist.computeDistanceMatrix(allocator, msa, dmodel, opts.n_threads);
            defer dm.deinit();
            owned_tree = try nj.buildDistanceTree(allocator, &dm, .bionj, false);
            break :blk &owned_tree.?;
        };

        var patterns = try alpha.SitePatterns.build(allocator, msa);
        defer patterns.deinit();

        const sm = models.SubstModel.init(opts.model, .{});
        const nc = std.math.clamp(opts.n_cats, 1, models.max_cats);
        var eval = try ml.Evaluator.init(allocator, tree_ptr, msa, &patterns, sm, nc, opts.gamma_alpha);
        defer eval.deinit();

        // Quick alpha optimization if requested / more than 1 category.
        if (nc > 1) {
            var lo = @log(@as(f64, 0.05));
            var hi = @log(@as(f64, 15.0));
            const phi: f64 = (@sqrt(5.0) - 1.0) / 2.0;
            var x1 = hi - phi * (hi - lo);
            var x2 = lo + phi * (hi - lo);
            eval.setGammaAlpha(@exp(x1));
            var f1 = try eval.logLikelihood();
            eval.setGammaAlpha(@exp(x2));
            var f2 = try eval.logLikelihood();
            for (0..10) |_| {
                if (f1 > f2) {
                    hi = x2;
                    x2 = x1;
                    f2 = f1;
                    x1 = hi - phi * (hi - lo);
                    eval.setGammaAlpha(@exp(x1));
                    f1 = try eval.logLikelihood();
                } else {
                    lo = x1;
                    x1 = x2;
                    f1 = f2;
                    x2 = lo + phi * (hi - lo);
                    eval.setGammaAlpha(@exp(x2));
                    f2 = try eval.logLikelihood();
                }
            }
            eval.setGammaAlpha(@exp(0.5 * (lo + hi)));
        }
        fitted_alpha = eval.alpha_shape;

        const cat_lls = try allocator.alloc(f64, patterns.n_patterns * nc);
        defer allocator.free(cat_lls);
        try eval.computeSiteCategoryLogLikes(cat_lls);

        const pat_rates = try allocator.alloc(f64, patterns.n_patterns);
        defer allocator.free(pat_rates);
        for (0..patterns.n_patterns) |p| {
            const slice = cat_lls[p * nc .. (p + 1) * nc];
            const lse = logSumExp(slice);
            var er: f64 = 0.0;
            for (0..nc) |c| {
                er += @exp(slice[c] - lse) * eval.rates[c];
            }
            pat_rates[p] = er;
        }

        var mean: f64 = 0.0;
        for (0..l) |s| {
            const r = pat_rates[patterns.site_to_pattern[s]];
            sites[s].eb_rate = r;
            mean += r;
        }
        mean /= @as(f64, @floatFromInt(l));
        var var_sum: f64 = 0.0;
        for (0..l) |s| {
            const d = sites[s].eb_rate.? - mean;
            var_sum += d * d;
        }
        const std_dev = @sqrt(var_sum / @as(f64, @floatFromInt(l)));
        for (0..l) |s| {
            sites[s].eb_zscore = if (std_dev > 1e-12) (sites[s].eb_rate.? - mean) / std_dev else 0.0;
        }
    }

    return .{
        .allocator = allocator,
        .sites = sites,
        .alpha_shape = fitted_alpha,
    };
}

test "conservation scores distinguish invariant vs variable columns" {
    const alloc = std.testing.allocator;
    // Column 0: strictly invariant (A,A,A,A)
    // Column 1: maximally varied (A,C,D,E)
    // Column 2: invariant with 50% gaps (W,W,-,-)
    const fasta =
        ">s1\nAAW\n" ++
        ">s2\nACW\n" ++
        ">s3\nAD-\n" ++
        ">s4\nAE-\n";
    var msa = try alpha.parseMsaBytes(alloc, fasta, "c.fa", .protein);
    defer msa.deinit();

    var res = try analyzeConservation(alloc, &msa, .{
        .use_henikoff_weights = false,
        .background = .lg,
        .compute_eb_rate = true,
        .model = .lg,
        .n_cats = 4,
    });
    defer res.deinit();

    try std.testing.expectApproxEqAbs(@as(f64, 0.0), res.sites[0].entropy_bits, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), res.sites[0].entropy_cons, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 2.0), res.sites[1].entropy_bits, 1e-12);
    try std.testing.expect(res.sites[0].jsd > res.sites[1].jsd);
    try std.testing.expectApproxEqAbs(res.sites[2].jsd * 0.5, res.sites[2].jsd_weighted, 1e-12);
    // Invariant site should have lower EB posterior rate than variable site.
    try std.testing.expect(res.sites[0].eb_rate.? < res.sites[1].eb_rate.?);
}
