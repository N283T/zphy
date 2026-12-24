//! Multi-threaded SIMD pairwise evolutionary distance matrix estimation.
//!
//! Supported models:
//!   - Protein: pdist, poisson, kimura (Kimura 1983), lg/wag/jtt (ML pairwise)
//!   - DNA:     pdist, jc69 (Jukes-Cantor 1969), k2p (Kimura 1980), tn93 (Tamura-Nei 1993)

const std = @import("std");
const commons = @import("zbiokit_commons");
const alpha = @import("alphabet.zig");
const models = @import("models.zig");
const Allocator = std.mem.Allocator;

pub const DistModel = enum {
    pdist,
    poisson,
    kimura,
    lg,
    wag,
    jtt,
    jc69,
    k2p,
    tn93,

    pub fn parse(s: []const u8) ?DistModel {
        if (std.ascii.eqlIgnoreCase(s, "pdist") or std.ascii.eqlIgnoreCase(s, "p")) return .pdist;
        if (std.ascii.eqlIgnoreCase(s, "poisson")) return .poisson;
        if (std.ascii.eqlIgnoreCase(s, "kimura")) return .kimura;
        if (std.ascii.eqlIgnoreCase(s, "lg")) return .lg;
        if (std.ascii.eqlIgnoreCase(s, "wag")) return .wag;
        if (std.ascii.eqlIgnoreCase(s, "jtt")) return .jtt;
        if (std.ascii.eqlIgnoreCase(s, "jc69") or std.ascii.eqlIgnoreCase(s, "jc")) return .jc69;
        if (std.ascii.eqlIgnoreCase(s, "k2p") or std.ascii.eqlIgnoreCase(s, "k80")) return .k2p;
        if (std.ascii.eqlIgnoreCase(s, "tn93") or std.ascii.eqlIgnoreCase(s, "tn")) return .tn93;
        return null;
    }

    pub fn defaultForAlphabet(a: alpha.Alphabet) DistModel {
        return switch (a) {
            .protein => .kimura,
            .dna => .k2p,
        };
    }

    pub fn name(self: DistModel) []const u8 {
        return switch (self) {
            .pdist => "pdist",
            .poisson => "poisson",
            .kimura => "kimura",
            .lg => "LG-ML",
            .wag => "WAG-ML",
            .jtt => "JTT-ML",
            .jc69 => "JC69",
            .k2p => "K2P",
            .tn93 => "TN93",
        };
    }
};

pub const DistanceMatrix = struct {
    allocator: Allocator,
    n: usize,
    names: [][]u8,
    /// Full symmetric row-major matrix of size `n * n`.
    data: []f64,

    pub fn deinit(self: *DistanceMatrix) void {
        for (self.names) |nm| self.allocator.free(nm);
        self.allocator.free(self.names);
        self.allocator.free(self.data);
        self.* = undefined;
    }

    pub fn get(self: *const DistanceMatrix, i: usize, j: usize) f64 {
        return self.data[i * self.n + j];
    }

    pub fn set(self: *DistanceMatrix, i: usize, j: usize, v: f64) void {
        self.data[i * self.n + j] = v;
        self.data[j * self.n + i] = v;
    }

    pub fn writePhylip(self: *const DistanceMatrix, w: *std.Io.Writer) !void {
        try w.print("{d}\n", .{self.n});
        for (0..self.n) |i| {
            try w.print("{s}", .{self.names[i]});
            for (0..self.n) |j| {
                try w.print("\t{d:.8}", .{self.get(i, j)});
            }
            try w.writeByte('\n');
        }
    }
};

const max_dist: f64 = 10.0;

/// SIMD count of valid (non-gap) sites and mismatches between two encoded sequences.
fn countMatchesSimd(a: []const u8, b: []const u8, k: u8) struct { valid: usize, diff: usize } {
    const VecLen = 16;
    const Vec = @Vector(VecLen, u8);
    const kv: Vec = @splat(k);
    var valid: usize = 0;
    var diff: usize = 0;
    var i: usize = 0;
    while (i + VecLen <= a.len) : (i += VecLen) {
        const va: Vec = a[i..][0..VecLen].*;
        const vb: Vec = b[i..][0..VecLen].*;
        const ok = (va < kv) & (vb < kv);
        const ne = ok & (va != vb);
        valid += @popCount(commons.simd.boolMaskToInt(VecLen, ok));
        diff += @popCount(commons.simd.boolMaskToInt(VecLen, ne));
    }
    while (i < a.len) : (i += 1) {
        if (a[i] < k and b[i] < k) {
            valid += 1;
            if (a[i] != b[i]) diff += 1;
        }
    }
    return .{ .valid = valid, .diff = diff };
}

fn pairwisePdist(a: []const u8, b: []const u8, k: u8) f64 {
    const c = countMatchesSimd(a, b, k);
    if (c.valid == 0) return 1.0;
    return @as(f64, @floatFromInt(c.diff)) / @as(f64, @floatFromInt(c.valid));
}

fn pairwisePoisson(a: []const u8, b: []const u8) f64 {
    const p = pairwisePdist(a, b, 20);
    if (p <= 0.0) return 0.0;
    if (p >= 19.0 / 20.0) return max_dist;
    return @min(max_dist, -@log(1.0 - p));
}

fn pairwiseKimuraProtein(a: []const u8, b: []const u8) f64 {
    const p = pairwisePdist(a, b, 20);
    if (p <= 0.0) return 0.0;
    const inner = 1.0 - p - 0.2 * p * p;
    if (inner <= 1e-12) return max_dist;
    return @min(max_dist, -@log(inner));
}

fn pairwiseJc69(a: []const u8, b: []const u8) f64 {
    const p = pairwisePdist(a, b, 4);
    if (p <= 0.0) return 0.0;
    const inner = 1.0 - (4.0 / 3.0) * p;
    if (inner <= 1e-12) return max_dist;
    return @min(max_dist, -0.75 * @log(inner));
}

fn pairwiseK2p(a: []const u8, b: []const u8) f64 {
    var valid: usize = 0;
    var ts: usize = 0;
    var tv: usize = 0;
    for (a, b) |ca, cb| {
        if (ca >= 4 or cb >= 4) continue;
        valid += 1;
        if (ca == cb) continue;
        const is_ts = (ca == 0 and cb == 2) or (ca == 2 and cb == 0) or (ca == 1 and cb == 3) or (ca == 3 and cb == 1);
        if (is_ts) ts += 1 else tv += 1;
    }
    if (valid == 0) return max_dist;
    if (ts == 0 and tv == 0) return 0.0;
    const vf: f64 = @floatFromInt(valid);
    const p: f64 = @as(f64, @floatFromInt(ts)) / vf;
    const q: f64 = @as(f64, @floatFromInt(tv)) / vf;
    const a_term = 1.0 - 2.0 * p - q;
    const b_term = 1.0 - 2.0 * q;
    if (a_term <= 1e-12 or b_term <= 1e-12) return max_dist;
    return @min(max_dist, -0.5 * @log(a_term) - 0.25 * @log(b_term));
}

fn pairwiseTn93(a: []const u8, b: []const u8) f64 {
    var valid: usize = 0;
    var ts_r: usize = 0; // A<->G (0,2)
    var ts_y: usize = 0; // C<->T (1,3)
    var tv: usize = 0;
    var cnt: [4]usize = .{ 0, 0, 0, 0 };
    for (a, b) |ca, cb| {
        if (ca >= 4 or cb >= 4) continue;
        valid += 1;
        cnt[ca] += 1;
        cnt[cb] += 1;
        if (ca == cb) continue;
        if ((ca == 0 and cb == 2) or (ca == 2 and cb == 0)) {
            ts_r += 1;
        } else if ((ca == 1 and cb == 3) or (ca == 3 and cb == 1)) {
            ts_y += 1;
        } else {
            tv += 1;
        }
    }
    if (valid == 0) return max_dist;
    if (ts_r == 0 and ts_y == 0 and tv == 0) return 0.0;
    const vf: f64 = @floatFromInt(valid);
    const gA = @as(f64, @floatFromInt(cnt[0])) / (2.0 * vf);
    const gC = @as(f64, @floatFromInt(cnt[1])) / (2.0 * vf);
    const gG = @as(f64, @floatFromInt(cnt[2])) / (2.0 * vf);
    const gT = @as(f64, @floatFromInt(cnt[3])) / (2.0 * vf);
    const gR = gA + gG;
    const gY = gC + gT;
    if (gA <= 0 or gC <= 0 or gG <= 0 or gT <= 0 or gR <= 0 or gY <= 0) {
        return pairwiseK2p(a, b);
    }
    const p1 = @as(f64, @floatFromInt(ts_r)) / vf;
    const p2 = @as(f64, @floatFromInt(ts_y)) / vf;
    const q = @as(f64, @floatFromInt(tv)) / vf;

    const c1 = 1.0 - (gR * p1) / (2.0 * gA * gG) - q / (2.0 * gR);
    const c2 = 1.0 - (gY * p2) / (2.0 * gC * gT) - q / (2.0 * gY);
    const c3 = 1.0 - q / (2.0 * gR * gY);
    if (c1 <= 1e-12 or c2 <= 1e-12 or c3 <= 1e-12) {
        return pairwiseK2p(a, b);
    }
    const d = -2.0 * (gA * gG / gR) * @log(c1) -
        2.0 * (gC * gT / gY) * @log(c2) -
        2.0 * (gR * gY - (gA * gG * gY / gR) - (gC * gT * gR / gY)) * @log(c3);
    if (!std.math.isFinite(d) or d < 0.0) return 0.0;
    return @min(max_dist, d);
}

fn pairwiseMlProtein(a: []const u8, b: []const u8, model: *const models.SubstModel) f64 {
    const k = model.k;
    var counts: [400]u32 = @splat(0);
    var valid: usize = 0;
    var diff: usize = 0;
    for (a, b) |ca, cb| {
        if (ca >= k or cb >= k) continue;
        counts[@as(usize, ca) * k + @as(usize, cb)] += 1;
        valid += 1;
        if (ca != cb) diff += 1;
    }
    if (valid == 0) return max_dist;
    if (diff == 0) return 0.0;

    // Symmetrize non-zero count entries for fast logL evaluation.
    var nz_i: [400]u8 = undefined;
    var nz_j: [400]u8 = undefined;
    var nz_w: [400]f64 = undefined;
    var n_nz: usize = 0;
    for (0..k) |i| {
        const d_cnt = counts[i * k + i];
        if (d_cnt > 0) {
            nz_i[n_nz] = @intCast(i);
            nz_j[n_nz] = @intCast(i);
            nz_w[n_nz] = @floatFromInt(d_cnt);
            n_nz += 1;
        }
        for (i + 1..k) |j| {
            const c = counts[i * k + j] + counts[j * k + i];
            if (c > 0) {
                nz_i[n_nz] = @intCast(i);
                nz_j[n_nz] = @intCast(j);
                nz_w[n_nz] = @floatFromInt(c);
                n_nz += 1;
            }
        }
    }

    const evalNegLl = struct {
        fn call(m: *const models.SubstModel, t: f64, ni: []const u8, nj: []const u8, nw: []const f64) f64 {
            var p: [400]f64 = undefined;
            m.transitionMatrix(t, &p);
            const kk = m.k;
            var ll: f64 = 0.0;
            for (ni, nj, nw) |i, j, w| {
                const prob = @max(1e-300, p[@as(usize, i) * kk + @as(usize, j)]);
                ll += w * @log(prob);
            }
            return -ll;
        }
    }.call;

    // Golden-section search over [1e-6, max_dist] around initial Kimura guess.
    const ax: f64 = 1e-6;
    var bx: f64 = std.math.clamp(pairwiseKimuraProtein(a, b), 0.01, max_dist * 0.5);
    var cx: f64 = @min(max_dist, @max(0.5, bx * 3.0));
    if (bx <= ax) bx = 0.05;
    if (cx <= bx) cx = max_dist;

    const invphi: f64 = (@sqrt(5.0) - 1.0) / 2.0;
    var lo = ax;
    var hi = cx;
    var x1 = hi - invphi * (hi - lo);
    var x2 = lo + invphi * (hi - lo);
    var f1 = evalNegLl(model, x1, nz_i[0..n_nz], nz_j[0..n_nz], nz_w[0..n_nz]);
    var f2 = evalNegLl(model, x2, nz_i[0..n_nz], nz_j[0..n_nz], nz_w[0..n_nz]);

    for (0..45) |_| {
        if (hi - lo < 1e-6 * (1.0 + 0.5 * (lo + hi))) break;
        if (f1 < f2) {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - invphi * (hi - lo);
            f1 = evalNegLl(model, x1, nz_i[0..n_nz], nz_j[0..n_nz], nz_w[0..n_nz]);
        } else {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + invphi * (hi - lo);
            f2 = evalNegLl(model, x2, nz_i[0..n_nz], nz_j[0..n_nz], nz_w[0..n_nz]);
        }
    }
    return 0.5 * (lo + hi);
}

pub fn computeDistanceMatrix(
    allocator: Allocator,
    msa: *const alpha.Msa,
    model: DistModel,
    n_threads: usize,
) !DistanceMatrix {
    const n = msa.n_taxa;
    const names = try allocator.alloc([]u8, n);
    var copied: usize = 0;
    errdefer {
        for (names[0..copied]) |nm| allocator.free(nm);
        allocator.free(names);
    }
    for (0..n) |i| {
        names[i] = try allocator.dupe(u8, msa.names[i]);
        copied += 1;
    }

    const data = try allocator.alloc(f64, n * n);
    errdefer allocator.free(data);
    @memset(data, 0.0);

    var subst_model: ?models.SubstModel = null;
    switch (model) {
        .lg => subst_model = models.SubstModel.init(.lg, .{}),
        .wag => subst_model = models.SubstModel.init(.wag, .{}),
        .jtt => subst_model = models.SubstModel.init(.jtt, .{}),
        else => {},
    }

    const Ctx = struct {
        msa: *const alpha.Msa,
        data: []f64,
        n: usize,
        model: DistModel,
        sm: ?*const models.SubstModel,

        fn work(ctx: @This(), start: usize, end: usize) void {
            const ns = ctx.msa.n_sites;
            const k: u8 = @intCast(ctx.msa.alphabet.numStates());
            for (start..end) |i| {
                const si = ctx.msa.states[i * ns .. (i + 1) * ns];
                for (i + 1..ctx.n) |j| {
                    const sj = ctx.msa.states[j * ns .. (j + 1) * ns];
                    const d = switch (ctx.model) {
                        .pdist => pairwisePdist(si, sj, k),
                        .poisson => pairwisePoisson(si, sj),
                        .kimura => pairwiseKimuraProtein(si, sj),
                        .lg, .wag, .jtt => pairwiseMlProtein(si, sj, ctx.sm.?),
                        .jc69 => pairwiseJc69(si, sj),
                        .k2p => pairwiseK2p(si, sj),
                        .tn93 => pairwiseTn93(si, sj),
                    };
                    ctx.data[i * ctx.n + j] = d;
                    ctx.data[j * ctx.n + i] = d;
                }
            }
        }
    };

    const sm_ptr: ?*const models.SubstModel = if (subst_model) |*s| s else null;
    try commons.thread.parallelForRange(
        allocator,
        n,
        .{ .n_threads = n_threads },
        Ctx{ .msa = msa, .data = data, .n = n, .model = model, .sm = sm_ptr },
        Ctx.work,
    );

    return .{
        .allocator = allocator,
        .n = n,
        .names = names,
        .data = data,
    };
}

test "DNA and protein distance matrix formulas" {
    const fasta =
        ">A\nACGTACGTAC\n" ++
        ">B\nACGTACGTAT\n" ++ // 1 mismatch (C->T transition): p=0.1, q=0
        ">C\nACGTTCGAAC\n"; // 2 mismatches (A->T, T->A transversions): p=0, q=0.2
    var msa = try alpha.parseMsaBytes(std.testing.allocator, fasta, "t.fa", .dna);
    defer msa.deinit();

    var dm_jc = try computeDistanceMatrix(std.testing.allocator, &msa, .jc69, 1);
    defer dm_jc.deinit();
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), dm_jc.get(0, 0), 1e-12);
    try std.testing.expectApproxEqAbs(-0.75 * @log(1.0 - 4.0 * 0.1 / 3.0), dm_jc.get(0, 1), 1e-12);
    try std.testing.expectApproxEqAbs(dm_jc.get(0, 1), dm_jc.get(1, 0), 1e-12);

    var dm_k2p = try computeDistanceMatrix(std.testing.allocator, &msa, .k2p, 2);
    defer dm_k2p.deinit();
    try std.testing.expectApproxEqAbs(-0.5 * @log(1.0 - 0.2), dm_k2p.get(0, 1), 1e-12);

    const pfa =
        ">P1\nACDEFGHIKL\n" ++
        ">P2\nACDEFGHIKM\n" ++
        ">P3\nVWDEFGHIKM\n";
    var pmsa = try alpha.parseMsaBytes(std.testing.allocator, pfa, "p.fa", .protein);
    defer pmsa.deinit();
    var dm_kim = try computeDistanceMatrix(std.testing.allocator, &pmsa, .kimura, 1);
    defer dm_kim.deinit();
    try std.testing.expectApproxEqAbs(-@log(1.0 - 0.1 - 0.2 * 0.01), dm_kim.get(0, 1), 1e-12);
    var dm_lg = try computeDistanceMatrix(std.testing.allocator, &pmsa, .lg, 1);
    defer dm_lg.deinit();
    try std.testing.expect(dm_lg.get(0, 1) > 0.0 and dm_lg.get(0, 2) > dm_lg.get(0, 1));
}
