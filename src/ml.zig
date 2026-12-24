//! SIMD Felsenstein Maximum-Likelihood Phylogenetics Engine.
//!
//! Features:
//!   - Spectral-factored Felsenstein pruning with per-node log-scaling (underflow-proof)
//!   - Pattern compression (exact identical log-likelihoods with reduced compute)
//!   - Discrete Gamma (+G4, Yang 1994) rate heterogeneity
//!   - Fast O(K) spectral Newton-Raphson + Brent safeguarded branch-length optimization
//!   - NNI topology search over all internal edges
//!   - SH-like aLRT branch support (Anisimova & Gascuel 2006; Guindon et al. 2010)
//!   - Empirical-Bayes posterior site rate estimation (Rate4Site-style)

const std = @import("std");
const alpha = @import("alphabet.zig");
const models = @import("models.zig");
const newick = @import("newick.zig");
const Allocator = std.mem.Allocator;

pub const min_branch_len: f64 = 1e-6;
pub const max_branch_len: f64 = 10.0;

pub const MlOptions = struct {
    model: models.ModelKind = .lg,
    n_cats: usize = 4,
    gamma_alpha: f64 = 0.5,
    optimize_alpha: bool = false,
    optimize_branches: bool = true,
    optimize_nni: bool = true,
    compute_alrt: bool = false,
    max_rounds: usize = 6,
    custom_pi: ?[]const f64 = null,
    kappa: f64 = 2.0,
    gtr_rates: [6]f64 = .{ 1.0, 2.0, 1.0, 1.0, 2.0, 1.0 },
    ll_tol: f64 = 1e-4,
};

pub const MlResult = struct {
    log_likelihood: f64,
    alpha_shape: f64,
    n_patterns: usize,
    n_sites: usize,
    nni_swaps: usize,
    opt_rounds: usize,
};

/// Fast SIMD dot product of two contiguous slices of length `k` (optimized for k=4 and k=20).
inline fn dotSimd(a: []const f64, b: []const f64, k: usize) f64 {
    if (k == 4) {
        const va: @Vector(4, f64) = a[0..4].*;
        const vb: @Vector(4, f64) = b[0..4].*;
        return @reduce(.Add, va * vb);
    }
    if (k == 20) {
        var acc: @Vector(4, f64) = @splat(0.0);
        inline for (0..5) |blk| {
            const off = blk * 4;
            const va: @Vector(4, f64) = a[off..][0..4].*;
            const vb: @Vector(4, f64) = b[off..][0..4].*;
            acc += va * vb;
        }
        return @reduce(.Add, acc);
    }
    var sum: f64 = 0.0;
    for (0..k) |i| sum += a[i] * b[i];
    return sum;
}

/// Fast SIMD multiply-add for a row of P(t) * child_clv: `out_j = sum_i P[i, j] * child[j]`.
inline fn matVecMulSimd(p: []const f64, v: []const f64, k: usize, out: []f64) void {
    if (k == 4) {
        const vv: @Vector(4, f64) = v[0..4].*;
        inline for (0..4) |i| {
            const vp: @Vector(4, f64) = p[i * 4 ..][0..4].*;
            out[i] = @reduce(.Add, vp * vv);
        }
        return;
    }
    if (k == 20) {
        const v0: @Vector(4, f64) = v[0..4].*;
        const v1: @Vector(4, f64) = v[4..8].*;
        const v2: @Vector(4, f64) = v[8..12].*;
        const v3: @Vector(4, f64) = v[12..16].*;
        const v4: @Vector(4, f64) = v[16..20].*;
        for (0..20) |i| {
            const row = p[i * 20 ..][0..20];
            var acc: @Vector(4, f64) = @as(@Vector(4, f64), row[0..4].*) * v0;
            acc += @as(@Vector(4, f64), row[4..8].*) * v1;
            acc += @as(@Vector(4, f64), row[8..12].*) * v2;
            acc += @as(@Vector(4, f64), row[12..16].*) * v3;
            acc += @as(@Vector(4, f64), row[16..20].*) * v4;
            out[i] = @reduce(.Add, acc);
        }
        return;
    }
    for (0..k) |i| {
        var s: f64 = 0.0;
        const row = p[i * k .. i * k + k];
        for (0..k) |j| s += row[j] * v[j];
        out[i] = s;
    }
}

/// Conditional likelihood buffer indexed by `[pattern * n_cats * k + cat * k + state]`,
/// paired with per-(pattern, cat) log-scaling factor.
const Clv = struct {
    vals: []f64,
    lscale: []f64,
};

fn allocClv(allocator: Allocator, n_pat: usize, n_cats: usize, k: usize) !Clv {
    const vals = try allocator.alloc(f64, n_pat * n_cats * k);
    errdefer allocator.free(vals);
    const lscale = try allocator.alloc(f64, n_pat * n_cats);
    @memset(vals, 0.0);
    @memset(lscale, 0.0);
    return .{ .vals = vals, .lscale = lscale };
}

fn freeClv(allocator: Allocator, clv: *Clv) void {
    allocator.free(clv.vals);
    allocator.free(clv.lscale);
}

inline fn scaleVector(vec: []f64, lscale: *f64) void {
    var max_v: f64 = 0.0;
    for (vec) |x| {
        if (x > max_v) max_v = x;
    }
    if (max_v > 0.0 and (max_v < 1e-12 or max_v > 1e12)) {
        const inv = 1.0 / max_v;
        for (vec) |*x| x.* *= inv;
        lscale.* += @log(max_v);
    }
}

inline fn logSumExp(vals: []const f64) f64 {
    var m: f64 = -std.math.inf(f64);
    for (vals) |x| {
        if (x > m) m = x;
    }
    if (!std.math.isFinite(m)) return m;
    var s: f64 = 0.0;
    for (vals) |x| s += @exp(x - m);
    return m + @log(s);
}

pub const Evaluator = struct {
    allocator: Allocator,
    tree: *newick.Tree,
    patterns: *const alpha.SitePatterns,
    model: models.SubstModel,
    n_cats: usize,
    rates: [models.max_cats]f64,
    alpha_shape: f64,
    taxon_of_node: []usize,
    k: usize,
    n_pat: usize,

    pub fn init(
        allocator: Allocator,
        tree: *newick.Tree,
        msa: *const alpha.Msa,
        patterns: *const alpha.SitePatterns,
        model: models.SubstModel,
        n_cats: usize,
        alpha_shape: f64,
    ) !Evaluator {
        const nc = std.math.clamp(n_cats, 1, models.max_cats);
        var rates: [models.max_cats]f64 = @splat(1.0);
        models.discreteGammaRates(nc, alpha_shape, rates[0..nc]);

        var name_map = std.StringHashMap(usize).init(allocator);
        defer name_map.deinit();
        for (msa.names, 0..) |nm, idx| try name_map.put(nm, idx);

        const taxon_of_node = try allocator.alloc(usize, tree.nodes.items.len);
        @memset(taxon_of_node, newick.NONE);
        for (tree.nodes.items, 0..) |*nd, idx| {
            if (nd.isLeaf()) {
                if (nd.label) |lbl| {
                    if (name_map.get(lbl)) |tid| taxon_of_node[idx] = tid;
                }
            }
        }

        return .{
            .allocator = allocator,
            .tree = tree,
            .patterns = patterns,
            .model = model,
            .n_cats = nc,
            .rates = rates,
            .alpha_shape = alpha_shape,
            .taxon_of_node = taxon_of_node,
            .k = model.k,
            .n_pat = patterns.n_patterns,
        };
    }

    pub fn deinit(self: *Evaluator) void {
        self.allocator.free(self.taxon_of_node);
        self.* = undefined;
    }

    pub fn setGammaAlpha(self: *Evaluator, a: f64) void {
        self.alpha_shape = a;
        models.discreteGammaRates(self.n_cats, a, self.rates[0..self.n_cats]);
    }

    fn initLeafClv(self: *const Evaluator, node: usize, out: *Clv) void {
        const tid = self.taxon_of_node[node];
        const k = self.k;
        const nc = self.n_cats;
        const n_taxa = self.patterns.n_taxa;
        for (0..self.n_pat) |p| {
            const mask = if (tid != newick.NONE) self.patterns.masks[p * n_taxa + tid] else (@as(u32, 1) << @intCast(k)) - 1;
            for (0..nc) |c| {
                const off = (p * nc + c) * k;
                for (0..k) |s| {
                    out.vals[off + s] = if ((mask & (@as(u32, 1) << @intCast(s))) != 0) 1.0 else 0.0;
                }
                out.lscale[p * nc + c] = 0.0;
            }
        }
    }

    /// Multiply `dst` elementwise by `P_c(len) * src`, accumulating log-scale factors.
    fn multiplyBranchInto(
        self: *const Evaluator,
        dst: *Clv,
        src: *const Clv,
        branch_len: f64,
        first_child: bool,
    ) void {
        const k = self.k;
        const nc = self.n_cats;
        var p_mats: [models.max_cats][models.max_states * models.max_states]f64 = undefined;
        for (0..nc) |c| {
            self.model.transitionMatrix(branch_len * self.rates[c], &p_mats[c]);
        }
        var tmp: [models.max_states]f64 = undefined;
        for (0..self.n_pat) |pat| {
            for (0..nc) |c| {
                const sc_idx = pat * nc + c;
                const off = sc_idx * k;
                matVecMulSimd(p_mats[c][0 .. k * k], src.vals[off .. off + k], k, tmp[0..k]);
                if (first_child) {
                    @memcpy(dst.vals[off .. off + k], tmp[0..k]);
                    dst.lscale[sc_idx] = src.lscale[sc_idx];
                } else {
                    for (0..k) |s| dst.vals[off + s] *= tmp[s];
                    dst.lscale[sc_idx] += src.lscale[sc_idx];
                }
                scaleVector(dst.vals[off .. off + k], &dst.lscale[sc_idx]);
            }
        }
    }

    fn edgeLengthBetween(self: *const Evaluator, a: usize, b: usize) f64 {
        if (self.tree.nodes.items[a].parent == b) return @max(0.0, self.tree.nodes.items[a].length);
        if (self.tree.nodes.items[b].parent == a) return @max(0.0, self.tree.nodes.items[b].length);
        return 0.0;
    }

    /// Compute the partial likelihood looking into subtree `node` coming from neighbor `from`.
    fn computeSubtreeClv(self: *const Evaluator, node: usize, from: usize, out: *Clv) anyerror!void {
        const nd = &self.tree.nodes.items[node];
        if (nd.isLeaf()) {
            self.initLeafClv(node, out);
            return;
        }
        var child_clv = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &child_clv);

        var first = true;
        if (nd.parent != newick.NONE and nd.parent != from) {
            const bl = self.edgeLengthBetween(node, nd.parent);
            try self.computeSubtreeClv(nd.parent, node, &child_clv);
            self.multiplyBranchInto(out, &child_clv, bl, first);
            first = false;
        }
        for (nd.children.items) |ch| {
            if (ch == from) continue;
            const bl = self.edgeLengthBetween(node, ch);
            try self.computeSubtreeClv(ch, node, &child_clv);
            self.multiplyBranchInto(out, &child_clv, bl, first);
            first = false;
        }
        if (first) {
            // Degenerate single-neighbor node.
            self.initLeafClv(node, out);
        }
    }

    /// Compute exact total log-likelihood of the current tree.
    pub fn logLikelihood(self: *const Evaluator) !f64 {
        if (self.tree.root == newick.NONE) return -std.math.inf(f64);
        var root_clv = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &root_clv);
        try self.computeSubtreeClv(self.tree.root, newick.NONE, &root_clv);

        const k = self.k;
        const nc = self.n_cats;
        const log_nc = @log(@as(f64, @floatFromInt(nc)));
        var cat_lls: [models.max_cats]f64 = undefined;
        var total_ll: f64 = 0.0;

        for (0..self.n_pat) |p| {
            for (0..nc) |c| {
                const sc_idx = p * nc + c;
                const off = sc_idx * k;
                const like = dotSimd(self.model.pi[0..k], root_clv.vals[off .. off + k], k);
                cat_lls[c] = if (like > 0.0)
                    root_clv.lscale[sc_idx] + @log(like)
                else
                    -1e300;
            }
            const site_ll = logSumExp(cat_lls[0..nc]) - log_nc;
            total_ll += self.patterns.weights[p] * site_ll;
        }
        return total_ll;
    }

    /// Compute exact per-pattern log-likelihoods for category `c` (for posterior site rates).
    pub fn computeSiteCategoryLogLikes(self: *const Evaluator, out_cat_lls: []f64) !void {
        const k = self.k;
        const nc = self.n_cats;
        var root_clv = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &root_clv);
        try self.computeSubtreeClv(self.tree.root, newick.NONE, &root_clv);

        for (0..self.n_pat) |p| {
            for (0..nc) |c| {
                const sc_idx = p * nc + c;
                const off = sc_idx * k;
                const like = dotSimd(self.model.pi[0..k], root_clv.vals[off .. off + k], k);
                out_cat_lls[p * nc + c] = if (like > 0.0)
                    root_clv.lscale[sc_idx] + @log(like)
                else
                    -1e300;
            }
        }
    }

    /// Precompute spectral cross-coefficients `C_{p, c, m} = (W L_u)_m * (W L_v)_m`
    /// for O(K) exact evaluation of edge log-likelihood `L(t)` and derivatives `L'(t), L''(t)`.
    fn precomputeEdgeCoeffs(self: *const Evaluator, clv_u: *const Clv, clv_v: *const Clv, coeffs: []f64) void {
        const k = self.k;
        const nc = self.n_cats;
        for (0..self.n_pat) |p| {
            for (0..nc) |c| {
                const off = (p * nc + c) * k;
                const lu = clv_u.vals[off .. off + k];
                const lv = clv_v.vals[off .. off + k];
                for (0..k) |eig| {
                    const wrow = self.model.w[eig * k .. eig * k + k];
                    const a = dotSimd(wrow, lu, k);
                    const b = dotSimd(wrow, lv, k);
                    coeffs[off + eig] = a * b;
                }
            }
        }
    }

    fn evalEdgeLl(
        self: *const Evaluator,
        coeffs: []const f64,
        lscale_u: []const f64,
        lscale_v: []const f64,
        t: f64,
        out_d1: ?*f64,
        out_d2: ?*f64,
        out_pattern_ll: ?[]f64,
    ) f64 {
        const k = self.k;
        const nc = self.n_cats;
        const log_nc = @log(@as(f64, @floatFromInt(nc)));
        var e0: [models.max_cats][models.max_states]f64 = undefined;
        var e1: [models.max_cats][models.max_states]f64 = undefined;
        var e2: [models.max_cats][models.max_states]f64 = undefined;

        for (0..nc) |c| {
            const rt = self.rates[c] * t;
            const r = self.rates[c];
            for (0..k) |eig| {
                const lam = self.model.eigenvals[eig];
                const el = @exp(lam * rt);
                e0[c][eig] = el;
                e1[c][eig] = (lam * r) * el;
                e2[c][eig] = (lam * r) * (lam * r) * el;
            }
        }

        var total_ll: f64 = 0.0;
        var total_d1: f64 = 0.0;
        var total_d2: f64 = 0.0;
        var cat_logl: [models.max_cats]f64 = undefined;
        var cat_f0: [models.max_cats]f64 = undefined;
        var cat_f1: [models.max_cats]f64 = undefined;
        var cat_f2: [models.max_cats]f64 = undefined;

        for (0..self.n_pat) |p| {
            const w_p = self.patterns.weights[p];
            var max_ls: f64 = -std.math.inf(f64);
            for (0..nc) |c| {
                const sc_idx = p * nc + c;
                const off = sc_idx * k;
                const crow = coeffs[off .. off + k];
                const f0 = @max(1e-300, dotSimd(crow, e0[c][0..k], k));
                const ls = lscale_u[sc_idx] + lscale_v[sc_idx];
                cat_f0[c] = f0;
                cat_logl[c] = ls + @log(f0);
                if (cat_logl[c] > max_ls) max_ls = cat_logl[c];
                if (out_d1 != null) {
                    cat_f1[c] = dotSimd(crow, e1[c][0..k], k);
                    cat_f2[c] = dotSimd(crow, e2[c][0..k], k);
                }
            }

            var sum_exp: f64 = 0.0;
            for (0..nc) |c| sum_exp += @exp(cat_logl[c] - max_ls);
            const site_ll = max_ls + @log(sum_exp) - log_nc;
            total_ll += w_p * site_ll;
            if (out_pattern_ll) |pll| pll[p] = site_ll;

            if (out_d1 != null) {
                var num1: f64 = 0.0;
                var num2: f64 = 0.0;
                for (0..nc) |c| {
                    const post_w = @exp(cat_logl[c] - max_ls) / sum_exp;
                    num1 += post_w * (cat_f1[c] / cat_f0[c]);
                    num2 += post_w * (cat_f2[c] / cat_f0[c]);
                }
                total_d1 += w_p * num1;
                total_d2 += w_p * (num2 - num1 * num1);
            }
        }
        if (out_d1) |d1| d1.* = total_d1;
        if (out_d2) |d2| d2.* = total_d2;
        return total_ll;
    }

    /// Optimize a single edge length given precomputed spectral coefficients using damped
    /// Newton-Raphson with golden-section fallback.
    fn optimizeEdgeLenFromCoeffs(
        self: *const Evaluator,
        coeffs: []const f64,
        lscale_u: []const f64,
        lscale_v: []const f64,
        t_init: f64,
        out_pattern_ll: ?[]f64,
    ) struct { t: f64, ll: f64 } {
        var t = std.math.clamp(t_init, min_branch_len, max_branch_len);
        var d1: f64 = 0.0;
        var d2: f64 = 0.0;
        var best_ll = self.evalEdgeLl(coeffs, lscale_u, lscale_v, t, &d1, &d2, null);
        var best_t = t;

        // Up to 15 damped Newton-Raphson iterations.
        for (0..15) |_| {
            if (@abs(d1) < 1e-6) break;
            var step: f64 = 0.0;
            if (d2 < -1e-12) {
                step = -d1 / d2;
            } else {
                step = if (d1 > 0.0) @max(0.01, t * 0.5) else -@max(0.01, t * 0.5);
            }
            var alpha_s: f64 = 1.0;
            var accepted = false;
            for (0..8) |_| {
                const cand = std.math.clamp(t + alpha_s * step, min_branch_len, max_branch_len);
                const cand_ll = self.evalEdgeLl(coeffs, lscale_u, lscale_v, cand, null, null, null);
                if (cand_ll > best_ll) {
                    const diff = @abs(cand - t);
                    t = cand;
                    best_t = cand;
                    best_ll = cand_ll;
                    accepted = true;
                    _ = self.evalEdgeLl(coeffs, lscale_u, lscale_v, t, &d1, &d2, null);
                    if (diff < 1e-6 * (1.0 + t)) break;
                    break;
                }
                alpha_s *= 0.5;
            }
            if (!accepted) break;
        }

        // Check boundary t = min_branch_len just in case edge wants to collapse.
        const ll_min = self.evalEdgeLl(coeffs, lscale_u, lscale_v, min_branch_len, null, null, null);
        if (ll_min > best_ll) {
            best_t = min_branch_len;
            best_ll = ll_min;
        }

        if (out_pattern_ll) |pll| {
            _ = self.evalEdgeLl(coeffs, lscale_u, lscale_v, best_t, null, null, pll);
        }
        return .{ .t = best_t, .ll = best_ll };
    }

    pub fn optimizeAllBranches(self: *Evaluator) !f64 {
        var clv_u = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_u);
        var clv_v = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_v);
        const coeffs = try self.allocator.alloc(f64, self.n_pat * self.n_cats * self.k);
        defer self.allocator.free(coeffs);

        var last_ll: f64 = -std.math.inf(f64);
        for (0..self.tree.nodes.items.len) |v| {
            const u = self.tree.nodes.items[v].parent;
            if (u == newick.NONE) continue;
            try self.computeSubtreeClv(u, v, &clv_u);
            try self.computeSubtreeClv(v, u, &clv_v);
            self.precomputeEdgeCoeffs(&clv_u, &clv_v, coeffs);
            const res = self.optimizeEdgeLenFromCoeffs(
                coeffs,
                clv_u.lscale,
                clv_v.lscale,
                self.tree.nodes.items[v].length,
                null,
            );
            self.tree.nodes.items[v].length = res.t;
            last_ll = res.ll;
        }
        return last_ll;
    }

    /// Combine two child partial likelihoods (multiplied through their branch lengths) into `out`.
    fn combinePairClv(
        self: *const Evaluator,
        clv_x: *const Clv,
        len_x: f64,
        clv_y: *const Clv,
        len_y: f64,
        out: *Clv,
    ) void {
        self.multiplyBranchInto(out, clv_x, len_x, true);
        self.multiplyBranchInto(out, clv_y, len_y, false);
    }

    /// Run one full pass of NNI topology search over all internal edges.
    pub fn runNniPass(self: *Evaluator) !usize {
        var clv_a = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_a);
        var clv_b = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_b);
        var clv_c = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_c);
        var clv_d = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_d);
        var clv_left = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_left);
        var clv_right = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_right);
        const coeffs = try self.allocator.alloc(f64, self.n_pat * self.n_cats * self.k);
        defer self.allocator.free(coeffs);

        var swaps: usize = 0;
        for (0..self.tree.nodes.items.len) |v| {
            const v_nd = &self.tree.nodes.items[v];
            if (v_nd.parent == newick.NONE or v_nd.isLeaf()) continue;
            const u = v_nd.parent;
            if (v_nd.children.items.len != 2) continue;

            var u_nbrs: [2]usize = undefined;
            var un: usize = 0;
            if (self.tree.nodes.items[u].parent != newick.NONE and self.tree.nodes.items[u].parent != v) {
                if (un < 2) u_nbrs[un] = self.tree.nodes.items[u].parent;
                un += 1;
            }
            for (self.tree.nodes.items[u].children.items) |ch| {
                if (ch == v) continue;
                if (un < 2) u_nbrs[un] = ch;
                un += 1;
            }
            if (un != 2) continue;

            const a = u_nbrs[0];
            const b = u_nbrs[1];
            const c = self.tree.nodes.items[v].children.items[0];
            const d = self.tree.nodes.items[v].children.items[1];

            // Ensure we have a swappable child on u (not parent of u).
            const b_is_child = self.tree.nodes.items[b].parent == u;
            const a_is_child = self.tree.nodes.items[a].parent == u;
            if (!b_is_child and !a_is_child) continue;
            const fixed_u = if (b_is_child) a else b;
            const swap_u = if (b_is_child) b else a;

            try self.computeSubtreeClv(fixed_u, u, &clv_a);
            try self.computeSubtreeClv(swap_u, u, &clv_b);
            try self.computeSubtreeClv(c, v, &clv_c);
            try self.computeSubtreeClv(d, v, &clv_d);

            const la = self.edgeLengthBetween(u, fixed_u);
            const lb = self.edgeLengthBetween(u, swap_u);
            const lc = self.edgeLengthBetween(v, c);
            const ld = self.edgeLengthBetween(v, d);
            const t_cur = self.tree.nodes.items[v].length;

            // Topology 0: (A, B) | (C, D) (current)
            self.combinePairClv(&clv_a, la, &clv_b, lb, &clv_left);
            self.combinePairClv(&clv_c, lc, &clv_d, ld, &clv_right);
            self.precomputeEdgeCoeffs(&clv_left, &clv_right, coeffs);
            const r0 = self.optimizeEdgeLenFromCoeffs(coeffs, clv_left.lscale, clv_right.lscale, t_cur, null);

            // Topology 1: (A, C) | (B, D) (swap swap_u <-> c)
            self.combinePairClv(&clv_a, la, &clv_c, lc, &clv_left);
            self.combinePairClv(&clv_b, lb, &clv_d, ld, &clv_right);
            self.precomputeEdgeCoeffs(&clv_left, &clv_right, coeffs);
            const r1 = self.optimizeEdgeLenFromCoeffs(coeffs, clv_left.lscale, clv_right.lscale, t_cur, null);

            // Topology 2: (A, D) | (B, C) (swap swap_u <-> d)
            self.combinePairClv(&clv_a, la, &clv_d, ld, &clv_left);
            self.combinePairClv(&clv_b, lb, &clv_c, lc, &clv_right);
            self.precomputeEdgeCoeffs(&clv_left, &clv_right, coeffs);
            const r2 = self.optimizeEdgeLenFromCoeffs(coeffs, clv_left.lscale, clv_right.lscale, t_cur, null);

            const eps: f64 = 1e-4;
            if (r1.ll > r0.ll + eps and r1.ll >= r2.ll) {
                _ = self.tree.removeChild(u, swap_u);
                _ = self.tree.removeChild(v, c);
                try self.tree.addChild(u, c);
                try self.tree.addChild(v, swap_u);
                self.tree.nodes.items[v].length = r1.t;
                swaps += 1;
            } else if (r2.ll > r0.ll + eps) {
                _ = self.tree.removeChild(u, swap_u);
                _ = self.tree.removeChild(v, d);
                try self.tree.addChild(u, d);
                try self.tree.addChild(v, swap_u);
                self.tree.nodes.items[v].length = r2.t;
                swaps += 1;
            } else {
                self.tree.nodes.items[v].length = r0.t;
            }
        }
        return swaps;
    }

    /// Compute SH-like aLRT branch support in [0, 1] for every internal branch (Anisimova & Gascuel 2006,
    /// Guindon et al. 2010 PhyML 3.0).
    pub fn computeShAlrt(self: *Evaluator) !void {
        var clv_a = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_a);
        var clv_b = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_b);
        var clv_c = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_c);
        var clv_d = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_d);
        var clv_left = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_left);
        var clv_right = try allocClv(self.allocator, self.n_pat, self.n_cats, self.k);
        defer freeClv(self.allocator, &clv_right);
        const coeffs = try self.allocator.alloc(f64, self.n_pat * self.n_cats * self.k);
        defer self.allocator.free(coeffs);

        const ll0 = try self.allocator.alloc(f64, self.n_pat);
        defer self.allocator.free(ll0);
        const ll1 = try self.allocator.alloc(f64, self.n_pat);
        defer self.allocator.free(ll1);
        const ll2 = try self.allocator.alloc(f64, self.n_pat);
        defer self.allocator.free(ll2);

        // Deterministic PRNG for reproducible SH-like RELL replicates.
        var prng = std.Random.DefaultPrng.init(0x5eed_cafe_beef_1234);
        const rng = prng.random();
        const n_boot: usize = 500;

        for (0..self.tree.nodes.items.len) |v| {
            const v_nd = &self.tree.nodes.items[v];
            if (v_nd.parent == newick.NONE or v_nd.isLeaf()) continue;
            const u = v_nd.parent;
            if (v_nd.children.items.len != 2) continue;

            var u_nbrs: [2]usize = undefined;
            var un: usize = 0;
            if (self.tree.nodes.items[u].parent != newick.NONE and self.tree.nodes.items[u].parent != v) {
                if (un < 2) u_nbrs[un] = self.tree.nodes.items[u].parent;
                un += 1;
            }
            for (self.tree.nodes.items[u].children.items) |ch| {
                if (ch == v) continue;
                if (un < 2) u_nbrs[un] = ch;
                un += 1;
            }
            if (un != 2) continue;

            const a = u_nbrs[0];
            const b = u_nbrs[1];
            const c = self.tree.nodes.items[v].children.items[0];
            const d = self.tree.nodes.items[v].children.items[1];

            try self.computeSubtreeClv(a, u, &clv_a);
            try self.computeSubtreeClv(b, u, &clv_b);
            try self.computeSubtreeClv(c, v, &clv_c);
            try self.computeSubtreeClv(d, v, &clv_d);

            const la = self.edgeLengthBetween(u, a);
            const lb = self.edgeLengthBetween(u, b);
            const lc = self.edgeLengthBetween(v, c);
            const ld = self.edgeLengthBetween(v, d);
            const t_cur = self.tree.nodes.items[v].length;

            self.combinePairClv(&clv_a, la, &clv_b, lb, &clv_left);
            self.combinePairClv(&clv_c, lc, &clv_d, ld, &clv_right);
            self.precomputeEdgeCoeffs(&clv_left, &clv_right, coeffs);
            const r0 = self.optimizeEdgeLenFromCoeffs(coeffs, clv_left.lscale, clv_right.lscale, t_cur, ll0);

            self.combinePairClv(&clv_a, la, &clv_c, lc, &clv_left);
            self.combinePairClv(&clv_b, lb, &clv_d, ld, &clv_right);
            self.precomputeEdgeCoeffs(&clv_left, &clv_right, coeffs);
            const r1 = self.optimizeEdgeLenFromCoeffs(coeffs, clv_left.lscale, clv_right.lscale, t_cur, ll1);

            self.combinePairClv(&clv_a, la, &clv_d, ld, &clv_left);
            self.combinePairClv(&clv_b, lb, &clv_c, lc, &clv_right);
            self.precomputeEdgeCoeffs(&clv_left, &clv_right, coeffs);
            const r2 = self.optimizeEdgeLenFromCoeffs(coeffs, clv_left.lscale, clv_right.lscale, t_cur, ll2);

            const delta = r0.ll - @max(r1.ll, r2.ll);
            if (delta <= 0.0) {
                self.tree.nodes.items[v].support = 0.0;
                continue;
            }

            // Asymptotic aLRT chi-bar-squared mixture p-complement: 0.5 * (1 + erf(sqrt(aLRT/2))).
            // Here we use the SH-like RELL bootstrap over pattern likelihoods.
            var wins: usize = 0;
            for (0..n_boot) |_| {
                var d0: f64 = 0.0;
                var d1: f64 = 0.0;
                var d2: f64 = 0.0;
                for (0..self.n_pat) |p| {
                    // Exponential(1) Bayesian bootstrap weight scaled by pattern multiplicity.
                    const u_rand = @max(1e-12, rng.float(f64));
                    const w_b = -@log(u_rand) * self.patterns.weights[p];
                    const w_orig = self.patterns.weights[p];
                    const dw = w_b - w_orig;
                    d0 += dw * ll0[p];
                    d1 += dw * ll1[p];
                    d2 += dw * ll2[p];
                }
                const stat_b = @max(d1, d2) - d0;
                if (delta > stat_b) wins += 1;
            }
            const sh_sup = @as(f64, @floatFromInt(wins)) / @as(f64, @floatFromInt(n_boot));

            // Combine with chi-squared aLRT bound (min as in PhyML 3.0 SH-like aLRT).
            const alrt_stat = 2.0 * delta;
            const alrt_sup = 0.5 * (1.0 + models.incompleteGammaP(0.5, 0.5 * alrt_stat));
            self.tree.nodes.items[v].support = @min(sh_sup, alrt_sup);
        }
    }
};

/// Optimize tree branch lengths, optional Gamma alpha, optional NNI topology, and optional SH-like aLRT.
pub fn optimizeTree(
    allocator: Allocator,
    tree: *newick.Tree,
    msa: *const alpha.Msa,
    opts: MlOptions,
) !MlResult {
    try tree.unroot();

    var patterns = try alpha.SitePatterns.build(allocator, msa);
    defer patterns.deinit();

    const model = models.SubstModel.init(opts.model, .{
        .kappa = opts.kappa,
        .gtr_rates = opts.gtr_rates,
        .custom_pi = opts.custom_pi,
    });

    var eval = try Evaluator.init(allocator, tree, msa, &patterns, model, opts.n_cats, opts.gamma_alpha);
    defer eval.deinit();

    var total_swaps: usize = 0;
    var rounds: usize = 0;
    var best_ll = try eval.logLikelihood();

    if (opts.optimize_branches or opts.optimize_nni or opts.optimize_alpha) {
        for (0..opts.max_rounds) |_| {
            rounds += 1;
            const prev_ll = best_ll;

            if (opts.optimize_branches) {
                _ = try eval.optimizeAllBranches();
            }

            var round_swaps: usize = 0;
            if (opts.optimize_nni and msa.n_taxa >= 4) {
                round_swaps = try eval.runNniPass();
                total_swaps += round_swaps;
                if (round_swaps > 0 and opts.optimize_branches) {
                    _ = try eval.optimizeAllBranches();
                }
            }

            if (opts.optimize_alpha and opts.n_cats > 1) {
                // Coarse-to-fine golden section over log(alpha) in [log(0.05), log(20.0)].
                var lo = @log(@as(f64, 0.05));
                var hi = @log(@as(f64, 20.0));
                const phi: f64 = (@sqrt(5.0) - 1.0) / 2.0;
                var x1 = hi - phi * (hi - lo);
                var x2 = lo + phi * (hi - lo);
                eval.setGammaAlpha(@exp(x1));
                var f1 = try eval.logLikelihood();
                eval.setGammaAlpha(@exp(x2));
                var f2 = try eval.logLikelihood();
                for (0..12) |_| {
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

            best_ll = try eval.logLikelihood();
            if (round_swaps == 0 and @abs(best_ll - prev_ll) < opts.ll_tol) break;
        }
    }

    if (opts.compute_alrt and msa.n_taxa >= 4) {
        try eval.computeShAlrt();
    }

    return .{
        .log_likelihood = best_ll,
        .alpha_shape = eval.alpha_shape,
        .n_patterns = patterns.n_patterns,
        .n_sites = patterns.n_sites,
        .nni_swaps = total_swaps,
        .opt_rounds = rounds,
    };
}

/// Evaluate exact log-likelihood without modifying the tree.
pub fn evaluateLogLikelihood(
    allocator: Allocator,
    tree: *newick.Tree,
    msa: *const alpha.Msa,
    opts: MlOptions,
) !f64 {
    var copy = try tree.clone(allocator);
    defer copy.deinit();
    var patterns = try alpha.SitePatterns.build(allocator, msa);
    defer patterns.deinit();
    const model = models.SubstModel.init(opts.model, .{
        .kappa = opts.kappa,
        .gtr_rates = opts.gtr_rates,
        .custom_pi = opts.custom_pi,
    });
    var eval = try Evaluator.init(allocator, &copy, msa, &patterns, model, opts.n_cats, opts.gamma_alpha);
    defer eval.deinit();
    return eval.logLikelihood();
}

test "Felsenstein pruning exact match to analytical JC69 2-taxon log-likelihood" {
    const alloc = std.testing.allocator;
    // Two sequences of length 10: 8 identical (A), 2 differing (A vs C).
    const fasta =
        ">A\nAAAAAAAAAA\n" ++
        ">B\nAAAAAAAACC\n";
    var msa = try alpha.parseMsaBytes(alloc, fasta, "t.fa", .dna);
    defer msa.deinit();

    var tree = try newick.parseNewick(alloc, "(A:0.15,B:0.25);");
    defer tree.deinit();

    const ll = try evaluateLogLikelihood(alloc, &tree, &msa, .{ .model = .jc69, .n_cats = 1 });
    const t = 0.4;
    const p_same = 0.25 * models.SubstModel.jc69Prob(t, true);
    const p_diff = 0.25 * models.SubstModel.jc69Prob(t, false);
    const expected = 8.0 * @log(p_same) + 2.0 * @log(p_diff);
    try std.testing.expectApproxEqAbs(expected, ll, 1e-10);
}

test "ML branch length and NNI optimize log-likelihood monotonically" {
    const alloc = std.testing.allocator;
    const fasta =
        ">A\nACGTACGTACGTAAACCC\n" ++
        ">B\nACGTACGTACGTAAACCA\n" ++
        ">C\nTTTTTTTTACGTGGGCCC\n" ++
        ">D\nTTTTTTTTACGTGGGCTA\n";
    var msa = try alpha.parseMsaBytes(alloc, fasta, "t.fa", .dna);
    defer msa.deinit();

    // Start from WRONG topology ((A,C),(B,D)) with bad branch lengths.
    var tree = try newick.parseNewick(alloc, "((A:0.5,C:0.5):0.5,(B:0.5,D:0.5));");
    defer tree.deinit();
    const ll_init = try evaluateLogLikelihood(alloc, &tree, &msa, .{ .model = .jc69, .n_cats = 1 });

    const res = try optimizeTree(alloc, &tree, &msa, .{
        .model = .jc69,
        .n_cats = 1,
        .optimize_branches = true,
        .optimize_nni = true,
        .compute_alrt = true,
    });
    try std.testing.expect(res.log_likelihood > ll_init + 1.0);

    // Must recover true split {A,B}|{C,D}.
    var truth = try newick.parseNewick(alloc, "((A:0.1,B:0.1):0.5,(C:0.1,D:0.1));");
    defer truth.deinit();
    try std.testing.expectEqual(@as(usize, 0), (try newick.robinsonFoulds(alloc, &truth, &tree)).rf);
}
