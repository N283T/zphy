//! Time-reversible Markov substitution models, symmetric Jacobi eigendecomposition,
//! and Yang (1994) discrete Gamma (+G4) rate heterogeneity.
//!
//! Embedded numerical tables are published empirical exchangeability vectors
//! (190 lower-triangular entries, row-major i=1..19, j=0..i-1) and equilibrium
//! frequency vectors (20 entries) in canonical PAML/Dayhoff order:
//!   A R N D C Q E G H I L K M F P S T W Y V
//!
//! References:
//!   - LG:  Le & Gascuel (2008), Mol. Biol. Evol. 25(7):1307-1320
//!   - WAG: Whelan & Goldman (2001), Mol. Biol. Evol. 18(5):691-699
//!   - JTT: Jones, Taylor & Thornton (1992), CABIOS 8(3):275-282
//!   - JC69: Jukes & Cantor (1969)
//!   - HKY85: Hasegawa, Kishino & Yano (1985), J. Mol. Evol. 22:160-174
//!   - GTR: Tavare (1986)
//!   - +G4: Yang (1994), J. Mol. Evol. 39(3):306-314

const std = @import("std");
const alpha = @import("alphabet.zig");

pub const max_states: usize = 20;
pub const max_cats: usize = 16;

pub const ModelKind = enum {
    lg,
    wag,
    jtt,
    jc69,
    hky85,
    gtr,

    pub fn parse(s: []const u8) ?ModelKind {
        if (std.ascii.eqlIgnoreCase(s, "lg")) return .lg;
        if (std.ascii.eqlIgnoreCase(s, "wag")) return .wag;
        if (std.ascii.eqlIgnoreCase(s, "jtt")) return .jtt;
        if (std.ascii.eqlIgnoreCase(s, "jc69") or std.ascii.eqlIgnoreCase(s, "jc")) return .jc69;
        if (std.ascii.eqlIgnoreCase(s, "hky85") or std.ascii.eqlIgnoreCase(s, "hky")) return .hky85;
        if (std.ascii.eqlIgnoreCase(s, "gtr")) return .gtr;
        return null;
    }

    pub fn alphabet(self: ModelKind) alpha.Alphabet {
        return switch (self) {
            .lg, .wag, .jtt => .protein,
            .jc69, .hky85, .gtr => .dna,
        };
    }

    pub fn name(self: ModelKind) []const u8 {
        return switch (self) {
            .lg => "LG",
            .wag => "WAG",
            .jtt => "JTT",
            .jc69 => "JC69",
            .hky85 => "HKY85",
            .gtr => "GTR",
        };
    }
};

// Published LG (Le & Gascuel 2008) exchangeabilities and equilibrium frequencies.
pub const lg_exch = [190]f64{
    0.425093, 0.276818, 0.751878, 0.395144, 0.123954,  5.076149, 2.489084, 0.534551,
    0.528768, 0.062556, 0.969894, 2.807908, 1.695752,  0.523386, 0.084808, 1.038545,
    0.36397,  0.541712, 5.24387,  0.003499, 4.128591,  2.06604,  0.390192, 1.437645,
    0.844926, 0.569265, 0.267959, 0.348847, 0.358858,  2.426601, 4.509238, 0.927114,
    0.640543, 4.813505, 0.423881, 0.311484, 0.14983,   0.126991, 0.191503, 0.01069,
    0.320627, 0.072854, 0.044265, 0.008705, 0.108882,  0.395337, 0.301848, 0.068427,
    0.015076, 0.594007, 0.582457, 0.069673, 0.044261,  0.366317, 4.145067, 0.536518,
    6.326067, 2.145078, 0.282959, 0.013266, 3.234294,  1.807177, 0.296636, 0.697264,
    0.159069, 0.1375,   1.124035, 0.484133, 0.371004,  0.025548, 0.89368,  1.672569,
    0.173735, 0.139538, 0.442472, 4.273607, 6.312358,  0.656604, 0.253701, 0.052722,
    0.089525, 0.017416, 1.105251, 0.035855, 0.018811,  0.089586, 0.682139, 1.112727,
    2.592692, 0.023918, 1.798853, 1.177651, 0.332533,  0.161787, 0.394456, 0.075382,
    0.624294, 0.419409, 0.196961, 0.508851, 0.078281,  0.24906,  0.390322, 0.099849,
    0.094464, 4.727182, 0.858151, 4.008358, 1.240275,  2.784478, 1.223828, 0.611973,
    1.73999,  0.990012, 0.064105, 0.182287, 0.748683,  0.34696,  0.361819, 1.338132,
    2.139501, 0.578987, 2.000679, 0.42586,  1.14348,   1.080136, 0.604545, 0.129836,
    0.584262, 1.033739, 0.302936, 1.136863, 2.020366,  0.165001, 0.571468, 6.472279,
    0.180717, 0.593607, 0.045376, 0.02989,  0.670128,  0.236199, 0.077852, 0.268491,
    0.597054, 0.11166,  0.619632, 0.049906, 0.696175,  2.457121, 0.095131, 0.248862,
    0.140825, 0.218959, 0.31444,  0.612025, 0.135107,  1.165532, 0.257336, 0.120037,
    0.054679, 5.306834, 0.232523, 0.299648, 0.131932,  0.481306, 7.803902, 0.089613,
    0.400547, 0.245841, 3.151815, 2.54787,  0.170887,  0.083688, 0.037967, 1.959291,
    0.210332, 0.245034, 0.076701, 0.119013, 10.649107, 1.702745, 0.185202, 1.898718,
    0.654683, 0.296501, 0.098369, 2.188158, 0.18951,   0.249313,
};

pub const lg_pi = [20]f64{
    0.079066, 0.055941, 0.041977, 0.053052, 0.012937, 0.040767, 0.071586, 0.057337,
    0.022355, 0.062157, 0.099081, 0.0646,   0.022951, 0.042302, 0.04404,  0.061197,
    0.053287, 0.012066, 0.034155, 0.069147,
};

// Published WAG (Whelan & Goldman 2001) exchangeabilities and equilibrium frequencies.
pub const wag_exch = [190]f64{
    0.551571,  0.509848,  0.635346,  0.738998,  0.147304,  5.42942,  1.02704,   0.528191,
    0.265256,  0.0302949, 0.908598,  3.0355,    1.54364,   0.616783, 0.0988179, 1.58285,
    0.439157,  0.947198,  6.17416,   0.021352,  5.46947,   1.41672,  0.584665,  1.12556,
    0.865584,  0.306674,  0.330052,  0.567717,  0.316954,  2.13715,  3.95629,   0.930676,
    0.248972,  4.29411,   0.570025,  0.24941,   0.193335,  0.186979, 0.554236,  0.039437,
    0.170135,  0.113917,  0.127395,  0.0304501, 0.13819,   0.397915, 0.497671,  0.131528,
    0.0848047, 0.384287,  0.869489,  0.154263,  0.0613037, 0.499462, 3.17097,   0.906265,
    5.35142,   3.01201,   0.479855,  0.0740339, 3.8949,    2.58443,  0.373558,  0.890432,
    0.323832,  0.257555,  0.893496,  0.683162,  0.198221,  0.103754, 0.390482,  1.54526,
    0.315124,  0.1741,    0.404141,  4.25746,   4.85402,   0.934276, 0.210494,  0.102711,
    0.0961621, 0.0467304, 0.39802,   0.0999208, 0.0811339, 0.049931, 0.679371,  1.05947,
    2.11517,   0.088836,  1.19063,   1.43855,   0.679489,  0.195081, 0.423984,  0.109404,
    0.933372,  0.682355,  0.24357,   0.696198,  0.0999288, 0.415844, 0.556896,  0.171329,
    0.161444,  3.37079,   1.22419,   3.97423,   1.07176,   1.40766,  1.02887,   0.704939,
    1.34182,   0.740169,  0.31944,   0.344739,  0.96713,   0.493905, 0.545931,  1.61328,
    2.12111,   0.554413,  2.03006,   0.374866,  0.512984,  0.857928, 0.822765,  0.225833,
    0.473307,  1.45816,   0.326622,  1.38698,   1.51612,   0.171903, 0.795384,  4.37802,
    0.113133,  1.16392,   0.0719167, 0.129767,  0.71707,   0.215737, 0.156557,  0.336983,
    0.262569,  0.212483,  0.665309,  0.137505,  0.515706,  1.52964,  0.139405,  0.523742,
    0.110864,  0.240735,  0.381533,  1.086,     0.325711,  0.543833, 0.22771,   0.196303,
    0.103604,  3.87344,   0.42017,   0.398618,  0.133264,  0.428437, 6.45428,   0.216046,
    0.786993,  0.291148,  2.48539,   2.00601,   0.251849,  0.196246, 0.152335,  1.00214,
    0.301281,  0.588731,  0.187247,  0.118358,  7.8213,    1.80034,  0.305434,  2.05845,
    0.649892,  0.314887,  0.232739,  1.38823,   0.365369,  0.31473,
};

pub const wag_pi = [20]f64{
    0.0866279, 0.043972,  0.0390894, 0.0570451, 0.0193078, 0.0367281, 0.0580589, 0.0832518,
    0.0244313, 0.048466,  0.086209,  0.0620286, 0.0195027, 0.0384319, 0.0457631, 0.0695179,
    0.0610127, 0.0143859, 0.0352742, 0.0708956,
};

// Published JTT (Jones, Taylor & Thornton 1992) exchangeabilities and equilibrium frequencies.
pub const jtt_exch = [190]f64{
    58.0,  54.0,  45.0,  81.0,  16.0,  528.0, 56.0,  113.0,
    34.0,  10.0,  57.0,  310.0, 86.0,  49.0,  9.0,   105.0,
    29.0,  58.0,  767.0, 5.0,   323.0, 179.0, 137.0, 81.0,
    130.0, 59.0,  26.0,  119.0, 27.0,  328.0, 391.0, 112.0,
    69.0,  597.0, 26.0,  23.0,  36.0,  22.0,  47.0,  11.0,
    17.0,  9.0,   12.0,  6.0,   16.0,  30.0,  38.0,  12.0,
    7.0,   23.0,  72.0,  9.0,   6.0,   56.0,  229.0, 35.0,
    646.0, 263.0, 26.0,  7.0,   292.0, 181.0, 27.0,  45.0,
    21.0,  14.0,  54.0,  44.0,  30.0,  15.0,  31.0,  43.0,
    18.0,  14.0,  33.0,  479.0, 388.0, 65.0,  15.0,  5.0,
    10.0,  4.0,   78.0,  4.0,   5.0,   5.0,   40.0,  89.0,
    248.0, 4.0,   43.0,  194.0, 74.0,  15.0,  15.0,  14.0,
    164.0, 18.0,  24.0,  115.0, 10.0,  102.0, 21.0,  16.0,
    17.0,  378.0, 101.0, 503.0, 59.0,  223.0, 53.0,  30.0,
    201.0, 73.0,  40.0,  59.0,  47.0,  29.0,  92.0,  285.0,
    475.0, 64.0,  232.0, 38.0,  42.0,  51.0,  32.0,  33.0,
    46.0,  245.0, 25.0,  103.0, 226.0, 12.0,  118.0, 477.0,
    9.0,   126.0, 8.0,   4.0,   115.0, 18.0,  10.0,  55.0,
    8.0,   9.0,   52.0,  10.0,  24.0,  53.0,  6.0,   35.0,
    12.0,  11.0,  20.0,  70.0,  46.0,  209.0, 24.0,  7.0,
    8.0,   573.0, 32.0,  24.0,  8.0,   18.0,  536.0, 10.0,
    63.0,  21.0,  71.0,  298.0, 17.0,  16.0,  31.0,  62.0,
    20.0,  45.0,  47.0,  11.0,  961.0, 180.0, 14.0,  323.0,
    62.0,  23.0,  38.0,  112.0, 25.0,  16.0,
};

pub const jtt_pi = [20]f64{
    0.076748, 0.051691, 0.042645, 0.051544, 0.019803, 0.040752, 0.06183,  0.073152,
    0.022944, 0.053761, 0.091904, 0.058676, 0.023826, 0.040126, 0.050901, 0.068765,
    0.058565, 0.014261, 0.032102, 0.066005,
};

pub const ModelParams = struct {
    /// Transition/transversion ratio for HKY85.
    kappa: f64 = 2.0,
    /// GTR exchangeabilities in order: AC, AG, AT, CG, CT, GT (GT normalized to 1.0).
    gtr_rates: [6]f64 = .{ 1.0, 2.0, 1.0, 1.0, 2.0, 1.0 },
    /// Optional custom equilibrium frequencies (length must match model state count).
    custom_pi: ?[]const f64 = null,
};

pub const SubstModel = struct {
    kind: ModelKind,
    k: usize,
    /// Stationary frequencies pi_0..pi_{k-1} summing to 1.
    pi: [max_states]f64 = @splat(0.0),
    /// Normalized rate matrix Q (row-major k x k), with -sum_i pi_i Q_ii = 1.
    q: [max_states * max_states]f64 = @splat(0.0),
    /// Eigenvalues lambda_0..lambda_{k-1} (<= 0, one eigenvalue is ~0).
    eigenvals: [max_states]f64 = @splat(0.0),
    /// Right factor V = Pi^{-1/2} U (row-major k x k).
    v: [max_states * max_states]f64 = @splat(0.0),
    /// Left factor W = U^T Pi^{1/2} (row-major k x k).
    w: [max_states * max_states]f64 = @splat(0.0),

    pub fn init(kind: ModelKind, params: ModelParams) SubstModel {
        var m = SubstModel{ .kind = kind, .k = kind.alphabet().numStates() };
        const k = m.k;

        // Build symmetric exchangeability matrix S (k x k).
        var s_mat: [max_states * max_states]f64 = @splat(0.0);

        switch (kind) {
            .lg, .wag, .jtt => {
                const ex = switch (kind) {
                    .lg => &lg_exch,
                    .wag => &wag_exch,
                    .jtt => &jtt_exch,
                    else => unreachable,
                };
                const default_pi = switch (kind) {
                    .lg => &lg_pi,
                    .wag => &wag_pi,
                    .jtt => &jtt_pi,
                    else => unreachable,
                };
                var idx: usize = 0;
                for (1..20) |i| {
                    for (0..i) |j| {
                        const val = ex[idx];
                        s_mat[i * k + j] = val;
                        s_mat[j * k + i] = val;
                        idx += 1;
                    }
                }
                const src_pi = params.custom_pi orelse default_pi[0..20];
                @memcpy(m.pi[0..20], src_pi[0..20]);
            },
            .jc69 => {
                for (0..4) |i| {
                    for (0..4) |j| {
                        if (i != j) s_mat[i * k + j] = 1.0;
                    }
                    m.pi[i] = 0.25;
                }
            },
            .hky85 => {
                const kap = @max(1e-6, params.kappa);
                // State order: A(0), C(1), G(2), T(3). Transitions: A<->G (0,2), C<->T (1,3).
                for (0..4) |i| {
                    for (0..4) |j| {
                        if (i == j) continue;
                        const is_ts = (i == 0 and j == 2) or (i == 2 and j == 0) or (i == 1 and j == 3) or (i == 3 and j == 1);
                        s_mat[i * k + j] = if (is_ts) kap else 1.0;
                    }
                }
                if (params.custom_pi) |cpi| {
                    @memcpy(m.pi[0..4], cpi[0..4]);
                } else {
                    m.pi[0] = 0.25;
                    m.pi[1] = 0.25;
                    m.pi[2] = 0.25;
                    m.pi[3] = 0.25;
                }
            },
            .gtr => {
                const r = params.gtr_rates; // AC, AG, AT, CG, CT, GT
                const pairs = [6][2]usize{ .{ 0, 1 }, .{ 0, 2 }, .{ 0, 3 }, .{ 1, 2 }, .{ 1, 3 }, .{ 2, 3 } };
                for (pairs, 0..) |pr, idx| {
                    const val = @max(1e-8, r[idx]);
                    s_mat[pr[0] * k + pr[1]] = val;
                    s_mat[pr[1] * k + pr[0]] = val;
                }
                if (params.custom_pi) |cpi| {
                    @memcpy(m.pi[0..4], cpi[0..4]);
                } else {
                    m.pi[0] = 0.25;
                    m.pi[1] = 0.25;
                    m.pi[2] = 0.25;
                    m.pi[3] = 0.25;
                }
            },
        }

        // Normalize stationary frequencies strictly positive and summing to 1.
        var pi_sum: f64 = 0.0;
        for (0..k) |i| {
            m.pi[i] = @max(1e-9, m.pi[i]);
            pi_sum += m.pi[i];
        }
        for (0..k) |i| m.pi[i] /= pi_sum;

        // Build unnormalized Q_ij = S_ij * pi_j, Q_ii = -sum_{j!=i} Q_ij.
        var avg_rate: f64 = 0.0;
        for (0..k) |i| {
            var row_sum: f64 = 0.0;
            for (0..k) |j| {
                if (i == j) continue;
                const qij = s_mat[i * k + j] * m.pi[j];
                m.q[i * k + j] = qij;
                row_sum += qij;
            }
            m.q[i * k + i] = -row_sum;
            avg_rate += m.pi[i] * row_sum;
        }

        // Normalize Q so expected substitution rate = 1.0.
        const inv_rate = if (avg_rate > 0.0) 1.0 / avg_rate else 1.0;
        for (0..k * k) |idx| m.q[idx] *= inv_rate;

        // Build symmetric matrix A = Pi^{1/2} Q Pi^{-1/2} and diagonalize with Jacobi.
        var sqrt_pi: [max_states]f64 = undefined;
        var inv_sqrt_pi: [max_states]f64 = undefined;
        for (0..k) |i| {
            sqrt_pi[i] = @sqrt(m.pi[i]);
            inv_sqrt_pi[i] = 1.0 / sqrt_pi[i];
        }

        var a_sym: [max_states * max_states]f64 = @splat(0.0);
        for (0..k) |i| {
            a_sym[i * k + i] = m.q[i * k + i];
            for (i + 1..k) |j| {
                const val = s_mat[i * k + j] * inv_rate * sqrt_pi[i] * sqrt_pi[j];
                a_sym[i * k + j] = val;
                a_sym[j * k + i] = val;
            }
        }

        var u: [max_states * max_states]f64 = @splat(0.0);
        var evals: [max_states]f64 = @splat(0.0);
        jacobiSymmetric(k, &a_sym, &u, &evals);

        // Clamp tiny positive numerical noise on the zero eigenvalue to exactly 0.0.
        for (0..k) |i| {
            if (evals[i] > -1e-12) evals[i] = 0.0;
            m.eigenvals[i] = evals[i];
        }

        // V_ik = U_ik / sqrt(pi_i), W_kj = U_jk * sqrt(pi_j).
        for (0..k) |i| {
            for (0..k) |eig| {
                m.v[i * k + eig] = u[i * k + eig] * inv_sqrt_pi[i];
                m.w[eig * k + i] = u[i * k + eig] * sqrt_pi[i];
            }
        }

        return m;
    }

    /// Compute P(t) = exp(Q * t) in row-major order (k x k).
    pub fn transitionMatrix(self: *const SubstModel, t_raw: f64, out: []f64) void {
        const k = self.k;
        const t = @max(0.0, t_raw);
        var exp_l: [max_states]f64 = undefined;
        for (0..k) |eig| {
            exp_l[eig] = @exp(self.eigenvals[eig] * t);
        }
        for (0..k) |i| {
            var row_sum: f64 = 0.0;
            for (0..k) |j| {
                var sum: f64 = 0.0;
                const v_row = self.v[i * k .. i * k + k];
                for (0..k) |eig| {
                    sum += v_row[eig] * self.w[eig * k + j] * exp_l[eig];
                }
                const val = if (sum > 0.0) sum else 0.0;
                out[i * k + j] = val;
                row_sum += val;
            }
            if (row_sum > 0.0) {
                const inv = 1.0 / row_sum;
                for (0..k) |j| out[i * k + j] *= inv;
            }
        }
    }

    /// Compute P(t), P'(t), and P''(t) simultaneously from the eigendecomposition.
    pub fn transitionAndDerivs(
        self: *const SubstModel,
        t_raw: f64,
        p_out: []f64,
        dp_out: []f64,
        d2p_out: []f64,
    ) void {
        const k = self.k;
        const t = @max(0.0, t_raw);
        var e0: [max_states]f64 = undefined;
        var e1: [max_states]f64 = undefined;
        var e2: [max_states]f64 = undefined;
        for (0..k) |eig| {
            const lam = self.eigenvals[eig];
            const el = @exp(lam * t);
            e0[eig] = el;
            e1[eig] = lam * el;
            e2[eig] = lam * lam * el;
        }
        for (0..k) |i| {
            const v_row = self.v[i * k .. i * k + k];
            for (0..k) |j| {
                var s0: f64 = 0.0;
                var s1: f64 = 0.0;
                var s2: f64 = 0.0;
                for (0..k) |eig| {
                    const c = v_row[eig] * self.w[eig * k + j];
                    s0 += c * e0[eig];
                    s1 += c * e1[eig];
                    s2 += c * e2[eig];
                }
                p_out[i * k + j] = if (s0 > 0.0) s0 else 0.0;
                dp_out[i * k + j] = s1;
                d2p_out[i * k + j] = s2;
            }
        }
    }

    /// Compute exact transition probability matrix for JC69 closed form (used in tests/fast paths).
    pub fn jc69Prob(t: f64, same: bool) f64 {
        const e = @exp(-4.0 * @max(0.0, t) / 3.0);
        return if (same) 0.25 + 0.75 * e else 0.25 - 0.25 * e;
    }
};

/// Classical cyclic Jacobi eigendecomposition for real symmetric k x k matrices.
/// Produces orthonormal eigenvectors as columns of `u` and eigenvalues in `evals`.
pub fn jacobiSymmetric(k: usize, a: *[max_states * max_states]f64, u: *[max_states * max_states]f64, evals: *[max_states]f64) void {
    @memset(u[0 .. k * k], 0.0);
    for (0..k) |i| u[i * k + i] = 1.0;

    const max_sweeps: usize = 100;
    for (0..max_sweeps) |_| {
        var max_off: f64 = 0.0;
        for (0..k) |p| {
            for (p + 1..k) |q| {
                const apq = @abs(a[p * k + q]);
                if (apq > max_off) max_off = apq;
            }
        }
        if (max_off < 1e-15) break;

        for (0..k) |p| {
            for (p + 1..k) |q| {
                const apq = a[p * k + q];
                if (@abs(apq) < 1e-16) continue;
                const app = a[p * k + p];
                const aqq = a[q * k + q];
                const tau = (aqq - app) / (2.0 * apq);
                const t = if (tau >= 0.0)
                    1.0 / (tau + @sqrt(1.0 + tau * tau))
                else
                    -1.0 / (-tau + @sqrt(1.0 + tau * tau));
                const c = 1.0 / @sqrt(1.0 + t * t);
                const s = t * c;

                a[p * k + p] = app - t * apq;
                a[q * k + q] = aqq + t * apq;
                a[p * k + q] = 0.0;
                a[q * k + p] = 0.0;

                for (0..k) |r| {
                    if (r == p or r == q) continue;
                    const arp = a[r * k + p];
                    const arq = a[r * k + q];
                    const nrp = c * arp - s * arq;
                    const nrq = s * arp + c * arq;
                    a[r * k + p] = nrp;
                    a[p * k + r] = nrp;
                    a[r * k + q] = nrq;
                    a[q * k + r] = nrq;
                }

                for (0..k) |r| {
                    const urp = u[r * k + p];
                    const urq = u[r * k + q];
                    u[r * k + p] = c * urp - s * urq;
                    u[r * k + q] = s * urp + c * urq;
                }
            }
        }
    }

    for (0..k) |i| evals[i] = a[i * k + i];
}

// ============================================================================
// Discrete Gamma (+G4) Rate Heterogeneity (Yang 1994)
// ============================================================================

/// Lanczos approximation for ln(Gamma(x)), accurate to ~1e-14 for x > 0.
pub fn lnGamma(x: f64) f64 {
    const coeffs = [_]f64{
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    };
    if (x < 0.5) {
        return @log(std.math.pi / @sin(std.math.pi * x)) - lnGamma(1.0 - x);
    }
    const z = x - 1.0;
    var sum: f64 = 0.99999999999980993;
    for (coeffs, 0..) |c, i| {
        sum += c / (z + @as(f64, @floatFromInt(i + 1)));
    }
    const t = z + @as(f64, @floatFromInt(coeffs.len)) - 0.5;
    return 0.5 * @log(2.0 * std.math.pi) + (z + 0.5) * @log(t) - t + @log(sum);
}

/// Regularized lower incomplete gamma function P(a, x) = gamma(a, x) / Gamma(a).
pub fn incompleteGammaP(a: f64, x: f64) f64 {
    if (x <= 0.0) return 0.0;
    const gln = lnGamma(a);
    if (x < a + 1.0) {
        // Series representation.
        var ap = a;
        var term = 1.0 / a;
        var sum = term;
        for (0..300) |_| {
            ap += 1.0;
            term *= x / ap;
            sum += term;
            if (@abs(term) <= @abs(sum) * 1e-14) break;
        }
        return @min(1.0, sum * @exp(-x + a * @log(x) - gln));
    } else {
        // Lentz continued fraction for Q(a, x) = 1 - P(a, x).
        var b = x + 1.0 - a;
        var c: f64 = 1.0 / 1e-30;
        var d = 1.0 / b;
        var h = d;
        for (1..300) |i| {
            const fi: f64 = @floatFromInt(i);
            const an = -fi * (fi - a);
            b += 2.0;
            d = an * d + b;
            if (@abs(d) < 1e-30) d = 1e-30;
            c = b + an / c;
            if (@abs(c) < 1e-30) c = 1e-30;
            d = 1.0 / d;
            const delta = d * c;
            h *= delta;
            if (@abs(delta - 1.0) < 1e-14) break;
        }
        const q = @exp(-x + a * @log(x) - gln) * h;
        return std.math.clamp(1.0 - q, 0.0, 1.0);
    }
}

/// Invert P(a, x) = p for x >= 0 via bracketed bisection + Newton polish.
pub fn invIncompleteGammaP(a: f64, p: f64) f64 {
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return std.math.inf(f64);

    // Bracket root.
    var lo: f64 = 0.0;
    var hi: f64 = @max(1.0, a * 2.0);
    while (incompleteGammaP(a, hi) < p) {
        hi *= 2.0;
        if (hi > 1e12) break;
    }
    for (0..100) |_| {
        const mid = 0.5 * (lo + hi);
        if (incompleteGammaP(a, mid) < p) lo = mid else hi = mid;
        if (hi - lo <= 1e-13 * (1.0 + mid)) break;
    }
    return 0.5 * (lo + hi);
}

/// Compute Yang (1994) discrete Gamma category rates (mean = 1.0) for shape parameter `alpha`.
pub fn discreteGammaRates(n_cats: usize, alpha_shape: f64, out_rates: []f64) void {
    std.debug.assert(n_cats >= 1 and out_rates.len >= n_cats);
    if (n_cats == 1 or alpha_shape >= 1e5) {
        for (0..n_cats) |i| out_rates[i] = 1.0;
        return;
    }
    const a = @max(1e-4, alpha_shape);
    const k_f: f64 = @floatFromInt(n_cats);
    var prev_q: f64 = 0.0;
    var sum: f64 = 0.0;
    for (0..n_cats) |i| {
        const p_hi = @as(f64, @floatFromInt(i + 1)) / k_f;
        const curr_q = if (i + 1 == n_cats) 1.0 else incompleteGammaP(a + 1.0, invIncompleteGammaP(a, p_hi));
        const r = k_f * (curr_q - prev_q);
        out_rates[i] = @max(1e-10, r);
        sum += out_rates[i];
        prev_q = curr_q;
    }
    // Exact normalization so mean rate == 1.0.
    const scale = k_f / sum;
    for (0..n_cats) |i| out_rates[i] *= scale;
}

test "LG, WAG, JTT, JC69, HKY85, GTR eigendecomposition and row stochasticity" {
    const models = [_]ModelKind{ .lg, .wag, .jtt, .jc69, .hky85, .gtr };
    var p: [max_states * max_states]f64 = undefined;
    var dp: [max_states * max_states]f64 = undefined;
    var d2p: [max_states * max_states]f64 = undefined;

    for (models) |mk| {
        const m = SubstModel.init(mk, .{});
        const k = m.k;
        // Verify P(0) = I, P(t) row sums = 1, detailed balance pi_i P_ij = pi_j P_ji.
        m.transitionMatrix(0.0, &p);
        for (0..k) |i| {
            for (0..k) |j| {
                const expected: f64 = if (i == j) 1.0 else 0.0;
                try std.testing.expectApproxEqAbs(expected, p[i * k + j], 1e-10);
            }
        }
        m.transitionMatrix(0.35, &p);
        for (0..k) |i| {
            var rsum: f64 = 0.0;
            for (0..k) |j| {
                rsum += p[i * k + j];
                try std.testing.expectApproxEqAbs(m.pi[i] * p[i * k + j], m.pi[j] * p[j * k + i], 1e-10);
            }
            try std.testing.expectApproxEqAbs(@as(f64, 1.0), rsum, 1e-12);
        }

        // Verify analytical derivative against central finite difference.
        const t = 0.25;
        const eps = 1e-6;
        m.transitionAndDerivs(t, &p, &dp, &d2p);
        var p_plus: [max_states * max_states]f64 = undefined;
        var p_minus: [max_states * max_states]f64 = undefined;
        m.transitionMatrix(t + eps, &p_plus);
        m.transitionMatrix(t - eps, &p_minus);
        for (0..k * k) |idx| {
            const fd = (p_plus[idx] - p_minus[idx]) / (2.0 * eps);
            try std.testing.expectApproxEqAbs(fd, dp[idx], 1e-7);
        }
    }

    // Verify JC69 closed form matches eigendecomposition.
    const jc = SubstModel.init(.jc69, .{});
    jc.transitionMatrix(0.5, &p);
    for (0..4) |i| {
        for (0..4) |j| {
            try std.testing.expectApproxEqAbs(SubstModel.jc69Prob(0.5, i == j), p[i * 4 + j], 1e-12);
        }
    }

    // Verify discrete Gamma+4 mean rate = 1.0 and strictly increasing.
    var rates: [4]f64 = undefined;
    discreteGammaRates(4, 0.5, &rates);
    var mean: f64 = 0.0;
    for (rates) |r| mean += r / 4.0;
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), mean, 1e-12);
    try std.testing.expect(rates[0] < rates[1] and rates[1] < rates[2] and rates[2] < rates[3]);
}
