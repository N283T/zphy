//! Distance-based phylogeny reconstruction:
//!   - Exact Neighbor-Joining (Saitou & Nei 1987)
//!   - BioNJ (Gascuel 1997)
//!   - Balanced Minimum Evolution + NNI (BME+NNI, FastME-style; Desper & Gascuel 2002)

const std = @import("std");
const dist = @import("dist.zig");
const newick = @import("newick.zig");
const Allocator = std.mem.Allocator;

pub const TreeMethod = enum {
    nj,
    bionj,
    bme,

    pub fn parse(s: []const u8) ?TreeMethod {
        if (std.ascii.eqlIgnoreCase(s, "nj")) return .nj;
        if (std.ascii.eqlIgnoreCase(s, "bionj")) return .bionj;
        if (std.ascii.eqlIgnoreCase(s, "bme") or std.ascii.eqlIgnoreCase(s, "fastme")) return .bme;
        return null;
    }

    pub fn name(self: TreeMethod) []const u8 {
        return switch (self) {
            .nj => "NJ",
            .bionj => "BioNJ",
            .bme => "BME",
        };
    }
};

/// Build an unrooted tree using exact Saitou-Nei NJ or BioNJ (Gascuel 1997).
/// Matches standard unrooted trifurcation format when N >= 3.
pub fn buildDistanceTree(
    allocator: Allocator,
    dm: *const dist.DistanceMatrix,
    method: TreeMethod,
    run_nni: bool,
) !newick.Tree {
    if (method == .bme) {
        var tree = try buildNjCore(allocator, dm, true);
        errdefer tree.deinit();
        if (run_nni and dm.n >= 4) {
            try optimizeBmeNni(allocator, &tree, dm);
        }
        return tree;
    }
    var tree = try buildNjCore(allocator, dm, method == .bionj);
    errdefer tree.deinit();
    if (run_nni and dm.n >= 4) {
        try optimizeBmeNni(allocator, &tree, dm);
    }
    return tree;
}

fn buildNjCore(allocator: Allocator, dm: *const dist.DistanceMatrix, use_bionj: bool) !newick.Tree {
    const n = dm.n;
    var tree = newick.Tree.init(allocator);
    errdefer tree.deinit();

    if (n == 0) return tree;
    if (n == 1) {
        tree.root = try tree.addNode(dm.names[0], 0.0);
        return tree;
    }
    if (n == 2) {
        const root = try tree.addNode(null, 0.0);
        const l0 = try tree.addNode(dm.names[0], @max(0.0, 0.5 * dm.get(0, 1)));
        const l1 = try tree.addNode(dm.names[1], @max(0.0, 0.5 * dm.get(0, 1)));
        try tree.addChild(root, l0);
        try tree.addChild(root, l1);
        tree.root = root;
        return tree;
    }

    // Active working distance matrix and variance matrix (for BioNJ).
    const d = try allocator.alloc(f64, n * n);
    defer allocator.free(d);
    @memcpy(d, dm.data);

    const v: []f64 = if (use_bionj) try allocator.alloc(f64, n * n) else &.{};
    defer if (use_bionj) allocator.free(v);
    if (use_bionj) @memcpy(v, dm.data);

    const active = try allocator.alloc(usize, n);
    defer allocator.free(active);
    const node_ids = try allocator.alloc(usize, n);
    defer allocator.free(node_ids);
    const row_sums = try allocator.alloc(f64, n);
    defer allocator.free(row_sums);

    for (0..n) |i| {
        active[i] = i;
        node_ids[i] = try tree.addNode(dm.names[i], 0.0);
    }

    var r: usize = n;
    while (r > 3) : (r -= 1) {
        // Compute row sums S_i = sum_{k in active} d[i, k].
        for (0..r) |ai| {
            const i = active[ai];
            var s: f64 = 0.0;
            for (0..r) |ak| {
                const k = active[ak];
                if (i != k) s += d[i * n + k];
            }
            row_sums[i] = s;
        }

        // Find pair (best_ai, best_aj) minimizing Q_ij = (r - 2) * d_ij - S_i - S_j.
        const rf: f64 = @floatFromInt(r - 2);
        var best_q: f64 = std.math.inf(f64);
        var best_ai: usize = 0;
        var best_aj: usize = 1;
        for (0..r) |ai| {
            const i = active[ai];
            const si = row_sums[i];
            for (ai + 1..r) |aj| {
                const j = active[aj];
                const q = rf * d[i * n + j] - si - row_sums[j];
                if (q < best_q) {
                    best_q = q;
                    best_ai = ai;
                    best_aj = aj;
                }
            }
        }

        const ci = active[best_ai];
        const cj = active[best_aj];
        const dij = d[ci * n + cj];
        const delta = (row_sums[ci] - row_sums[cj]) / rf;
        const len_i = 0.5 * (dij + delta);
        const len_j = 0.5 * (dij - delta);

        // Create internal node joining node_ids[ci] and node_ids[cj].
        const u = try tree.addNode(null, 0.0);
        tree.nodes.items[node_ids[ci]].length = @max(0.0, len_i);
        tree.nodes.items[node_ids[cj]].length = @max(0.0, len_j);
        try tree.addChild(u, node_ids[ci]);
        try tree.addChild(u, node_ids[cj]);

        // Compute BioNJ lambda parameter (Gascuel 1997 Eq. 7).
        var lambda: f64 = 0.5;
        if (use_bionj) {
            const vij = v[ci * n + cj];
            var denom: f64 = 0.0;
            for (0..r) |ak| {
                const k = active[ak];
                if (k == ci or k == cj) continue;
                denom += v[ci * n + k] - v[cj * n + k];
            }
            if (vij > 1e-15) {
                lambda = 0.5 + denom / (2.0 * rf * vij);
                lambda = std.math.clamp(lambda, 0.0, 1.0);
            } else {
                lambda = 0.5;
            }
        }

        // Update distances (and variances for BioNJ) from new cluster (stored at index `ci`).
        const vij = if (use_bionj) v[ci * n + cj] else 0.0;
        for (0..r) |ak| {
            const k = active[ak];
            if (k == ci or k == cj) continue;
            const dik = d[ci * n + k];
            const djk = d[cj * n + k];
            const duk = if (use_bionj)
                lambda * (dik - len_i) + (1.0 - lambda) * (djk - len_j)
            else
                0.5 * (dik + djk - dij);
            d[ci * n + k] = duk;
            d[k * n + ci] = duk;

            if (use_bionj) {
                const vik = v[ci * n + k];
                const vjk = v[cj * n + k];
                const vuk = @max(0.0, lambda * vik + (1.0 - lambda) * vjk - lambda * (1.0 - lambda) * vij);
                v[ci * n + k] = vuk;
                v[k * n + ci] = vuk;
            }
        }

        node_ids[ci] = u;
        active[best_aj] = active[r - 1];
    }

    // Final 3 active clusters joined at an unrooted trifurcation root.
    const a = active[0];
    const b = active[1];
    const c = active[2];
    const dab = d[a * n + b];
    const dac = d[a * n + c];
    const dbc = d[b * n + c];
    const la = 0.5 * (dab + dac - dbc);
    const lb = 0.5 * (dab + dbc - dac);
    const lc = 0.5 * (dac + dbc - dab);

    const root = try tree.addNode(null, 0.0);
    tree.nodes.items[node_ids[a]].length = @max(0.0, la);
    tree.nodes.items[node_ids[b]].length = @max(0.0, lb);
    tree.nodes.items[node_ids[c]].length = @max(0.0, lc);
    try tree.addChild(root, node_ids[a]);
    try tree.addChild(root, node_ids[b]);
    try tree.addChild(root, node_ids[c]);
    tree.root = root;
    return tree;
}

// ============================================================================
// BME + NNI (Desper & Gascuel 2002 Balanced Minimum Evolution)
// ============================================================================

/// Compute balanced average distance between two disjoint subtrees defined by leaf lists.
fn bmeCladeDist(dm: *const dist.DistanceMatrix, la: []const usize, lb: []const usize) f64 {
    if (la.len == 0 or lb.len == 0) return 0.0;
    var sum: f64 = 0.0;
    for (la) |i| {
        const row = dm.data[i * dm.n .. (i + 1) * dm.n];
        for (lb) |j| sum += row[j];
    }
    return sum / @as(f64, @floatFromInt(la.len * lb.len));
}

/// Collect taxon indices (into `dm`) under node `u`, excluding branch toward `exclude`.
fn collectWeightedLeaves(
    allocator: Allocator,
    tree: *const newick.Tree,
    taxon_of_node: []const usize,
    u: usize,
    exclude: usize,
    out_taxa: *std.ArrayList(usize),
    out_weights: *std.ArrayList(f64),
    weight: f64,
) !void {
    const node = &tree.nodes.items[u];
    if (node.isLeaf()) {
        const t = taxon_of_node[u];
        if (t != newick.NONE) {
            try out_taxa.append(allocator, t);
            try out_weights.append(allocator, weight);
        }
        return;
    }

    // Count neighbors excluding `exclude`.
    var deg: usize = 0;
    if (node.parent != newick.NONE and node.parent != exclude) deg += 1;
    for (node.children.items) |ch| {
        if (ch != exclude) deg += 1;
    }
    const next_w = if (deg > 0) weight / @as(f64, @floatFromInt(deg)) else weight;

    if (node.parent != newick.NONE and node.parent != exclude) {
        try collectWeightedLeaves(allocator, tree, taxon_of_node, node.parent, u, out_taxa, out_weights, next_w);
    }
    for (node.children.items) |ch| {
        if (ch != exclude) {
            try collectWeightedLeaves(allocator, tree, taxon_of_node, ch, u, out_taxa, out_weights, next_w);
        }
    }
}

fn balancedDist(
    dm: *const dist.DistanceMatrix,
    ta: []const usize,
    wa: []const f64,
    tb: []const usize,
    wb: []const f64,
) f64 {
    var sum: f64 = 0.0;
    for (ta, wa) |i, wi| {
        const row = dm.data[i * dm.n .. (i + 1) * dm.n];
        for (tb, wb) |j, wj| sum += wi * wj * row[j];
    }
    return sum;
}

/// Desper & Gascuel (2002) BME NNI local search over all internal edges.
/// For internal edge (u, v) with neighbors {a, b} around u and {c, d} around v:
///   Delta(swap (b, c)) = 0.25 * ( (d_AC + d_BD) - (d_AB + d_CD) )
///   Delta(swap (b, d)) = 0.25 * ( (d_AD + d_BC) - (d_AB + d_CD) )
/// A negative delta strictly reduces balanced tree length!
pub fn optimizeBmeNni(allocator: Allocator, tree: *newick.Tree, dm: *const dist.DistanceMatrix) !void {
    try tree.unroot();

    var name_to_taxon = std.StringHashMap(usize).init(allocator);
    defer name_to_taxon.deinit();
    for (dm.names, 0..) |nm, idx| try name_to_taxon.put(nm, idx);

    const taxon_of_node = try allocator.alloc(usize, tree.nodes.items.len);
    defer allocator.free(taxon_of_node);
    @memset(taxon_of_node, newick.NONE);
    for (tree.nodes.items, 0..) |*nd, idx| {
        if (nd.isLeaf()) {
            if (nd.label) |lbl| {
                if (name_to_taxon.get(lbl)) |tid| taxon_of_node[idx] = tid;
            }
        }
    }

    var ta: std.ArrayList(usize) = .empty;
    defer ta.deinit(allocator);
    var wa: std.ArrayList(f64) = .empty;
    defer wa.deinit(allocator);
    var tb: std.ArrayList(usize) = .empty;
    defer tb.deinit(allocator);
    var wb: std.ArrayList(f64) = .empty;
    defer wb.deinit(allocator);
    var tc: std.ArrayList(usize) = .empty;
    defer tc.deinit(allocator);
    var wc: std.ArrayList(f64) = .empty;
    defer wc.deinit(allocator);
    var td: std.ArrayList(usize) = .empty;
    defer td.deinit(allocator);
    var wd: std.ArrayList(f64) = .empty;
    defer wd.deinit(allocator);

    const max_rounds: usize = 30;
    for (0..max_rounds) |_| {
        var improved = false;
        for (0..tree.nodes.items.len) |v| {
            const v_node = &tree.nodes.items[v];
            if (v_node.parent == newick.NONE or v_node.isLeaf()) continue;
            const u = v_node.parent;
            if (v_node.children.items.len != 2) continue;

            // Collect 2 other neighbors of u (excluding v).
            var u_nbrs: [2]usize = undefined;
            var un: usize = 0;
            if (tree.nodes.items[u].parent != newick.NONE and tree.nodes.items[u].parent != v) {
                if (un < 2) u_nbrs[un] = tree.nodes.items[u].parent;
                un += 1;
            }
            for (tree.nodes.items[u].children.items) |ch| {
                if (ch == v) continue;
                if (un < 2) u_nbrs[un] = ch;
                un += 1;
            }
            if (un != 2) continue;

            const a = u_nbrs[0];
            const b = u_nbrs[1];
            const c = tree.nodes.items[v].children.items[0];
            const d = tree.nodes.items[v].children.items[1];

            ta.clearRetainingCapacity();
            wa.clearRetainingCapacity();
            tb.clearRetainingCapacity();
            wb.clearRetainingCapacity();
            tc.clearRetainingCapacity();
            wc.clearRetainingCapacity();
            td.clearRetainingCapacity();
            wd.clearRetainingCapacity();

            try collectWeightedLeaves(allocator, tree, taxon_of_node, a, u, &ta, &wa, 1.0);
            try collectWeightedLeaves(allocator, tree, taxon_of_node, b, u, &tb, &wb, 1.0);
            try collectWeightedLeaves(allocator, tree, taxon_of_node, c, v, &tc, &wc, 1.0);
            try collectWeightedLeaves(allocator, tree, taxon_of_node, d, v, &td, &wd, 1.0);

            const dab = balancedDist(dm, ta.items, wa.items, tb.items, wb.items);
            const dcd = balancedDist(dm, tc.items, wc.items, td.items, wd.items);
            const dac = balancedDist(dm, ta.items, wa.items, tc.items, wc.items);
            const dbd = balancedDist(dm, tb.items, wb.items, td.items, wd.items);
            const dad = balancedDist(dm, ta.items, wa.items, td.items, wd.items);
            const dbc = balancedDist(dm, tb.items, wb.items, tc.items, wc.items);

            // Note: we only swap child `b` of `u` (not parent of `u`) to keep rooting consistent.
            const b_is_child = tree.nodes.items[b].parent == u;
            const a_is_child = tree.nodes.items[a].parent == u;
            if (!b_is_child and !a_is_child) continue;

            const delta_swap_bc = 0.25 * ((dac + dbd) - (dab + dcd));
            const delta_swap_bd = 0.25 * ((dad + dbc) - (dab + dcd));
            const best_delta = @min(delta_swap_bc, delta_swap_bd);
            if (best_delta < -1e-10) {
                const swap_target_v = if (delta_swap_bc <= delta_swap_bd) c else d;
                const swap_target_u = if (b_is_child) b else a;
                // Recompute correctly if we swapped `a` instead of `b`:
                // If swapping a with c, pairs become (b,c)|(a,d) => same as swapping b with d.
                const actual_v = if (b_is_child)
                    swap_target_v
                else if (delta_swap_bc <= delta_swap_bd) d else c;

                _ = tree.removeChild(u, swap_target_u);
                _ = tree.removeChild(v, actual_v);
                try tree.addChild(u, actual_v);
                try tree.addChild(v, swap_target_u);

                // Update balanced branch lengths on internal edge (u, v) via Desper-Gascuel formula.
                const len_uv = @max(0.0, 0.25 * (dac + dad + dbc + dbd) - 0.5 * (dab + dcd));
                tree.nodes.items[v].length = len_uv;
                improved = true;
            }
        }
        if (!improved) break;
    }

    // Recompute balanced lengths for all non-root edges.
    for (0..tree.nodes.items.len) |v| {
        const p = tree.nodes.items[v].parent;
        if (p == newick.NONE) continue;
        ta.clearRetainingCapacity();
        wa.clearRetainingCapacity();
        tb.clearRetainingCapacity();
        wb.clearRetainingCapacity();
        if (tree.nodes.items[v].isLeaf()) {
            // Collect two neighbors of p excluding v.
            var p_nbrs: [2]usize = undefined;
            var pn: usize = 0;
            if (tree.nodes.items[p].parent != newick.NONE and tree.nodes.items[p].parent != v) {
                if (pn < 2) p_nbrs[pn] = tree.nodes.items[p].parent;
                pn += 1;
            }
            for (tree.nodes.items[p].children.items) |ch| {
                if (ch == v) continue;
                if (pn < 2) p_nbrs[pn] = ch;
                pn += 1;
            }
            if (pn == 2) {
                tc.clearRetainingCapacity();
                wc.clearRetainingCapacity();
                try collectWeightedLeaves(allocator, tree, taxon_of_node, v, p, &ta, &wa, 1.0);
                try collectWeightedLeaves(allocator, tree, taxon_of_node, p_nbrs[0], p, &tb, &wb, 1.0);
                try collectWeightedLeaves(allocator, tree, taxon_of_node, p_nbrs[1], p, &tc, &wc, 1.0);
                const d_va = balancedDist(dm, ta.items, wa.items, tb.items, wb.items);
                const d_vb = balancedDist(dm, ta.items, wa.items, tc.items, wc.items);
                const d_ab = balancedDist(dm, tb.items, wb.items, tc.items, wc.items);
                tree.nodes.items[v].length = @max(0.0, 0.5 * (d_va + d_vb - d_ab));
            }
        }
    }
}

test "NJ recovers exact additive 4-taxon tree and branch lengths" {
    // True additive tree: ((A:0.1, B:0.2):0.3, (C:0.4, D:0.5):0.0)
    // d(A,B)=0.3, d(A,C)=0.8, d(A,D)=0.9, d(B,C)=0.9, d(B,D)=1.0, d(C,D)=0.9
    const alloc = std.testing.allocator;
    const names_src = [_][]const u8{ "A", "B", "C", "D" };
    const names = try alloc.alloc([]u8, 4);
    for (names_src, 0..) |nm, i| names[i] = try alloc.dupe(u8, nm);
    const data = try alloc.dupe(f64, &[_]f64{
        0.0, 0.3, 0.8, 0.9,
        0.3, 0.0, 0.9, 1.0,
        0.8, 0.9, 0.0, 0.9,
        0.9, 1.0, 0.9, 0.0,
    });
    var dm = dist.DistanceMatrix{ .allocator = alloc, .n = 4, .names = names, .data = data };
    defer dm.deinit();

    var truth = try newick.parseNewick(alloc, "((A:0.1,B:0.2):0.3,(C:0.4,D:0.5));");
    defer truth.deinit();

    var t_nj = try buildDistanceTree(alloc, &dm, .nj, false);
    defer t_nj.deinit();
    var t_bionj = try buildDistanceTree(alloc, &dm, .bionj, false);
    defer t_bionj.deinit();
    var t_bme = try buildDistanceTree(alloc, &dm, .bme, true);
    defer t_bme.deinit();

    try std.testing.expectEqual(@as(usize, 0), (try newick.robinsonFoulds(alloc, &truth, &t_nj)).rf);
    try std.testing.expectEqual(@as(usize, 0), (try newick.robinsonFoulds(alloc, &truth, &t_bionj)).rf);
    try std.testing.expectEqual(@as(usize, 0), (try newick.robinsonFoulds(alloc, &truth, &t_bme)).rf);
    try std.testing.expectApproxEqAbs(@as(f64, 1.5), t_nj.totalLength(), 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 1.5), t_bionj.totalLength(), 1e-10);
}
