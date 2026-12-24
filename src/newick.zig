//! Phylogenetic tree representation, Newick I/O, bipartitions, and Robinson-Foulds distance.

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const NONE: usize = std.math.maxInt(usize);

pub const Node = struct {
    parent: usize = NONE,
    children: std.ArrayList(usize) = .empty,
    /// Branch length on the edge connecting this node to `parent`.
    length: f64 = 0.0,
    /// Optional node label (taxon name for leaves, or internal label/support string).
    label: ?[]u8 = null,
    /// Optional numeric branch support (e.g., SH-like aLRT).
    support: ?f64 = null,

    pub fn isLeaf(self: *const Node) bool {
        return self.children.items.len == 0;
    }

    pub fn deinit(self: *Node, allocator: Allocator) void {
        self.children.deinit(allocator);
        if (self.label) |lbl| allocator.free(lbl);
        self.* = undefined;
    }
};

pub const Tree = struct {
    allocator: Allocator,
    nodes: std.ArrayList(Node) = .empty,
    root: usize = NONE,

    pub fn init(allocator: Allocator) Tree {
        return .{ .allocator = allocator };
    }

    pub fn deinit(self: *Tree) void {
        for (self.nodes.items) |*n| n.deinit(self.allocator);
        self.nodes.deinit(self.allocator);
        self.* = undefined;
    }

    pub fn addNode(self: *Tree, label: ?[]const u8, length: f64) !usize {
        const idx = self.nodes.items.len;
        const owned_label = if (label) |l| try self.allocator.dupe(u8, l) else null;
        errdefer if (owned_label) |l| self.allocator.free(l);
        try self.nodes.append(self.allocator, .{
            .parent = NONE,
            .children = .empty,
            .length = length,
            .label = owned_label,
            .support = null,
        });
        return idx;
    }

    pub fn addChild(self: *Tree, parent: usize, child: usize) !void {
        self.nodes.items[child].parent = parent;
        try self.nodes.items[parent].children.append(self.allocator, child);
    }

    pub fn removeChild(self: *Tree, parent: usize, child: usize) bool {
        const list = &self.nodes.items[parent].children;
        for (list.items, 0..) |c, i| {
            if (c == child) {
                _ = list.swapRemove(i);
                self.nodes.items[child].parent = NONE;
                return true;
            }
        }
        return false;
    }

    pub fn clone(self: *const Tree, allocator: Allocator) !Tree {
        var copy = Tree.init(allocator);
        errdefer copy.deinit();
        try copy.nodes.ensureTotalCapacity(allocator, self.nodes.items.len);
        for (self.nodes.items) |*n| {
            const owned_label = if (n.label) |l| try allocator.dupe(u8, l) else null;
            errdefer if (owned_label) |l| allocator.free(l);
            var ch: std.ArrayList(usize) = .empty;
            errdefer ch.deinit(allocator);
            try ch.appendSlice(allocator, n.children.items);
            copy.nodes.appendAssumeCapacity(.{
                .parent = n.parent,
                .children = ch,
                .length = n.length,
                .label = owned_label,
                .support = n.support,
            });
        }
        copy.root = self.root;
        return copy;
    }

    pub fn leafCount(self: *const Tree) usize {
        var count: usize = 0;
        for (self.nodes.items) |*n| {
            if (n.isLeaf() and (n.parent != NONE or self.nodes.items.len == 1)) count += 1;
        }
        return count;
    }

    /// Collect all leaf node indices in DFS order from root.
    pub fn collectLeaves(self: *const Tree, allocator: Allocator) ![]usize {
        var out: std.ArrayList(usize) = .empty;
        errdefer out.deinit(allocator);
        if (self.root == NONE) return out.toOwnedSlice(allocator);
        try self.collectLeavesRec(self.root, &out, allocator);
        return out.toOwnedSlice(allocator);
    }

    fn collectLeavesRec(self: *const Tree, u: usize, out: *std.ArrayList(usize), allocator: Allocator) !void {
        const node = &self.nodes.items[u];
        if (node.children.items.len == 0) {
            try out.append(allocator, u);
            return;
        }
        for (node.children.items) |ch| {
            try self.collectLeavesRec(ch, out, allocator);
        }
    }

    /// If the root has exactly 2 children (rooted binary tree) and at least one child is internal,
    /// suppress the root into an unrooted trifurcation at that internal child, summing the two
    /// incident root branch lengths.
    pub fn unroot(self: *Tree) !void {
        if (self.root == NONE) return;
        const r = self.root;
        if (self.nodes.items[r].children.items.len != 2) return;
        const c0 = self.nodes.items[r].children.items[0];
        const c1 = self.nodes.items[r].children.items[1];
        const c0_int = !self.nodes.items[c0].isLeaf();
        const c1_int = !self.nodes.items[c1].isLeaf();
        if (!c0_int and !c1_int) return;

        const new_root = if (c0_int) c0 else c1;
        const other = if (c0_int) c1 else c0;
        const combined_len = @max(0.0, self.nodes.items[c0].length) + @max(0.0, self.nodes.items[c1].length);

        self.nodes.items[new_root].parent = NONE;
        self.nodes.items[new_root].length = 0.0;
        self.nodes.items[other].length = combined_len;
        try self.addChild(new_root, other);
        self.nodes.items[r].children.clearRetainingCapacity();
        self.nodes.items[r].parent = NONE;
        self.root = new_root;
    }

    /// Compute total tree length (sum of active non-root branch lengths).
    pub fn totalLength(self: *const Tree) f64 {
        var sum: f64 = 0.0;
        for (self.nodes.items, 0..) |*n, i| {
            if (i != self.root and n.parent != NONE) {
                sum += @max(0.0, n.length);
            }
        }
        return sum;
    }
};

// ============================================================================
// Newick Parser & Writer
// ============================================================================

const Parser = struct {
    src: []const u8,
    pos: usize = 0,

    fn skipWsAndComments(self: *Parser) void {
        while (self.pos < self.src.len) {
            const c = self.src[self.pos];
            if (c == ' ' or c == '\t' or c == '\r' or c == '\n') {
                self.pos += 1;
            } else if (c == '[') {
                self.pos += 1;
                var depth: usize = 1;
                while (self.pos < self.src.len and depth > 0) {
                    if (self.src[self.pos] == '[') depth += 1;
                    if (self.src[self.pos] == ']') depth -= 1;
                    self.pos += 1;
                }
            } else {
                break;
            }
        }
    }

    fn parseLabel(self: *Parser, allocator: Allocator) !?[]u8 {
        self.skipWsAndComments();
        if (self.pos >= self.src.len) return null;
        const c = self.src[self.pos];
        if (c == ':' or c == ',' or c == ')' or c == ';' or c == '(') return null;

        var buf: std.ArrayList(u8) = .empty;
        errdefer buf.deinit(allocator);

        if (c == '\'') {
            self.pos += 1;
            while (self.pos < self.src.len) {
                if (self.src[self.pos] == '\'') {
                    if (self.pos + 1 < self.src.len and self.src[self.pos + 1] == '\'') {
                        try buf.append(allocator, '\'');
                        self.pos += 2;
                    } else {
                        self.pos += 1;
                        break;
                    }
                } else {
                    try buf.append(allocator, self.src[self.pos]);
                    self.pos += 1;
                }
            }
            return try buf.toOwnedSlice(allocator);
        }

        while (self.pos < self.src.len) {
            const ch = self.src[self.pos];
            if (ch == ':' or ch == ',' or ch == ')' or ch == ';' or ch == '(' or ch == '[') break;
            try buf.append(allocator, ch);
            self.pos += 1;
        }
        const trimmed = std.mem.trim(u8, buf.items, " \t\r\n");
        if (trimmed.len == 0) {
            buf.deinit(allocator);
            return null;
        }
        const out = try allocator.dupe(u8, trimmed);
        buf.deinit(allocator);
        return out;
    }

    fn parseLength(self: *Parser) !f64 {
        self.skipWsAndComments();
        if (self.pos >= self.src.len or self.src[self.pos] != ':') return 0.0;
        self.pos += 1;
        self.skipWsAndComments();
        const start = self.pos;
        while (self.pos < self.src.len) {
            const ch = self.src[self.pos];
            if (ch == ',' or ch == ')' or ch == ';' or ch == '[' or ch == ' ' or ch == '\t' or ch == '\r' or ch == '\n') break;
            self.pos += 1;
        }
        const num_str = self.src[start..self.pos];
        return std.fmt.parseFloat(f64, num_str) catch return error.InvalidBranchLength;
    }

    fn parseNode(self: *Parser, tree: *Tree) anyerror!usize {
        self.skipWsAndComments();
        if (self.pos >= self.src.len) return error.UnexpectedEof;

        const node_idx = try tree.addNode(null, 0.0);
        if (self.src[self.pos] == '(') {
            self.pos += 1;
            while (true) {
                const child = try self.parseNode(tree);
                try tree.addChild(node_idx, child);
                self.skipWsAndComments();
                if (self.pos >= self.src.len) return error.UnexpectedEof;
                if (self.src[self.pos] == ',') {
                    self.pos += 1;
                    continue;
                } else if (self.src[self.pos] == ')') {
                    self.pos += 1;
                    break;
                } else {
                    return error.MalformedNewick;
                }
            }
        }

        const lbl = try self.parseLabel(tree.allocator);
        if (lbl) |l| {
            tree.nodes.items[node_idx].label = l;
            if (!tree.nodes.items[node_idx].isLeaf()) {
                if (std.fmt.parseFloat(f64, l)) |sup| {
                    tree.nodes.items[node_idx].support = sup;
                } else |_| {}
            }
        }
        tree.nodes.items[node_idx].length = try self.parseLength();
        return node_idx;
    }
};

pub fn parseNewick(allocator: Allocator, src: []const u8) !Tree {
    var tree = Tree.init(allocator);
    errdefer tree.deinit();
    var p = Parser{ .src = src };
    tree.root = try p.parseNode(&tree);
    p.skipWsAndComments();
    if (p.pos < p.src.len and p.src[p.pos] == ';') p.pos += 1;
    return tree;
}

pub const FormatOptions = struct {
    include_support: bool = true,
    length_precision: usize = 8,
};

pub fn toNewick(allocator: Allocator, tree: *const Tree, opts: FormatOptions) ![]u8 {
    var out: std.Io.Writer.Allocating = .init(allocator);
    errdefer out.deinit();
    if (tree.root != NONE) {
        try writeNode(&out.writer, tree, tree.root, true, opts);
    }
    try out.writer.writeAll(";\n");
    return out.toOwnedSlice();
}

fn writeEscapedLabel(w: *std.Io.Writer, label: []const u8) !void {
    const needs_quote = for (label) |c| {
        if (c == ' ' or c == '\t' or c == ':' or c == ';' or c == ',' or c == '(' or c == ')' or c == '\'' or c == '[' or c == ']') break true;
    } else false;
    if (!needs_quote) {
        try w.writeAll(label);
        return;
    }
    try w.writeByte('\'');
    for (label) |c| {
        if (c == '\'') try w.writeAll("''") else try w.writeByte(c);
    }
    try w.writeByte('\'');
}

fn writeNode(w: *std.Io.Writer, tree: *const Tree, u: usize, is_root: bool, opts: FormatOptions) !void {
    const node = &tree.nodes.items[u];
    if (node.children.items.len > 0) {
        try w.writeByte('(');
        for (node.children.items, 0..) |ch, i| {
            if (i > 0) try w.writeByte(',');
            try writeNode(w, tree, ch, false, opts);
        }
        try w.writeByte(')');
        if (!is_root) {
            if (opts.include_support and node.support != null) {
                try w.print("{d:.3}", .{node.support.?});
            } else if (node.label) |lbl| {
                try writeEscapedLabel(w, lbl);
            }
        }
    } else if (node.label) |lbl| {
        try writeEscapedLabel(w, lbl);
    }
    if (!is_root) {
        const len = if (std.math.isFinite(node.length) and node.length >= 0.0) node.length else 0.0;
        switch (opts.length_precision) {
            6 => try w.print(":{d:.6}", .{len}),
            10 => try w.print(":{d:.10}", .{len}),
            else => try w.print(":{d:.8}", .{len}),
        }
    }
}

// ============================================================================
// Bipartitions & Robinson-Foulds Distance
// ============================================================================

pub const RfResult = struct {
    rf: usize,
    max_rf: usize,
    nrf: f64,
    shared: usize,
    splits_a: usize,
    splits_b: usize,
    taxa: usize,
};

const BitsetContext = struct {
    words: usize,

    pub fn hash(self: @This(), key: []const u64) u64 {
        var h = std.hash.Wyhash.init(0x243f6a8885a308d3);
        h.update(std.mem.sliceAsBytes(key[0..self.words]));
        return h.final();
    }

    pub fn eql(self: @This(), a: []const u64, b: []const u64) bool {
        return std.mem.eql(u64, a[0..self.words], b[0..self.words]);
    }
};

fn collectSplits(
    allocator: Allocator,
    tree: *const Tree,
    taxon_map: *const std.StringHashMap(usize),
    n_taxa: usize,
) !std.ArrayList([]u64) {
    const words = (n_taxa + 63) / 64;
    var splits: std.ArrayList([]u64) = .empty;
    errdefer {
        for (splits.items) |s| allocator.free(s);
        splits.deinit(allocator);
    }
    var seen = std.HashMap([]const u64, void, BitsetContext, 80).initContext(allocator, .{ .words = words });
    defer seen.deinit();

    const mask_last: u64 = if (n_taxa % 64 == 0) ~@as(u64, 0) else (@as(u64, 1) << @intCast(n_taxa % 64)) - 1;

    const Rec = struct {
        fn dfs(
            alloc: Allocator,
            tr: *const Tree,
            tmap: *const std.StringHashMap(usize),
            u: usize,
            is_root: bool,
            nt: usize,
            nw: usize,
            mlast: u64,
            out_splits: *std.ArrayList([]u64),
            seen_set: *std.HashMap([]const u64, void, BitsetContext, 80),
        ) ![]u64 {
            const node = &tr.nodes.items[u];
            const bs = try alloc.alloc(u64, nw);
            @memset(bs, 0);

            if (node.children.items.len == 0) {
                if (node.label) |lbl| {
                    if (tmap.get(lbl)) |tid| {
                        bs[tid / 64] |= @as(u64, 1) << @intCast(tid % 64);
                    }
                }
                return bs;
            }

            errdefer alloc.free(bs);
            for (node.children.items) |ch| {
                const child_bs = try dfs(alloc, tr, tmap, ch, false, nt, nw, mlast, out_splits, seen_set);
                defer alloc.free(child_bs);
                for (0..nw) |w| bs[w] |= child_bs[w];
            }

            if (!is_root) {
                var pop: usize = 0;
                for (bs) |w| pop += @popCount(w);
                if (pop >= 2 and pop + 2 <= nt) {
                    const norm = try alloc.alloc(u64, nw);
                    errdefer alloc.free(norm);
                    // Canonicalize so taxon 0 is always in the 0-side.
                    const flip = (bs[0] & 1) != 0;
                    for (0..nw) |w| norm[w] = if (flip) ~bs[w] else bs[w];
                    norm[nw - 1] &= mlast;
                    if (!seen_set.contains(norm)) {
                        try seen_set.put(norm, {});
                        try out_splits.append(alloc, norm);
                    } else {
                        alloc.free(norm);
                    }
                }
            }
            return bs;
        }
    };

    if (tree.root != NONE) {
        const root_bs = try Rec.dfs(allocator, tree, taxon_map, tree.root, true, n_taxa, words, mask_last, &splits, &seen);
        allocator.free(root_bs);
    }
    return splits;
}

/// Exact unrooted Robinson-Foulds distance between two trees over their shared taxon set.
pub fn robinsonFoulds(allocator: Allocator, tree_a: *const Tree, tree_b: *const Tree) !RfResult {
    const leaves_a = try tree_a.collectLeaves(allocator);
    defer allocator.free(leaves_a);
    const leaves_b = try tree_b.collectLeaves(allocator);
    defer allocator.free(leaves_b);

    var set_b = std.StringHashMap(void).init(allocator);
    defer set_b.deinit();
    for (leaves_b) |lb| {
        if (tree_b.nodes.items[lb].label) |lbl| try set_b.put(lbl, {});
    }

    var taxon_map = std.StringHashMap(usize).init(allocator);
    defer taxon_map.deinit();
    var tid: usize = 0;
    for (leaves_a) |la| {
        if (tree_a.nodes.items[la].label) |lbl| {
            if (set_b.contains(lbl) and !taxon_map.contains(lbl)) {
                try taxon_map.put(lbl, tid);
                tid += 1;
            }
        }
    }
    if (tid < 4) {
        return .{ .rf = 0, .max_rf = 0, .nrf = 0.0, .shared = 0, .splits_a = 0, .splits_b = 0, .taxa = tid };
    }

    const words = (tid + 63) / 64;
    var splits_a = try collectSplits(allocator, tree_a, &taxon_map, tid);
    defer {
        for (splits_a.items) |s| allocator.free(s);
        splits_a.deinit(allocator);
    }
    var splits_b = try collectSplits(allocator, tree_b, &taxon_map, tid);
    defer {
        for (splits_b.items) |s| allocator.free(s);
        splits_b.deinit(allocator);
    }

    var map_b = std.HashMap([]const u64, void, BitsetContext, 80).initContext(allocator, .{ .words = words });
    defer map_b.deinit();
    for (splits_b.items) |s| try map_b.put(s, {});

    var shared: usize = 0;
    for (splits_a.items) |s| {
        if (map_b.contains(s)) shared += 1;
    }

    const sa = splits_a.items.len;
    const sb = splits_b.items.len;
    const rf = (sa - shared) + (sb - shared);
    const max_rf = sa + sb;
    const nrf = if (max_rf > 0) @as(f64, @floatFromInt(rf)) / @as(f64, @floatFromInt(max_rf)) else 0.0;
    return .{
        .rf = rf,
        .max_rf = max_rf,
        .nrf = nrf,
        .shared = shared,
        .splits_a = sa,
        .splits_b = sb,
        .taxa = tid,
    };
}

test "Newick round-trip and Robinson-Foulds metric properties" {
    const alloc = std.testing.allocator;
    var t1 = try parseNewick(alloc, "((A:0.1,B:0.2):0.3,(C:0.4,D:0.5):0.6);");
    defer t1.deinit();
    var t2 = try parseNewick(alloc, "((C:0.4,D:0.5):0.9,A:0.1,B:0.2);");
    defer t2.deinit();
    var t3 = try parseNewick(alloc, "((A:0.1,C:0.2):0.3,(B:0.4,D:0.5):0.6);");
    defer t3.deinit();

    // Same unrooted split {A,B}|{C,D} -> RF = 0
    const rf_self = try robinsonFoulds(alloc, &t1, &t1);
    try std.testing.expectEqual(@as(usize, 0), rf_self.rf);
    const rf_same = try robinsonFoulds(alloc, &t1, &t2);
    try std.testing.expectEqual(@as(usize, 0), rf_same.rf);

    // Different split -> RF = 2, symmetric
    const rf_13 = try robinsonFoulds(alloc, &t1, &t3);
    const rf_31 = try robinsonFoulds(alloc, &t3, &t1);
    try std.testing.expectEqual(@as(usize, 2), rf_13.rf);
    try std.testing.expectEqual(rf_13.rf, rf_31.rf);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), rf_13.nrf, 1e-12);

    const nwk = try toNewick(alloc, &t1, .{});
    defer alloc.free(nwk);
    var reparsed = try parseNewick(alloc, nwk);
    defer reparsed.deinit();
    const rf_rt = try robinsonFoulds(alloc, &t1, &reparsed);
    try std.testing.expectEqual(@as(usize, 0), rf_rt.rf);
    try std.testing.expectApproxEqAbs(t1.totalLength(), reparsed.totalLength(), 1e-7);
}
