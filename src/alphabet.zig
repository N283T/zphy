//! Biological sequence alphabets, ambiguity masks, MSA loading, and site-pattern compression.
//!
//! Protein state order matches canonical empirical substitution matrices (LG, WAG, JTT):
//!   A R N D C Q E G H I L K M F P S T W Y V  (0..19)
//! DNA state order:
//!   A C G T  (0..3; U is mapped to T)

const std = @import("std");
const commons = @import("zbiokit_commons");
const Allocator = std.mem.Allocator;

pub const max_input_bytes: usize = 512 * 1024 * 1024;
pub const aa_chars = "ARNDCQEGHILKMFPSTWYV";
pub const dna_chars = "ACGT";

pub const Alphabet = enum {
    protein,
    dna,

    pub fn numStates(self: Alphabet) usize {
        return switch (self) {
            .protein => 20,
            .dna => 4,
        };
    }

    pub fn parse(s: []const u8) ?Alphabet {
        if (std.ascii.eqlIgnoreCase(s, "protein") or std.ascii.eqlIgnoreCase(s, "aa")) return .protein;
        if (std.ascii.eqlIgnoreCase(s, "dna") or std.ascii.eqlIgnoreCase(s, "nt") or std.ascii.eqlIgnoreCase(s, "nuc")) return .dna;
        return null;
    }

    pub fn stateChar(self: Alphabet, idx: usize) u8 {
        return switch (self) {
            .protein => aa_chars[idx],
            .dna => dna_chars[idx],
        };
    }

    /// Encode an ASCII character to state index `0..K-1`, or `255` for gap/ambiguous/unknown.
    pub fn encodeExact(self: Alphabet, raw: u8) u8 {
        const c = std.ascii.toUpper(raw);
        return switch (self) {
            .protein => switch (c) {
                'A' => 0,
                'R' => 1,
                'N' => 2,
                'D' => 3,
                'C' => 4,
                'Q' => 5,
                'E' => 6,
                'G' => 7,
                'H' => 8,
                'I' => 9,
                'L' => 10,
                'K' => 11,
                'M' => 12,
                'F' => 13,
                'P' => 14,
                'S' => 15,
                'T' => 16,
                'W' => 17,
                'Y' => 18,
                'V' => 19,
                else => 255,
            },
            .dna => switch (c) {
                'A' => 0,
                'C' => 1,
                'G' => 2,
                'T', 'U' => 3,
                else => 255,
            },
        };
    }

    /// Return a bitmask of permitted states for IUPAC ambiguity / gap characters.
    /// Gaps (`-`, `.`), `?`, `X`, `N` map to all states set (completely missing observation).
    pub fn ambiguityMask(self: Alphabet, raw: u8) u32 {
        const c = std.ascii.toUpper(raw);
        const exact = self.encodeExact(c);
        if (exact != 255) return @as(u32, 1) << @intCast(exact);

        return switch (self) {
            .protein => switch (c) {
                'B' => (@as(u32, 1) << 2) | (@as(u32, 1) << 3), // N, D
                'Z' => (@as(u32, 1) << 5) | (@as(u32, 1) << 6), // Q, E
                'J' => (@as(u32, 1) << 9) | (@as(u32, 1) << 10), // I, L
                else => (@as(u32, 1) << 20) - 1, // gap/X/?/* -> all 20
            },
            .dna => switch (c) {
                'R' => 0b0101, // A, G
                'Y' => 0b1010, // C, T
                'S' => 0b0110, // C, G
                'W' => 0b1001, // A, T
                'K' => 0b1100, // G, T
                'M' => 0b0011, // A, C
                'B' => 0b1110, // C, G, T
                'D' => 0b1101, // A, G, T
                'H' => 0b1011, // A, C, T
                'V' => 0b0111, // A, C, G
                else => 0b1111, // N, -, ., ? -> all 4
            },
        };
    }

    pub fn isGap(raw: u8) bool {
        return raw == '-' or raw == '.' or raw == '~';
    }
};

pub const MsaFormat = enum {
    fasta,
    a3m,
    stockholm,
    phylip,

    pub fn fromPath(path: []const u8) ?MsaFormat {
        const base = commons.io.compress.stripExtension(path);
        if (std.ascii.endsWithIgnoreCase(base, ".sto") or std.ascii.endsWithIgnoreCase(base, ".stk") or std.ascii.endsWithIgnoreCase(base, ".stockholm")) return .stockholm;
        if (std.ascii.endsWithIgnoreCase(base, ".a3m")) return .a3m;
        if (std.ascii.endsWithIgnoreCase(base, ".phy") or std.ascii.endsWithIgnoreCase(base, ".phylip")) return .phylip;
        if (std.ascii.endsWithIgnoreCase(base, ".fa") or std.ascii.endsWithIgnoreCase(base, ".faa") or std.ascii.endsWithIgnoreCase(base, ".fna") or std.ascii.endsWithIgnoreCase(base, ".fasta") or std.ascii.endsWithIgnoreCase(base, ".afa")) return .fasta;
        return null;
    }
};

pub const Msa = struct {
    allocator: Allocator,
    names: [][]u8,
    /// Uppercase aligned ASCII sequences, all of length `n_sites`.
    seqs: [][]u8,
    /// Column-major encoded exact states: `states[seq_idx * n_sites + site]`, `255` = gap/ambig.
    states: []u8,
    /// Bitmasks for each observation (for Felsenstein tip initialization).
    masks: []u32,
    n_taxa: usize,
    n_sites: usize,
    alphabet: Alphabet,

    pub fn deinit(self: *Msa) void {
        for (self.names) |n| self.allocator.free(n);
        self.allocator.free(self.names);
        for (self.seqs) |s| self.allocator.free(s);
        self.allocator.free(self.seqs);
        self.allocator.free(self.states);
        self.allocator.free(self.masks);
        self.* = undefined;
    }

    pub fn encode(self: *Msa, alphabet: Alphabet) void {
        self.alphabet = alphabet;
        for (0..self.n_taxa) |i| {
            const base = i * self.n_sites;
            for (0..self.n_sites) |s| {
                const ch = self.seqs[i][s];
                self.states[base + s] = alphabet.encodeExact(ch);
                self.masks[base + s] = alphabet.ambiguityMask(ch);
            }
        }
    }

    /// Estimate empirical equilibrium frequencies from unambiguous sites, with Laplace smoothing.
    pub fn estimateFrequencies(self: *const Msa, out: []f64) void {
        const k = self.alphabet.numStates();
        std.debug.assert(out.len >= k);
        @memset(out[0..k], 0.0);
        var total: f64 = 0.0;
        for (self.states) |st| {
            if (st < k) {
                out[st] += 1.0;
                total += 1.0;
            }
        }
        // Small pseudocount so every state stays strictly positive (required for reversible Q).
        const eps = 1e-6;
        var sum: f64 = 0.0;
        for (0..k) |i| {
            const val = if (total > 0.0) (out[i] + eps) / (total + eps * @as(f64, @floatFromInt(k))) else 1.0 / @as(f64, @floatFromInt(k));
            out[i] = val;
            sum += val;
        }
        for (0..k) |i| out[i] /= sum;
    }
};

pub fn detectAlphabet(seqs: []const []const u8) Alphabet {
    var dna_chars_seen: usize = 0;
    var total_alpha: usize = 0;
    for (seqs) |s| {
        for (s) |raw| {
            const c = std.ascii.toUpper(raw);
            if (!std.ascii.isAlphabetic(c)) continue;
            total_alpha += 1;
            switch (c) {
                'A', 'C', 'G', 'T', 'U', 'N' => dna_chars_seen += 1,
                else => {},
            }
        }
    }
    if (total_alpha == 0) return .protein;
    // If >= 95% of alphabetic characters are DNA/U/N, classify as DNA.
    if (dna_chars_seen * 100 >= total_alpha * 95) return .dna;
    return .protein;
}

fn detectFormat(data: []const u8, path: []const u8) MsaFormat {
    const trimmed = std.mem.trimStart(u8, data, " \t\r\n");
    if (std.mem.startsWith(u8, trimmed, "# STOCKHOLM")) return .stockholm;
    if (trimmed.len > 0 and trimmed[0] == '>') {
        if (MsaFormat.fromPath(path) == .a3m) return .a3m;
        return .fasta;
    }
    if (MsaFormat.fromPath(path)) |fmt| return fmt;
    return .fasta;
}

pub fn loadMsaFile(allocator: Allocator, io: std.Io, path: []const u8, forced_alpha: ?Alphabet) !Msa {
    const raw = try commons.io.compress.readFileMaybeCompressed(allocator, io, path, max_input_bytes);
    defer allocator.free(raw);
    return parseMsaBytes(allocator, raw, path, forced_alpha);
}

pub fn parseMsaBytes(allocator: Allocator, raw: []const u8, path: []const u8, forced_alpha: ?Alphabet) !Msa {
    const fmt = detectFormat(raw, path);

    var name_list: std.ArrayList([]u8) = .empty;
    errdefer {
        for (name_list.items) |n| allocator.free(n);
        name_list.deinit(allocator);
    }
    var seq_list: std.ArrayList([]u8) = .empty;
    errdefer {
        for (seq_list.items) |s| allocator.free(s);
        seq_list.deinit(allocator);
    }

    switch (fmt) {
        .fasta => {
            var it = commons.io.seq.fasta.Iterator.init(raw);
            while (try it.next(allocator)) |rec_val| {
                var rec = rec_val;
                defer rec.deinit(allocator);
                const name = try allocator.dupe(u8, rec.id);
                errdefer allocator.free(name);
                const seq = try allocator.alloc(u8, rec.seq.len);
                errdefer allocator.free(seq);
                for (rec.seq, 0..) |c, i| seq[i] = std.ascii.toUpper(c);
                try name_list.append(allocator, name);
                try seq_list.append(allocator, seq);
            }
        },
        .a3m => {
            var parsed = try commons.io.seq.a3m.parse(allocator, raw);
            defer parsed.deinit();
            for (parsed.ids, parsed.aligned_seqs) |id, aseq| {
                const name = try allocator.dupe(u8, id);
                errdefer allocator.free(name);
                const seq = try allocator.alloc(u8, aseq.len);
                errdefer allocator.free(seq);
                for (aseq, 0..) |c, i| seq[i] = std.ascii.toUpper(c);
                try name_list.append(allocator, name);
                try seq_list.append(allocator, seq);
            }
        },
        .stockholm => {
            // Simple clean Stockholm parser handling multi-block alignments.
            var map = std.StringHashMap(std.ArrayList(u8)).init(allocator);
            defer {
                var mit = map.iterator();
                while (mit.next()) |e| {
                    allocator.free(e.key_ptr.*);
                    e.value_ptr.deinit(allocator);
                }
                map.deinit();
            }
            var order: std.ArrayList([]const u8) = .empty;
            defer order.deinit(allocator);

            var lines = std.mem.splitScalar(u8, raw, '\n');
            while (lines.next()) |raw_line| {
                const line = std.mem.trim(u8, raw_line, " \t\r");
                if (line.len == 0 or line[0] == '#') continue;
                if (std.mem.eql(u8, line, "//")) break;
                const sp = std.mem.indexOfAny(u8, line, " \t") orelse continue;
                const id = line[0..sp];
                const part = std.mem.trimStart(u8, line[sp + 1 ..], " \t");
                if (map.getPtr(id)) |buf| {
                    for (part) |c| {
                        if (c != ' ' and c != '\t') try buf.append(allocator, std.ascii.toUpper(c));
                    }
                } else {
                    const key = try allocator.dupe(u8, id);
                    errdefer allocator.free(key);
                    var buf: std.ArrayList(u8) = .empty;
                    errdefer buf.deinit(allocator);
                    for (part) |c| {
                        if (c != ' ' and c != '\t') try buf.append(allocator, std.ascii.toUpper(c));
                    }
                    try map.put(key, buf);
                    try order.append(allocator, key);
                }
            }
            for (order.items) |k| {
                const buf = map.get(k).?;
                const name = try allocator.dupe(u8, k);
                errdefer allocator.free(name);
                const seq = try allocator.dupe(u8, buf.items);
                errdefer allocator.free(seq);
                try name_list.append(allocator, name);
                try seq_list.append(allocator, seq);
            }
        },
        .phylip => {
            var lines = std.mem.splitScalar(u8, raw, '\n');
            var header_seen = false;
            var expected_taxa: usize = 0;
            var expected_len: usize = 0;
            while (lines.next()) |raw_line| {
                const line = std.mem.trim(u8, raw_line, " \t\r");
                if (line.len == 0) continue;
                if (!header_seen) {
                    var tok = std.mem.tokenizeAny(u8, line, " \t");
                    const n_str = tok.next() orelse return error.MalformedPhylip;
                    const l_str = tok.next() orelse return error.MalformedPhylip;
                    expected_taxa = std.fmt.parseInt(usize, n_str, 10) catch return error.MalformedPhylip;
                    expected_len = std.fmt.parseInt(usize, l_str, 10) catch return error.MalformedPhylip;
                    header_seen = true;
                    continue;
                }
                if (name_list.items.len < expected_taxa) {
                    const sp = std.mem.indexOfAny(u8, line, " \t") orelse return error.MalformedPhylip;
                    const name = try allocator.dupe(u8, line[0..sp]);
                    errdefer allocator.free(name);
                    var seq_buf: std.ArrayList(u8) = .empty;
                    errdefer seq_buf.deinit(allocator);
                    for (line[sp + 1 ..]) |c| {
                        if (c != ' ' and c != '\t') try seq_buf.append(allocator, std.ascii.toUpper(c));
                    }
                    try name_list.append(allocator, name);
                    try seq_list.append(allocator, try seq_buf.toOwnedSlice(allocator));
                } else if (expected_taxa > 0) {
                    // Interleaved continuation not yet needed for simple PHYLIP; append round-robin if needed.
                    break;
                }
            }
            if (name_list.items.len != expected_taxa) return error.MalformedPhylip;
            for (seq_list.items) |s| {
                if (s.len != expected_len) return error.AlignmentLengthMismatch;
            }
        },
    }

    if (name_list.items.len == 0) return error.EmptyAlignment;
    const n_taxa = name_list.items.len;
    const n_sites = seq_list.items[0].len;
    if (n_sites == 0) return error.EmptyAlignment;
    for (seq_list.items[1..]) |s| {
        if (s.len != n_sites) return error.AlignmentLengthMismatch;
    }

    const alpha = forced_alpha orelse detectAlphabet(seq_list.items);
    const states = try allocator.alloc(u8, n_taxa * n_sites);
    errdefer allocator.free(states);
    const masks = try allocator.alloc(u32, n_taxa * n_sites);
    errdefer allocator.free(masks);

    const names = try name_list.toOwnedSlice(allocator);
    errdefer allocator.free(names);
    const seqs = try seq_list.toOwnedSlice(allocator);
    errdefer allocator.free(seqs);

    var msa: Msa = .{
        .allocator = allocator,
        .names = names,
        .seqs = seqs,
        .states = states,
        .masks = masks,
        .n_taxa = n_taxa,
        .n_sites = n_sites,
        .alphabet = alpha,
    };
    msa.encode(alpha);
    return msa;
}

/// Compressed unique alignment column patterns for exact, faster Felsenstein pruning.
pub const SitePatterns = struct {
    allocator: Allocator,
    n_taxa: usize,
    n_patterns: usize,
    n_sites: usize,
    /// Pattern-major masks: `masks[pat * n_taxa + taxon]`.
    masks: []u32,
    /// Multiplicity (number of identical columns) per pattern.
    weights: []f64,
    /// Mapping from original site index `0..n_sites` to pattern index `0..n_patterns`.
    site_to_pattern: []usize,

    pub fn deinit(self: *SitePatterns) void {
        self.allocator.free(self.masks);
        self.allocator.free(self.weights);
        self.allocator.free(self.site_to_pattern);
        self.* = undefined;
    }

    pub fn build(allocator: Allocator, msa: *const Msa) !SitePatterns {
        const n_taxa = msa.n_taxa;
        const n_sites = msa.n_sites;

        const site_to_pattern = try allocator.alloc(usize, n_sites);
        errdefer allocator.free(site_to_pattern);

        // Hash columns of u32 ambiguity masks.
        var map = std.AutoHashMap(u64, std.ArrayList(usize)).init(allocator);
        defer {
            var it = map.valueIterator();
            while (it.next()) |lst| lst.deinit(allocator);
            map.deinit();
        }

        var masks_list: std.ArrayList(u32) = .empty;
        errdefer masks_list.deinit(allocator);
        var weights_list: std.ArrayList(f64) = .empty;
        errdefer weights_list.deinit(allocator);

        const col_buf = try allocator.alloc(u32, n_taxa);
        defer allocator.free(col_buf);

        for (0..n_sites) |site| {
            var hasher = std.hash.Wyhash.init(0x9e3779b97f4a7c15);
            for (0..n_taxa) |t| {
                const m = msa.masks[t * n_sites + site];
                col_buf[t] = m;
                hasher.update(std.mem.asBytes(&m));
            }
            const h = hasher.final();

            var found_pat: ?usize = null;
            if (map.get(h)) |candidates| {
                for (candidates.items) |p| {
                    const p_slice = masks_list.items[p * n_taxa .. (p + 1) * n_taxa];
                    if (std.mem.eql(u32, p_slice, col_buf)) {
                        found_pat = p;
                        break;
                    }
                }
            }

            if (found_pat) |p| {
                weights_list.items[p] += 1.0;
                site_to_pattern[site] = p;
            } else {
                const p = weights_list.items.len;
                try masks_list.appendSlice(allocator, col_buf);
                try weights_list.append(allocator, 1.0);
                site_to_pattern[site] = p;
                const gop = try map.getOrPut(h);
                if (!gop.found_existing) gop.value_ptr.* = .empty;
                try gop.value_ptr.append(allocator, p);
            }
        }

        return .{
            .allocator = allocator,
            .n_taxa = n_taxa,
            .n_patterns = weights_list.items.len,
            .n_sites = n_sites,
            .masks = try masks_list.toOwnedSlice(allocator),
            .weights = try weights_list.toOwnedSlice(allocator),
            .site_to_pattern = site_to_pattern,
        };
    }
};

test "alphabet encoding, ambiguity masks, and site pattern compression" {
    try std.testing.expectEqual(@as(u8, 0), Alphabet.protein.encodeExact('a'));
    try std.testing.expectEqual(@as(u8, 19), Alphabet.protein.encodeExact('V'));
    try std.testing.expectEqual(@as(u8, 255), Alphabet.protein.encodeExact('-'));
    try std.testing.expectEqual(@as(u8, 3), Alphabet.dna.encodeExact('U'));
    try std.testing.expectEqual(@as(u32, 0b0101), Alphabet.dna.ambiguityMask('R'));
    try std.testing.expectEqual(@as(u32, 0b1111), Alphabet.dna.ambiguityMask('-'));

    const fasta =
        ">s1\nACGTAC\n" ++
        ">s2\nACGGAC\n" ++
        ">s3\nACGTAT\n";
    var msa = try parseMsaBytes(std.testing.allocator, fasta, "test.fa", null);
    defer msa.deinit();
    try std.testing.expectEqual(Alphabet.dna, msa.alphabet);
    try std.testing.expectEqual(@as(usize, 3), msa.n_taxa);
    try std.testing.expectEqual(@as(usize, 6), msa.n_sites);

    var pats = try SitePatterns.build(std.testing.allocator, &msa);
    defer pats.deinit();
    // Columns: (A,A,A), (C,C,C), (G,G,G), (T,G,T), (A,A,A), (C,C,T) -> 5 unique patterns.
    try std.testing.expectEqual(@as(usize, 5), pats.n_patterns);
    try std.testing.expectEqual(@as(f64, 2.0), pats.weights[pats.site_to_pattern[0]]);
    try std.testing.expectEqual(pats.site_to_pattern[0], pats.site_to_pattern[4]);
}
