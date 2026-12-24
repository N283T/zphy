const std = @import("std");
const build_options = @import("build_options");
const commons = @import("zbiokit_commons");
const zphy = @import("zphy");

const usage_text =
    \\zphy {s} — Phylogenetics & Evolutionary Conservation Engine
    \\
    \\USAGE:
    \\  zphy dist     <msa.fasta|a3m|sto|phy[.gz|.zst]> [OPTIONS]
    \\  zphy nj       <msa.fasta|a3m|sto|phy[.gz|.zst]> [OPTIONS]
    \\  zphy ml       <msa.fasta|a3m|sto|phy[.gz|.zst]> [OPTIONS]
    \\  zphy rf       <tree1.nwk> <tree2.nwk> [--json]
    \\  zphy conserve <msa.fasta|a3m|sto|phy[.gz|.zst]> [OPTIONS]
    \\
    \\DIST OPTIONS:
    \\  -i, --input PATH          Input aligned sequences
    \\  -o, --out PATH            Output PHYLIP distance matrix (default: stdout)
    \\      --model NAME          Protein: kimura (default)|poisson|pdist|lg|wag|jtt
    \\                            DNA: k2p (default)|jc69|tn93|pdist
    \\      --alphabet NAME       Force alphabet: protein | dna
    \\  -t, --threads N           Worker threads (default: 0 = auto)
    \\
    \\NJ OPTIONS:
    \\  -i, --input PATH          Input aligned sequences
    \\  -o, --out PATH            Output Newick tree (default: stdout)
    \\      --method NAME         nj (default) | bionj | bme
    \\      --nni                 Run BME+NNI local topology optimization
    \\      --model NAME          Distance model (default: kimura for protein, k2p for DNA)
    \\      --alphabet NAME       Force alphabet: protein | dna
    \\  -t, --threads N           Worker threads (default: 0 = auto)
    \\      --json                Print summary JSON to stderr
    \\
    \\ML OPTIONS:
    \\  -i, --input PATH          Input aligned sequences
    \\  -o, --out PATH            Output Newick tree (default: stdout)
    \\      --model NAME          lg|wag|jtt (protein) or jc69|hky85|gtr (DNA)
    \\      --rates N             Discrete Gamma rate categories (default: 4; 1 = uniform)
    \\      --alpha F             Gamma shape parameter alpha (default: 0.5)
    \\      --opt-alpha           Optimize Gamma alpha parameter
    \\      --kappa F             HKY85 transition/transversion ratio (default: 2.0)
    \\      --gtr AC,AG,AT,CG,CT,GT  GTR exchangeability rates
    \\      --freq MODE           model (default) | empirical (+F)
    \\      --tree PATH           Initial/fixed Newick tree (skip NJ init)
    \\      --init METHOD         Initial tree method: bionj (default) | nj | bme
    \\      --eval-only           Evaluate log-likelihood only (no opt/NNI)
    \\      --no-nni              Optimize branch lengths only (skip NNI)
    \\      --alrt                Compute SH-like aLRT branch support
    \\      --max-rounds N        Max optimization rounds (default: 6)
    \\      --alphabet NAME       Force alphabet: protein | dna
    \\  -t, --threads N           Worker threads for initial distances (default: 0 = auto)
    \\      --json                Print ML summary JSON to stderr
    \\
    \\RF OPTIONS:
    \\      --json                Emit machine-readable JSON to stdout
    \\
    \\CONSERVE OPTIONS:
    \\  -i, --input PATH          Input aligned sequences
    \\  -o, --out PATH            Output TSV path (default: stdout)
    \\      --bg NAME             JSD background: lg (default)|wag|jtt|uniform
    \\      --no-weights          Disable Henikoff sequence weighting
    \\      --rate4site           Compute empirical-Bayes +G4 posterior site rates
    \\      --tree PATH           Optional Newick tree for --rate4site
    \\      --model NAME          Model for --rate4site (default: lg for protein, jc69 for DNA)
    \\      --rates N             Gamma categories for --rate4site (default: 4)
    \\      --alpha F             Initial Gamma alpha (default: 0.5)
    \\      --alphabet NAME       Force alphabet: protein | dna
    \\  -t, --threads N           Worker threads (default: 0 = auto)
    \\
    \\GENERAL:
    \\  -h, --help                Show help
    \\  -V, --version             Show version
    \\
;

fn fail(comptime fmt: []const u8, args: anytype) noreturn {
    std.debug.print("Error: " ++ fmt ++ "\n", args);
    std.process.exit(2);
}

fn nextArg(args: []const []const u8, idx: *usize, flag: []const u8) []const u8 {
    idx.* += 1;
    if (idx.* >= args.len) fail("{s} requires a value", .{flag});
    return args[idx.*];
}

fn parseFloat(flag: []const u8, s: []const u8) f64 {
    return std.fmt.parseFloat(f64, s) catch fail("invalid float for {s}: {s}", .{ flag, s });
}

fn parseUsize(flag: []const u8, s: []const u8) usize {
    return std.fmt.parseInt(usize, s, 10) catch fail("invalid integer for {s}: {s}", .{ flag, s });
}

fn parseGtrRates(s: []const u8) [6]f64 {
    var out: [6]f64 = undefined;
    var it = std.mem.splitScalar(u8, s, ',');
    var i: usize = 0;
    while (it.next()) |tok| : (i += 1) {
        if (i >= 6) fail("--gtr expects exactly 6 comma-separated values", .{});
        out[i] = std.fmt.parseFloat(f64, tok) catch fail("invalid float in --gtr: {s}", .{tok});
    }
    if (i != 6) fail("--gtr expects exactly 6 comma-separated values", .{});
    return out;
}

fn writeOutput(io: std.Io, out_path: ?[]const u8, bytes: []const u8) !void {
    if (out_path) |path| {
        const file = try std.Io.Dir.cwd().createFile(io, path, .{});
        defer file.close(io);
        var buf: [16 * 1024]u8 = undefined;
        var w = file.writer(io, &buf);
        try w.interface.writeAll(bytes);
        try w.interface.flush();
    } else {
        var buf: [16 * 1024]u8 = undefined;
        var w = std.Io.File.stdout().writer(io, &buf);
        try w.interface.writeAll(bytes);
        try w.interface.flush();
    }
}

fn readSmallFile(alloc: std.mem.Allocator, io: std.Io, path: []const u8) ![]u8 {
    return commons.io.compress.readFileMaybeCompressed(alloc, io, path, 64 * 1024 * 1024);
}

pub fn main(init: std.process.Init) !void {
    const alloc = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(init.arena.allocator());

    if (args.len < 2) {
        std.debug.print(usage_text, .{build_options.version});
        std.process.exit(2);
    }

    const cmd = args[1];
    if (std.mem.eql(u8, cmd, "-h") or std.mem.eql(u8, cmd, "--help")) {
        std.debug.print(usage_text, .{build_options.version});
        return;
    }
    if (std.mem.eql(u8, cmd, "-V") or std.mem.eql(u8, cmd, "--version")) {
        var buf: [64]u8 = undefined;
        try writeOutput(io, null, std.fmt.bufPrint(&buf, "zphy {s}\n", .{build_options.version}) catch unreachable);
        return;
    }

    if (std.mem.eql(u8, cmd, "dist")) {
        try cmdDist(alloc, io, args[2..]);
    } else if (std.mem.eql(u8, cmd, "nj")) {
        try cmdNj(alloc, io, args[2..]);
    } else if (std.mem.eql(u8, cmd, "ml")) {
        try cmdMl(alloc, io, args[2..]);
    } else if (std.mem.eql(u8, cmd, "rf")) {
        try cmdRf(alloc, io, args[2..]);
    } else if (std.mem.eql(u8, cmd, "conserve")) {
        try cmdConserve(alloc, io, args[2..]);
    } else {
        fail("unknown command: {s}\nRun 'zphy --help' for usage.", .{cmd});
    }
}

fn cmdDist(alloc: std.mem.Allocator, io: std.Io, args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var out_path: ?[]const u8 = null;
    var model_opt: ?zphy.dist.DistModel = null;
    var alpha_opt: ?zphy.alphabet.Alphabet = null;
    var n_threads: usize = 0;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-i") or std.mem.eql(u8, a, "--input")) {
            input_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--out")) {
            out_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--model")) {
            const ms = nextArg(args, &i, a);
            model_opt = zphy.dist.DistModel.parse(ms) orelse fail("unknown distance model: {s}", .{ms});
        } else if (std.mem.eql(u8, a, "--alphabet")) {
            const as = nextArg(args, &i, a);
            alpha_opt = zphy.alphabet.Alphabet.parse(as) orelse fail("unknown alphabet: {s}", .{as});
        } else if (std.mem.eql(u8, a, "-t") or std.mem.eql(u8, a, "--threads")) {
            n_threads = parseUsize(a, nextArg(args, &i, a));
        } else if (a.len > 0 and a[0] != '-' and input_path == null) {
            input_path = a;
        } else {
            fail("unknown option for dist: {s}", .{a});
        }
    }

    const in_path = input_path orelse fail("missing input MSA path", .{});
    var msa = try zphy.alphabet.loadMsaFile(alloc, io, in_path, alpha_opt);
    defer msa.deinit();

    const model = model_opt orelse zphy.dist.DistModel.defaultForAlphabet(msa.alphabet);
    var dm = try zphy.dist.computeDistanceMatrix(alloc, &msa, model, n_threads);
    defer dm.deinit();

    var out: std.Io.Writer.Allocating = .init(alloc);
    defer out.deinit();
    try dm.writePhylip(&out.writer);
    try writeOutput(io, out_path, out.written());
}

fn cmdNj(alloc: std.mem.Allocator, io: std.Io, args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var out_path: ?[]const u8 = null;
    var method: zphy.nj.TreeMethod = .nj;
    var run_nni = false;
    var model_opt: ?zphy.dist.DistModel = null;
    var alpha_opt: ?zphy.alphabet.Alphabet = null;
    var n_threads: usize = 0;
    var json_summary = false;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-i") or std.mem.eql(u8, a, "--input")) {
            input_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--out")) {
            out_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--method")) {
            const ms = nextArg(args, &i, a);
            method = zphy.nj.TreeMethod.parse(ms) orelse fail("unknown tree method: {s}", .{ms});
        } else if (std.mem.eql(u8, a, "--nni")) {
            run_nni = true;
        } else if (std.mem.eql(u8, a, "--model")) {
            const ms = nextArg(args, &i, a);
            model_opt = zphy.dist.DistModel.parse(ms) orelse fail("unknown distance model: {s}", .{ms});
        } else if (std.mem.eql(u8, a, "--alphabet")) {
            const as = nextArg(args, &i, a);
            alpha_opt = zphy.alphabet.Alphabet.parse(as) orelse fail("unknown alphabet: {s}", .{as});
        } else if (std.mem.eql(u8, a, "-t") or std.mem.eql(u8, a, "--threads")) {
            n_threads = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--json")) {
            json_summary = true;
        } else if (a.len > 0 and a[0] != '-' and input_path == null) {
            input_path = a;
        } else {
            fail("unknown option for nj: {s}", .{a});
        }
    }

    const in_path = input_path orelse fail("missing input MSA path", .{});
    var msa = try zphy.alphabet.loadMsaFile(alloc, io, in_path, alpha_opt);
    defer msa.deinit();

    const model = model_opt orelse zphy.dist.DistModel.defaultForAlphabet(msa.alphabet);
    var dm = try zphy.dist.computeDistanceMatrix(alloc, &msa, model, n_threads);
    defer dm.deinit();

    var tree = try zphy.nj.buildDistanceTree(alloc, &dm, method, run_nni or method == .bme);
    defer tree.deinit();

    const nwk = try zphy.newick.toNewick(alloc, &tree, .{});
    defer alloc.free(nwk);
    try writeOutput(io, out_path, nwk);

    if (json_summary) {
        std.debug.print(
            "{{\"method\":\"{s}\",\"model\":\"{s}\",\"nni\":{s},\"taxa\":{d},\"sites\":{d},\"total_length\":{d:.8}}}\n",
            .{ method.name(), model.name(), if (run_nni or method == .bme) "true" else "false", msa.n_taxa, msa.n_sites, tree.totalLength() },
        );
    }
}

fn cmdMl(alloc: std.mem.Allocator, io: std.Io, args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var out_path: ?[]const u8 = null;
    var tree_path: ?[]const u8 = null;
    var model_opt: ?zphy.models.ModelKind = null;
    var alpha_opt: ?zphy.alphabet.Alphabet = null;
    var init_method: zphy.nj.TreeMethod = .bionj;
    var n_cats: usize = 4;
    var gamma_alpha: f64 = 0.5;
    var opt_alpha = false;
    var kappa: f64 = 2.0;
    var gtr_rates: [6]f64 = .{ 1.0, 2.0, 1.0, 1.0, 2.0, 1.0 };
    var empirical_freq = false;
    var eval_only = false;
    var no_nni = false;
    var compute_alrt = false;
    var max_rounds: usize = 6;
    var n_threads: usize = 0;
    var json_summary = false;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-i") or std.mem.eql(u8, a, "--input")) {
            input_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--out")) {
            out_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--tree")) {
            tree_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--model")) {
            const ms = nextArg(args, &i, a);
            model_opt = zphy.models.ModelKind.parse(ms) orelse fail("unknown ML model: {s}", .{ms});
        } else if (std.mem.eql(u8, a, "--rates")) {
            n_cats = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--alpha")) {
            gamma_alpha = parseFloat(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--opt-alpha")) {
            opt_alpha = true;
        } else if (std.mem.eql(u8, a, "--kappa")) {
            kappa = parseFloat(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--gtr")) {
            gtr_rates = parseGtrRates(nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--freq")) {
            const fs = nextArg(args, &i, a);
            if (std.ascii.eqlIgnoreCase(fs, "empirical") or std.ascii.eqlIgnoreCase(fs, "f")) {
                empirical_freq = true;
            } else if (std.ascii.eqlIgnoreCase(fs, "model")) {
                empirical_freq = false;
            } else {
                fail("unknown --freq mode: {s}", .{fs});
            }
        } else if (std.mem.eql(u8, a, "--init")) {
            const is = nextArg(args, &i, a);
            init_method = zphy.nj.TreeMethod.parse(is) orelse fail("unknown init method: {s}", .{is});
        } else if (std.mem.eql(u8, a, "--eval-only")) {
            eval_only = true;
        } else if (std.mem.eql(u8, a, "--no-nni")) {
            no_nni = true;
        } else if (std.mem.eql(u8, a, "--alrt")) {
            compute_alrt = true;
        } else if (std.mem.eql(u8, a, "--max-rounds")) {
            max_rounds = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--alphabet")) {
            const as = nextArg(args, &i, a);
            alpha_opt = zphy.alphabet.Alphabet.parse(as) orelse fail("unknown alphabet: {s}", .{as});
        } else if (std.mem.eql(u8, a, "-t") or std.mem.eql(u8, a, "--threads")) {
            n_threads = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--json")) {
            json_summary = true;
        } else if (a.len > 0 and a[0] != '-' and input_path == null) {
            input_path = a;
        } else {
            fail("unknown option for ml: {s}", .{a});
        }
    }

    const in_path = input_path orelse fail("missing input MSA path", .{});
    const forced_alpha = alpha_opt orelse if (model_opt) |mk| mk.alphabet() else null;
    var msa = try zphy.alphabet.loadMsaFile(alloc, io, in_path, forced_alpha);
    defer msa.deinit();

    const model_kind: zphy.models.ModelKind = model_opt orelse switch (msa.alphabet) {
        .protein => .lg,
        .dna => .hky85,
    };
    if (model_kind.alphabet() != msa.alphabet) {
        fail("model {s} does not match alignment alphabet", .{model_kind.name()});
    }

    var tree: zphy.newick.Tree = undefined;
    if (tree_path) |tp| {
        const raw = try readSmallFile(alloc, io, tp);
        defer alloc.free(raw);
        tree = try zphy.newick.parseNewick(alloc, raw);
    } else {
        const dmodel = zphy.dist.DistModel.defaultForAlphabet(msa.alphabet);
        var dm = try zphy.dist.computeDistanceMatrix(alloc, &msa, dmodel, n_threads);
        defer dm.deinit();
        tree = try zphy.nj.buildDistanceTree(alloc, &dm, init_method, init_method == .bme);
    }
    defer tree.deinit();

    var emp_pi: [20]f64 = undefined;
    const custom_pi: ?[]const f64 = if (empirical_freq) blk: {
        msa.estimateFrequencies(emp_pi[0..msa.alphabet.numStates()]);
        break :blk emp_pi[0..msa.alphabet.numStates()];
    } else null;

    const res = try zphy.ml.optimizeTree(alloc, &tree, &msa, .{
        .model = model_kind,
        .n_cats = n_cats,
        .gamma_alpha = gamma_alpha,
        .optimize_alpha = if (eval_only) false else opt_alpha,
        .optimize_branches = !eval_only,
        .optimize_nni = if (eval_only) false else !no_nni,
        .compute_alrt = if (eval_only) false else compute_alrt,
        .max_rounds = max_rounds,
        .custom_pi = custom_pi,
        .kappa = kappa,
        .gtr_rates = gtr_rates,
    });

    const nwk = try zphy.newick.toNewick(alloc, &tree, .{ .include_support = compute_alrt });
    defer alloc.free(nwk);
    try writeOutput(io, out_path, nwk);

    if (json_summary) {
        std.debug.print(
            "{{\"model\":\"{s}\",\"rates\":{d},\"alpha\":{d:.6},\"log_likelihood\":{d:.10},\"taxa\":{d},\"sites\":{d},\"patterns\":{d},\"nni_swaps\":{d},\"rounds\":{d},\"total_length\":{d:.8}}}\n",
            .{ model_kind.name(), n_cats, res.alpha_shape, res.log_likelihood, msa.n_taxa, res.n_sites, res.n_patterns, res.nni_swaps, res.opt_rounds, tree.totalLength() },
        );
    }
}

fn cmdRf(alloc: std.mem.Allocator, io: std.Io, args: []const []const u8) !void {
    var p1: ?[]const u8 = null;
    var p2: ?[]const u8 = null;
    var json_out = false;
    for (args) |a| {
        if (std.mem.eql(u8, a, "--json")) {
            json_out = true;
        } else if (p1 == null) {
            p1 = a;
        } else if (p2 == null) {
            p2 = a;
        } else {
            fail("unexpected argument for rf: {s}", .{a});
        }
    }
    const path1 = p1 orelse fail("rf requires two Newick tree paths", .{});
    const path2 = p2 orelse fail("rf requires two Newick tree paths", .{});

    const raw1 = try readSmallFile(alloc, io, path1);
    defer alloc.free(raw1);
    const raw2 = try readSmallFile(alloc, io, path2);
    defer alloc.free(raw2);

    var t1 = try zphy.newick.parseNewick(alloc, raw1);
    defer t1.deinit();
    var t2 = try zphy.newick.parseNewick(alloc, raw2);
    defer t2.deinit();

    const r = try zphy.newick.robinsonFoulds(alloc, &t1, &t2);
    var buf: [256]u8 = undefined;
    const msg = if (json_out)
        try std.fmt.bufPrint(&buf, "{{\"rf\":{d},\"max_rf\":{d},\"nrf\":{d:.8},\"shared\":{d},\"splits_a\":{d},\"splits_b\":{d},\"taxa\":{d}}}\n", .{ r.rf, r.max_rf, r.nrf, r.shared, r.splits_a, r.splits_b, r.taxa })
    else
        try std.fmt.bufPrint(&buf, "RF={d}\tmax_RF={d}\tnRF={d:.6}\tshared={d}\ttaxa={d}\n", .{ r.rf, r.max_rf, r.nrf, r.shared, r.taxa });
    try writeOutput(io, null, msg);
}

fn cmdConserve(alloc: std.mem.Allocator, io: std.Io, args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var out_path: ?[]const u8 = null;
    var tree_path: ?[]const u8 = null;
    var bg: zphy.conservation.BackgroundKind = .lg;
    var use_weights = true;
    var rate4site = false;
    var model_opt: ?zphy.models.ModelKind = null;
    var alpha_opt: ?zphy.alphabet.Alphabet = null;
    var n_cats: usize = 4;
    var gamma_alpha: f64 = 0.5;
    var n_threads: usize = 0;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-i") or std.mem.eql(u8, a, "--input")) {
            input_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--out")) {
            out_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--tree")) {
            tree_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--bg")) {
            const bs = nextArg(args, &i, a);
            bg = zphy.conservation.BackgroundKind.parse(bs) orelse fail("unknown background: {s}", .{bs});
        } else if (std.mem.eql(u8, a, "--no-weights")) {
            use_weights = false;
        } else if (std.mem.eql(u8, a, "--rate4site")) {
            rate4site = true;
        } else if (std.mem.eql(u8, a, "--model")) {
            const ms = nextArg(args, &i, a);
            model_opt = zphy.models.ModelKind.parse(ms) orelse fail("unknown model: {s}", .{ms});
        } else if (std.mem.eql(u8, a, "--rates")) {
            n_cats = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--alpha")) {
            gamma_alpha = parseFloat(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--alphabet")) {
            const as = nextArg(args, &i, a);
            alpha_opt = zphy.alphabet.Alphabet.parse(as) orelse fail("unknown alphabet: {s}", .{as});
        } else if (std.mem.eql(u8, a, "-t") or std.mem.eql(u8, a, "--threads")) {
            n_threads = parseUsize(a, nextArg(args, &i, a));
        } else if (a.len > 0 and a[0] != '-' and input_path == null) {
            input_path = a;
        } else {
            fail("unknown option for conserve: {s}", .{a});
        }
    }

    const in_path = input_path orelse fail("missing input MSA path", .{});
    var msa = try zphy.alphabet.loadMsaFile(alloc, io, in_path, alpha_opt);
    defer msa.deinit();

    const model_kind: zphy.models.ModelKind = model_opt orelse switch (msa.alphabet) {
        .protein => .lg,
        .dna => .jc69,
    };

    var tree_opt: ?zphy.newick.Tree = null;
    defer if (tree_opt) |*tr| tr.deinit();
    if (tree_path) |tp| {
        const raw = try readSmallFile(alloc, io, tp);
        defer alloc.free(raw);
        tree_opt = try zphy.newick.parseNewick(alloc, raw);
    }

    var res = try zphy.conservation.analyzeConservation(alloc, &msa, .{
        .use_henikoff_weights = use_weights,
        .background = bg,
        .compute_eb_rate = rate4site,
        .tree = if (tree_opt) |*tr| tr else null,
        .model = model_kind,
        .n_cats = n_cats,
        .gamma_alpha = gamma_alpha,
        .n_threads = n_threads,
    });
    defer res.deinit();

    var out: std.Io.Writer.Allocating = .init(alloc);
    defer out.deinit();
    try res.writeTsv(&out.writer);
    try writeOutput(io, out_path, out.written());
}
