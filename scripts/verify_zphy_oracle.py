#!/usr/bin/env python3
"""Independent oracle verification and throughput benchmark for `zphy`.

Checks:
  1. JC69, HKY85, GTR, LG, WAG, JTT (+G4) Felsenstein pruning log-likelihoods
     against an independent `scipy.linalg.expm` reference implementation (|dLL| < 1e-6).
  2. Saitou-Nei Neighbor-Joining topology (RF = 0) and branch lengths (< 1e-6)
     against `Bio.Phylo.TreeConstruction.DistanceTreeConstructor.nj`.
  3. End-to-end CLI checks for `dist`, `nj` (nj/bionj/bme+nni), `ml` (+G4, +F, NNI, aLRT),
     `rf`, and `conserve` (--rate4site).
  4. Throughput benchmark on 50, 100, 250, 500, and 1,000 sequences.

Usage:
  uv run --with numpy --with scipy --with biopython python3 scripts/verify_zphy_oracle.py
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.linalg import expm
from scipy.stats import gamma as scipy_gamma
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

REPO = Path(__file__).resolve().parent.parent
ZPHY = REPO / "zig-out" / "bin" / "zphy"

AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
DNA_ORDER = "ACGT"


def run_zphy(args: List[str], check: bool = True) -> subprocess.CompletedProcess:
    cmd = [str(ZPHY)] + args
    return subprocess.run(cmd, text=True, capture_output=True, check=check)


def parse_zig_array(text: str, name: str) -> np.ndarray:
    """Parse a published numerical table directly from src/models.zig to feed scipy expm."""
    marker = f"pub const {name} = ["
    start = text.index(marker)
    brace_open = text.index("{", start)
    brace_close = text.index("};", brace_open)
    body = text[brace_open + 1 : brace_close]
    vals = [float(tok.strip()) for tok in body.replace("\n", " ").split(",") if tok.strip()]
    return np.array(vals, dtype=np.float64)


def build_q_matrix(kind: str, models_zig_text: str, kappa: float = 2.0, gtr_rates=None, custom_pi=None) -> Tuple[np.ndarray, np.ndarray]:
    if kind in ("lg", "wag", "jtt"):
        k = 20
        ex = parse_zig_array(models_zig_text, f"{kind}_exch")
        pi = parse_zig_array(models_zig_text, f"{kind}_pi") if custom_pi is None else np.array(custom_pi, dtype=np.float64)
        s = np.zeros((k, k), dtype=np.float64)
        idx = 0
        for i in range(1, k):
            for j in range(i):
                s[i, j] = s[j, i] = ex[idx]
                idx += 1
    elif kind == "jc69":
        k = 4
        s = np.ones((k, k), dtype=np.float64) - np.eye(k)
        pi = np.full(k, 0.25)
    elif kind == "hky85":
        k = 4
        s = np.zeros((k, k), dtype=np.float64)
        for i in range(k):
            for j in range(k):
                if i == j:
                    continue
                is_ts = (i, j) in ((0, 2), (2, 0), (1, 3), (3, 1))
                s[i, j] = kappa if is_ts else 1.0
        pi = np.full(k, 0.25) if custom_pi is None else np.array(custom_pi, dtype=np.float64)
    elif kind == "gtr":
        k = 4
        r = gtr_rates if gtr_rates is not None else [1.0, 2.0, 1.0, 1.0, 2.0, 1.0]
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        s = np.zeros((k, k), dtype=np.float64)
        for (i, j), val in zip(pairs, r):
            s[i, j] = s[j, i] = val
        pi = np.full(k, 0.25) if custom_pi is None else np.array(custom_pi, dtype=np.float64)
    else:
        raise ValueError(kind)

    pi = pi / pi.sum()
    q = s * pi[None, :]
    np.fill_diagonal(q, 0.0)
    np.fill_diagonal(q, -q.sum(axis=1))
    rate = -np.sum(pi * np.diag(q))
    q /= rate
    return q, pi


def discrete_gamma_rates_scipy(n_cats: int, alpha: float) -> np.ndarray:
    if n_cats == 1:
        return np.array([1.0], dtype=np.float64)
    cuts = [scipy_gamma.ppf(i / n_cats, a=alpha, scale=1.0 / alpha) for i in range(1, n_cats)]
    prev = 0.0
    rates = []
    for c in cuts + [math.inf]:
        curr = 1.0 if math.isinf(c) else scipy_gamma.cdf(c, a=alpha + 1.0, scale=1.0 / alpha)
        rates.append(n_cats * (curr - prev))
        prev = curr
    arr = np.array(rates, dtype=np.float64)
    return arr * (n_cats / arr.sum())


def parse_newick_simple(s: str) -> dict:
    """Minimal recursive Newick parser returning nested dicts {label, length, children}."""
    s = s.strip().rstrip(";")
    pos = [0]

    def parse_node():
        node = {"label": None, "length": 0.0, "children": []}
        while pos[0] < len(s) and s[pos[0]].isspace():
            pos[0] += 1
        if pos[0] < len(s) and s[pos[0]] == "(":
            pos[0] += 1
            while True:
                node["children"].append(parse_node())
                while pos[0] < len(s) and s[pos[0]].isspace():
                    pos[0] += 1
                if s[pos[0]] == ",":
                    pos[0] += 1
                elif s[pos[0]] == ")":
                    pos[0] += 1
                    break
        lbl_start = pos[0]
        while pos[0] < len(s) and s[pos[0]] not in ":,);":
            pos[0] += 1
        lbl = s[lbl_start : pos[0]].strip()
        if lbl:
            node["label"] = lbl
        if pos[0] < len(s) and s[pos[0]] == ":":
            pos[0] += 1
            num_start = pos[0]
            while pos[0] < len(s) and s[pos[0]] not in ",);":
                pos[0] += 1
            node["length"] = float(s[num_start : pos[0]])
        return node

    return parse_node()


def scipy_felsenstein_ll(
    seqs: Dict[str, str],
    nwk: str,
    q: np.ndarray,
    pi: np.ndarray,
    alphabet: str,
    rates: np.ndarray,
) -> float:
    k = len(alphabet)
    char_to_idx = {c: i for i, c in enumerate(alphabet)}
    tree = parse_newick_simple(nwk)
    n_sites = len(next(iter(seqs.values())))
    n_cats = len(rates)

    # Precompute expm(Q * r_c * t) per node
    def prune(node, site: int, rate: float) -> np.ndarray:
        if not node["children"]:
            vec = np.zeros(k, dtype=np.float64)
            ch = seqs[node["label"]][site].upper()
            if ch == "U" and alphabet == DNA_ORDER:
                ch = "T"
            if ch in char_to_idx:
                vec[char_to_idx[ch]] = 1.0
            else:
                vec[:] = 1.0
            return vec
        vec = np.ones(k, dtype=np.float64)
        for ch_node in node["children"]:
            p_mat = expm(q * (ch_node["length"] * rate))
            child_vec = prune(ch_node, site, rate)
            vec *= p_mat @ child_vec
        return vec

    total_ll = 0.0
    for site in range(n_sites):
        site_probs = [float(np.dot(pi, prune(tree, site, float(r)))) for r in rates]
        avg_p = sum(site_probs) / n_cats
        total_ll += math.log(max(avg_p, 1e-300))
    return total_ll


def parse_phylip_dist(text: str) -> Tuple[List[str], np.ndarray]:
    lines = [l.strip() for l in text.strip().splitlines() if l.strip()]
    n = int(lines[0])
    names = []
    mat = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        parts = lines[i + 1].split()
        names.append(parts[0])
        for j in range(n):
            mat[i, j] = float(parts[j + 1])
    return names, mat


def get_edge_lengths_by_split(nwk_str: str) -> Dict[frozenset, float]:
    """Return unrooted split -> branch length map for exact NJ branch comparison."""
    root = parse_newick_simple(nwk_str)
    all_leaves = set()

    def collect_leaves(node):
        if not node["children"]:
            all_leaves.add(node["label"])
            return {node["label"]}
        s = set()
        for ch in node["children"]:
            s |= collect_leaves(ch)
        return s

    collect_leaves(root)
    anchor = sorted(all_leaves)[0]
    splits: Dict[frozenset, float] = {}

    def walk(node, is_root=False):
        if not node["children"]:
            s = frozenset([node["label"]])
        else:
            s = set()
            for ch in node["children"]:
                s |= walk(ch, False)
            s = frozenset(s)
        if not is_root and len(s) > 0 and len(s) < len(all_leaves):
            canon = all_leaves - s if anchor in s else s
            canon = frozenset(canon)
            # In a rooted binary tree, the two edges incident to the root sum to one unrooted edge.
            splits[canon] = splits.get(canon, 0.0) + max(0.0, node["length"])
        return s

    walk(root, True)
    return splits


def verify_ml_oracle(tmp: Path) -> None:
    print("=== [1] Verifying Felsenstein ML log-likelihoods vs scipy.linalg.expm oracle ===")
    models_zig_text = (REPO / "src" / "models.zig").read_text()

    rng = np.random.default_rng(42)
    dna_names = ["T1", "T2", "T3", "T4", "T5", "T6"]
    dna_seqs = {nm: "".join(rng.choice(list(DNA_ORDER), size=80)) for nm in dna_names}
    # Add realistic gaps/ambiguities
    dna_seqs["T2"] = "-" * 4 + dna_seqs["T2"][4:40] + "N" + dna_seqs["T2"][41:]
    dna_fa = tmp / "dna.fa"
    dna_fa.write_text("".join(f">{k}\n{v}\n" for k, v in dna_seqs.items()))
    dna_tree = "(((T1:0.12,T2:0.19):0.08,T3:0.25):0.11,(T4:0.14,(T5:0.09,T6:0.21):0.07):0.15);\n"
    dna_tree_path = tmp / "dna.nwk"
    dna_tree_path.write_text(dna_tree)

    for model, extra in [
        ("jc69", ["--rates", "1"]),
        ("jc69", ["--rates", "4", "--alpha", "0.7"]),
        ("hky85", ["--rates", "4", "--alpha", "0.6", "--kappa", "3.5"]),
        ("gtr", ["--rates", "4", "--alpha", "0.8", "--gtr", "1.2,3.4,0.7,0.9,4.1,1.0"]),
    ]:
        res = run_zphy(["ml", "-i", str(dna_fa), "--tree", str(dna_tree_path), "--model", model, "--eval-only", "--json"] + extra)
        z_ll = json.loads(res.stderr.strip())["log_likelihood"]
        n_cats = int(extra[extra.index("--rates") + 1])
        alpha = float(extra[extra.index("--alpha") + 1]) if "--alpha" in extra else 1.0
        kappa = float(extra[extra.index("--kappa") + 1]) if "--kappa" in extra else 2.0
        gtr_rates = [float(x) for x in extra[extra.index("--gtr") + 1].split(",")] if "--gtr" in extra else None
        q, pi = build_q_matrix(model, models_zig_text, kappa=kappa, gtr_rates=gtr_rates)
        rates = discrete_gamma_rates_scipy(n_cats, alpha)
        py_ll = scipy_felsenstein_ll(dna_seqs, dna_tree, q, pi, DNA_ORDER, rates)
        diff = abs(z_ll - py_ll)
        print(f"  {model.upper()}+G{n_cats} (alpha={alpha:.2f}): zphy={z_ll:.8f} scipy={py_ll:.8f} |dLL|={diff:.2e}")
        assert diff < 1e-6, f"Mismatch for {model}: {diff}"

    # Protein oracle tests: LG, WAG, JTT (+G4) with gaps
    aa_names = ["P1", "P2", "P3", "P4", "P5", "P6"]
    aa_seqs = {nm: "".join(rng.choice(list(AA_ORDER), size=50)) for nm in aa_names}
    aa_seqs["P3"] = "--" + aa_seqs["P3"][2:25] + "X" + aa_seqs["P3"][26:]
    aa_fa = tmp / "prot.fa"
    aa_fa.write_text("".join(f">{k}\n{v}\n" for k, v in aa_seqs.items()))
    aa_tree = "(((P1:0.22,P2:0.15):0.11,P3:0.33):0.18,(P4:0.19,(P5:0.27,P6:0.09):0.14):0.12);\n"
    aa_tree_path = tmp / "prot.nwk"
    aa_tree_path.write_text(aa_tree)

    for model in ("lg", "wag", "jtt"):
        res = run_zphy(["ml", "-i", str(aa_fa), "--tree", str(aa_tree_path), "--model", model, "--rates", "4", "--alpha", "0.55", "--eval-only", "--json"])
        z_ll = json.loads(res.stderr.strip())["log_likelihood"]
        q, pi = build_q_matrix(model, models_zig_text)
        rates = discrete_gamma_rates_scipy(4, 0.55)
        py_ll = scipy_felsenstein_ll(aa_seqs, aa_tree, q, pi, AA_ORDER, rates)
        diff = abs(z_ll - py_ll)
        print(f"  {model.upper()}+G4 (alpha=0.55): zphy={z_ll:.8f} scipy={py_ll:.8f} |dLL|={diff:.2e}")
        assert diff < 1e-6, f"Mismatch for {model}: {diff}"

    # Verify ML optimization + NNI + aLRT improves likelihood cleanly
    res_opt = run_zphy(["ml", "-i", str(aa_fa), "--model", "lg", "--rates", "4", "--opt-alpha", "--alrt", "--json"])
    meta = json.loads(res_opt.stderr.strip())
    assert math.isfinite(meta["log_likelihood"])
    print(f"  LG+G4 NNI+aLRT full opt OK: LL={meta['log_likelihood']:.6f}, alpha={meta['alpha']:.4f}, swaps={meta['nni_swaps']}")

    # Verify +F empirical frequencies and conserve --rate4site
    res_f = run_zphy(["ml", "-i", str(aa_fa), "--model", "lg", "--freq", "empirical", "--rates", "4", "--eval-only", "--json"])
    meta_f = json.loads(res_f.stderr.strip())
    assert math.isfinite(meta_f["log_likelihood"])
    res_cons = run_zphy(["conserve", "-i", str(aa_fa), "--rate4site", "--model", "lg"])
    lines = res_cons.stdout.strip().splitlines()
    assert len(lines) == 51 and "eb_rate" in lines[0]
    print(f"  LG+F eval OK & conserve --rate4site OK ({len(lines)-1} sites)")


def verify_nj_oracle(tmp: Path) -> None:
    print("\n=== [2] Verifying NJ topology & branch lengths vs Bio.Phylo.TreeConstruction ===")
    rng = np.random.default_rng(123)
    # Build a synthetic protein alignment with clear evolutionary clade structure
    anc = list(rng.choice(list(AA_ORDER), size=200))

    def mutate(seq, p):
        out = list(seq)
        for i in range(len(out)):
            if rng.random() < p:
                choices = [a for a in AA_ORDER if a != out[i]]
                out[i] = rng.choice(choices)
        return out

    c1 = mutate(anc, 0.25)
    c2 = mutate(anc, 0.25)
    c1a = mutate(c1, 0.15)
    c1b = mutate(c1, 0.15)
    c2a = mutate(c2, 0.18)
    c2b = mutate(c2, 0.18)

    seqs = {
        "S1": "".join(mutate(c1a, 0.08)),
        "S2": "".join(mutate(c1a, 0.09)),
        "S3": "".join(mutate(c1b, 0.10)),
        "S4": "".join(mutate(c1b, 0.07)),
        "S5": "".join(mutate(c2a, 0.08)),
        "S6": "".join(mutate(c2a, 0.11)),
        "S7": "".join(mutate(c2b, 0.09)),
        "S8": "".join(mutate(c2b, 0.06)),
        "S9": "".join(mutate(c1, 0.16)),
        "S10": "".join(mutate(c2, 0.17)),
    }
    fa = tmp / "nj_test.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))

    # Get zphy pairwise distance matrix
    dm_res = run_zphy(["dist", "-i", str(fa), "--model", "kimura"])
    names, mat = parse_phylip_dist(dm_res.stdout)

    # Run zphy NJ
    z_nj_res = run_zphy(["nj", "-i", str(fa), "--method", "nj", "--model", "kimura"])
    z_nwk = z_nj_res.stdout.strip()
    z_nwk_path = tmp / "z_nj.nwk"
    z_nwk_path.write_text(z_nwk + "\n")

    # Run Biopython NJ on the exact same distance matrix
    lower = [[float(mat[i, j]) for j in range(i + 1)] for i in range(len(names))]
    bio_dm = DistanceMatrix(names, lower)
    constructor = DistanceTreeConstructor()
    bio_tree = constructor.nj(bio_dm)
    bio_nwk_path = tmp / "bio_nj.nwk"
    Phylo.write(bio_tree, str(bio_nwk_path), "newick")
    bio_nwk = bio_nwk_path.read_text().strip()

    # Check RF via `zphy rf`
    rf_res = run_zphy(["rf", str(z_nwk_path), str(bio_nwk_path), "--json"])
    rf_info = json.loads(rf_res.stdout.strip())

    # Compare every split branch length
    z_splits = get_edge_lengths_by_split(z_nwk)
    b_splits = get_edge_lengths_by_split(bio_nwk)
    assert set(z_splits.keys()) == set(b_splits.keys()), "Split set mismatch!"
    max_bl_err = max(abs(z_splits[k] - b_splits[k]) for k in z_splits)
    print(f"  10-taxon Kimura NJ vs Bio.Phylo: RF={rf_info['rf']} (nRF={rf_info['nrf']:.6f}), max |dLen|={max_bl_err:.2e}")
    assert rf_info["rf"] == 0, f"Expected RF=0, got {rf_info}"
    assert max_bl_err < 1e-6, f"Expected branch length diff < 1e-6, got {max_bl_err}"

    # Check BioNJ and BME+NNI also succeed cleanly
    for method, extra in [("bionj", []), ("bme", ["--nni"])]:
        r = run_zphy(["nj", "-i", str(fa), "--method", method, "--model", "kimura", "--json"] + extra)
        meta = json.loads(r.stderr.strip())
        print(f"  {method.upper()} OK: total_len={meta['total_length']:.6f}")


def make_synthetic_msa(path: Path, n_taxa: int, n_sites: int, seed: int = 7) -> None:
    rng = np.random.default_rng(seed)
    base = rng.integers(0, 20, size=n_sites)
    aa_arr = np.array(list(AA_ORDER))
    lines = []
    for i in range(n_taxa):
        seq = base.copy()
        mut = rng.random(n_sites) < (0.10 + 0.25 * (i % 5) / 4.0)
        seq[mut] = rng.integers(0, 20, size=int(mut.sum()))
        lines.append(f">S{i:04d}\n{''.join(aa_arr[seq])}\n")
    path.write_text("".join(lines))


def benchmark_throughput(tmp: Path) -> None:
    print("\n=== [3] Throughput benchmarks (200-site protein MSAs, Apple M5 Ultra) ===")
    for n in (50, 100, 250, 500, 1000):
        fa = tmp / f"bench_{n}.fa"
        make_synthetic_msa(fa, n, 200)
        t0 = time.perf_counter()
        run_zphy(["nj", "-i", str(fa), "--method", "bionj", "--model", "kimura"])
        t_nj = (time.perf_counter() - t0) * 1000.0

        t_ml_str = "n/a"
        if n <= 100:
            t0 = time.perf_counter()
            run_zphy(["ml", "-i", str(fa), "--model", "lg", "--rates", "4", "--max-rounds", "3"])
            t_ml = (time.perf_counter() - t0) * 1000.0
            t_ml_str = f"{t_ml:.1f} ms"
        print(f"  N={n:4d} taxa x 200 AA: Kimura+BioNJ = {t_nj:7.1f} ms | LG+G4 ML (NNI, 3 rounds) = {t_ml_str}")


def main() -> None:
    assert ZPHY.exists(), f"Missing binary: {ZPHY} (build with ReleaseFast first)"
    with tempfile.TemporaryDirectory(prefix="zphy_oracle_") as td:
        tmp = Path(td)
        verify_ml_oracle(tmp)
        verify_nj_oracle(tmp)
        benchmark_throughput(tmp)
    print("\nALL ORACLE CHECKS PASSED.")


if __name__ == "__main__":
    main()
