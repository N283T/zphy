# zphy

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25595769.svg)](https://doi.org/10.5281/zenodo.25595769)

Clean-room MIT pure-Zig 0.17.1 **Phylogenetics & Evolutionary Conservation Engine**, built on [`zbiokit-commons`](https://github.com/N283T/zbiokit-commons) and formally verified in pure Lean 4 (no Mathlib).

## Features

- **Distance Matrices & Fast Trees (`zphy dist`, `zphy nj`)**
  - Multi-threaded SIMD protein (`pdist`, `poisson`, `kimura`, and ML pairwise `lg`/`wag`/`jtt`) and DNA (`pdist`, `jc69`, `k2p`, `tn93`) evolutionary distance estimation.
  - Exact **Neighbor-Joining** (Saitou & Nei 1987), **BioNJ** (Gascuel 1997), and **BME + NNI** (FastME-style; Desper & Gascuel 2002).
- **Maximum-Likelihood Phylogenetics (`zphy ml`, `zphy rf`)**
  - Published **LG** (Le & Gascuel 2008), **WAG** (Whelan & Goldman 2001), **JTT** (Jones, Taylor & Thornton 1992), plus **JC69**, **HKY85**, and **GTR** with runtime symmetric Jacobi eigendecomposition (`+F` empirical frequencies supported) and discrete **+Γ4** rate heterogeneity (Yang 1994).
  - SIMD **Felsenstein pruning** with pattern compression and per-node log-scaling against underflow.
  - O(K) spectral-factored damped Newton-Raphson branch-length optimization, **NNI topology search**, and **SH-like aLRT** branch support (Anisimova & Gascuel 2006; Guindon et al. 2010).
  - Newick `.nwk` reader/writer and exact unrooted **Robinson-Foulds** (`RF` / `nRF`) distance (`zphy rf`).
- **Site-Wise Evolutionary Conservation (`zphy conserve`)**
  - Shannon entropy (bits and normalized conservation `[0, 1]`).
  - Gap-weighted **Jensen-Shannon divergence** (Capra & Singh 2007) with optional Henikoff (1994) position-based sequence weighting.
  - Empirical-Bayes **+Γ4 posterior site rate** (`--rate4site`, Rate4Site-style; Pupko et al. 2002) with Z-scores.
- **Pure Lean 4 Formal Verification (`proofs/TreeMetricsSoundness.lean`)**
  - Zero Mathlib, zero `sorry`, zero custom `axiom`s (`< 0.5 s`).
  - Proves 4-taxon additive tree **Saitou-Nei Q-criterion cherry identification**, exact **NJ branch-length recovery**, reduction additivity, and **BME NNI strict optimality** (integer-scaled exact algebra).
  - Proves **Felsenstein pruning log-scaling invariance**: scaling internal partial likelihoods by `s_u > 0` shifts `log L` by `∑ log(s_u)`, preserving exact unscaled recovery, likelihood ratios, and optima.
  - Proves **Robinson-Foulds metric axioms**: reflexivity (`RF(T, T) = 0`), symmetry, upper bound (`≤ |A| + |B|`), zero characterization, and triangle inequality.

## Usage

```bash
# Build native ReleaseFast binary
zig build -Doptimize=ReleaseFast

# Pairwise distance matrix (auto-detects protein/DNA and .gz/.zst/.lz4)
zig-out/bin/zphy dist -i msa.fasta --model lg -o dist.phy

# Fast distance trees: NJ, BioNJ, BME+NNI
zig-out/bin/zphy nj -i msa.fasta --method nj --model kimura -o tree_nj.nwk
zig-out/bin/zphy nj -i msa.fasta --method bionj --model kimura -o tree_bionj.nwk
zig-out/bin/zphy nj -i msa.fasta --method bme --nni --model kimura -o tree_bme.nwk

# Maximum-likelihood inference (LG+G4, NNI, SH-like aLRT support)
zig-out/bin/zphy ml -i msa.fasta --model lg --rates 4 --opt-alpha --alrt --json -o tree_ml.nwk

# Evaluate fixed tree log-likelihood without optimization (DNA HKY85+G4)
zig-out/bin/zphy ml -i dna.fasta --tree tree.nwk --model hky85 --kappa 3.5 --rates 4 --alpha 0.6 --eval-only --json

# Robinson-Foulds topological distance
zig-out/bin/zphy rf tree1.nwk tree2.nwk --json

# Site-wise conservation (entropy, JSD, and Rate4Site-style empirical-Bayes Gamma+4 rates)
zig-out/bin/zphy conserve -i msa.fasta --bg lg --rate4site -o conservation.tsv
```

Supported alignment formats: FASTA, A3M, Stockholm, and sequential PHYLIP (transparently compressed `.gz`, `.zst`, `.lz4` via `zbiokit-commons`).

## Verification & Benchmarks

Verified via `uv run --with numpy --with scipy --with biopython python3 scripts/verify_zphy_oracle.py` on macOS ARM64 (Apple M5 Ultra, Zig 0.17.1, Lean 4.36.0):

### 1. Felsenstein Log-Likelihood vs Independent `scipy.linalg.expm` Oracle

| Model | `zphy` logL | `scipy` logL | `|ΔlogL|` |
| --- | ---: | ---: | ---: |
| JC69 (uniform) | `-827.84030003` | `-827.84030003` | `2.43e-11` |
| JC69+Γ4 (`α=0.70`) | `-795.34633102` | `-795.34633102` | `4.31e-11` |
| HKY85+Γ4 (`α=0.60, κ=3.5`) | `-813.96020078` | `-813.96020078` | `5.17e-11` |
| GTR+Γ4 (`α=0.80`) | `-822.35721828` | `-822.35721828` | `6.37e-12` |
| LG+Γ4 (`α=0.55`) | `-1087.54064214` | `-1087.54064214` | `4.84e-11` |
| WAG+Γ4 (`α=0.55`) | `-1066.18670454` | `-1066.18670454` | `7.28e-12` |
| JTT+Γ4 (`α=0.55`) | `-1074.24128782` | `-1074.24128782` | `6.37e-12` |

### 2. Saitou-Nei NJ vs `Bio.Phylo.TreeConstruction`

- 10-taxon protein alignment (Kimura distance): `RF = 0` (`nRF = 0.000000`), `max |Δlength| = 1.00e-08` (matches Newick formatting precision).

### 3. Throughput (200-AA Protein Alignments, Apple M5 Ultra)

| Taxa (`N`) | Kimura + BioNJ | LG+Γ4 ML (NNI, 3 rounds) |
| ---: | ---: | ---: |
| 50 | `4.6 ms` | `2,495.6 ms` |
| 100 | `6.1 ms` | `11,482.8 ms` |
| 250 | `11.0 ms` | — |
| 500 | `40.3 ms` | — |
| 1,000 | `277.5 ms` | — |

> **Performance note / limitation**: The current ML engine recomputes conditional likelihood vectors per edge during branch-length optimization and NNI sweeps rather than maintaining cached incremental traversal buffers (as in IQ-TREE/RAxML). That keeps the implementation concise, clean-room, and easy to verify, at the cost of `O(N²)` pruning work per round on large trees. Distance-based trees (`nj`, `bionj`, `bme`) scale comfortably to 1,000+ taxa in sub-second time.

## Mandatory Local Checks

```bash
lean proofs/TreeMetricsSoundness.lean
zig fmt --check src/ build.zig
zig build test --summary all
zig build -Dtarget=x86_64-linux-gnu
zig build -Doptimize=ReleaseFast
```

## License

MIT License — see [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). Zero GPL/LGPL source code was copied or linked.
