# Third-Party Notices & Attribution

## Project Code License

All Zig source code (`src/`), build scripts (`build.zig`, `build.zig.zon`), Lean 4 formal proofs (`proofs/`), and verification scripts (`scripts/`) in `zphy` are licensed under the **MIT License** (see [LICENSE](LICENSE)).

`zphy` is a clean-room Zig implementation written from published phylogenetic algorithms and peer-reviewed empirical substitution models. **No GPL/LGPL source code was copied or linked into `zphy`.** (In particular, zero source code was copied from IQ-TREE, RAxML, PhyML, FastME, or PAML.)

## Direct Dependencies

| Dependency | License | Usage |
| --- | --- | --- |
| [`N283T/zbiokit-commons`](https://github.com/N283T/zbiokit-commons) (`v0.11.2`) | MIT License | FASTA/A3M/Stockholm parsing, transparent `.gz`/`.zst`/`.lz4` decompression, `parallelForRange` multi-threading, SIMD utilities |

## External Verification & Benchmark Tools (Not Bundled)

These packages are invoked exclusively by the standalone Python verification script (`scripts/verify_zphy_oracle.py`) via `uv run` and are **not** linked, bundled, or distributed with `zphy`:

| Tool | Upstream License | Notes |
| --- | --- | --- |
| [`SciPy`](https://scipy.org/) / [`NumPy`](https://numpy.org/) | BSD-3-Clause | Independent `scipy.linalg.expm` Felsenstein pruning oracle for verifying `zphy` log-likelihoods |
| [`Biopython`](https://biopython.org/) | Biopython License / BSD-3-Clause | Independent `Bio.Phylo.TreeConstruction` Neighbor-Joining oracle and alignment parsing |

## Published Empirical Substitution Matrices

Numerical exchangeability vectors (`s_ij = s_ji`, 190 lower-triangular entries) and stationary frequency vectors (`pi_i`, 20 entries) embedded in `src/models.zig` are the published empirical scientific tables from the peer-reviewed literature (in canonical PAML/Dayhoff order `A R N D C Q E G H I L K M F P S T W Y V`). Eigendecomposition (`D^{1/2} Q D^{-1/2} = U Λ U^T`) is computed cleanly at runtime in pure Zig via symmetric Jacobi iteration:

- **LG**: Le, S. Q., & Gascuel, O. (2008). *An improved general amino acid replacement matrix.* Molecular Biology and Evolution, 25(7), 1307–1320.
- **WAG**: Whelan, S., & Goldman, N. (2001). *A general empirical model of protein evolution derived from multiple protein families using a maximum-likelihood approach.* Molecular Biology and Evolution, 18(5), 691–699.
- **JTT**: Jones, D. T., Taylor, W. R., & Thornton, J. M. (1992). *The rapid generation of mutation data matrices from protein sequences.* Computer Applications in the Biosciences (CABIOS), 8(3), 275–282.

## Core Algorithmic References (Clean-Room Implementations)

- **JC69**: Jukes, T. H., & Cantor, C. R. (1969). *Evolution of protein molecules.* Mammalian Protein Metabolism, 3, 21–132.
- **K2P**: Kimura, M. (1980). *A simple method for estimating evolutionary rates of base substitutions through comparative studies of nucleotide sequences.* Journal of Molecular Evolution, 16(2), 111–120.
- **HKY85**: Hasegawa, M., Kishino, H., & Yano, T. (1985). *Dating of the human-ape splitting by a molecular clock of mitochondrial DNA.* Journal of Molecular Evolution, 22(2), 160–174.
- **TN93**: Tamura, K., & Nei, M. (1993). *Estimation of the number of nucleotide substitutions in the control region of mitochondrial DNA in humans and chimpanzees.* Molecular Biology and Evolution, 10(3), 512–526.
- **GTR**: Tavaré, S. (1986). *Some probabilistic and statistical problems in the analysis of DNA sequences.* Lectures on Mathematics in the Life Sciences, 17, 57–86.
- **Kimura protein distance**: Kimura, M. (1983). *The Neutral Theory of Molecular Evolution.* Cambridge University Press.
- **Discrete Gamma (+Γ4)**: Yang, Z. (1994). *Maximum likelihood phylogenetic estimation from DNA sequences with variable rates over sites: approximate methods.* Journal of Molecular Evolution, 39(3), 306–314.
- **Felsenstein pruning**: Felsenstein, J. (1981). *Evolutionary trees from DNA sequences: a maximum likelihood approach.* Journal of Molecular Evolution, 17(6), 368–376.
- **Neighbor-Joining (NJ)**: Saitou, N., & Nei, M. (1987). *The neighbor-joining method: a new method for reconstructing phylogenetic trees.* Molecular Biology and Evolution, 4(4), 406–425.
- **BioNJ**: Gascuel, O. (1997). *BIONJ: an improved version of the NJ algorithm based on a simple model of sequence data.* Molecular Biology and Evolution, 14(7), 685–695.
- **Balanced Minimum Evolution (BME + NNI)**: Desper, R., & Gascuel, O. (2002). *Fast and accurate phylogeny reconstruction algorithms based on the minimum-evolution principle.* Journal of Computational Biology, 9(5), 687–705.
- **SH-like aLRT branch support**: Anisimova, M., & Gascuel, O. (2006). *Approximate likelihood-ratio test for branches: a fast, accurate, and powerful alternative.* Systematic Biology, 55(4), 539–552; Guindon, S., et al. (2010). *New algorithms and methods to estimate maximum-likelihood phylogenies: assessing the performance of PhyML 3.0.* Systematic Biology, 59(3), 307–321.
- **Robinson-Foulds distance**: Robinson, D. F., & Foulds, L. R. (1981). *Comparison of phylogenetic trees.* Mathematical Biosciences, 53(1–2), 131–147.
- **Jensen-Shannon divergence conservation**: Capra, J. A., & Singh, M. (2007). *Predicting functionally important residues from sequence conservation.* Bioinformatics, 23(15), 1875–1882.
- **Empirical-Bayes site rate (Rate4Site)**: Pupko, T., Bell, R. E., Mayrose, I., Glaser, F., & Ben-Tal, N. (2002). *Rate4Site: an algorithmic tool for the identification of functional regions in proteins by surface mapping of evolutionary determinants within their homologues.* Bioinformatics, 18(Suppl 1), S71–S77.
