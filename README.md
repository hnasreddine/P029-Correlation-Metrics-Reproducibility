# P029 — Correlation metrics: code and numerical data

Reproducibility materials for *Correlation Metrics for Classical and Quantum Anharmonic Ferromagnets* (R10 Polished source archive; Table 1 precision refined before submission).

Author: Hassan Nasreddine ([ORCID 0009-0001-0339-0978](https://orcid.org/0009-0001-0339-0978)). Software version **1.0.0**.

The paper is analytical. This archive reproduces its numerical examples and supplies regression checks; it is not a computer-assisted proof or an interval-certified numerical enclosure. The mathematical statements and their proofs belong to the article.

## Contents

- `REPRODUCIBILITY/code/`: the two original supplementary programs, preserved byte-for-byte, additional classical regressions, and an independent oscillator-basis comparison.
- `REPRODUCIBILITY/reference/`: the original and refined Table 1 and hashes identifying the exact source archive.
- `REPRODUCIBILITY/data/`: recorded output, a machine-readable verification report, convergence data and the reproduced table.
- `docs/PROOF_MAP.md`: link between each numerical check and the article.
- `tools/verify_release.py`, `RELEASE_MANIFEST.json`, `SHA256SUMS.txt`: archive integrity.

## Reproduce

Tested on Linux with Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. No network access is needed after the dependencies are installed. A virtual environment is recommended.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-tested.txt
bash RUN_PRECOMPUTED.sh
bash RUN_REPRODUCE.sh
python tools/stress_test.py
```

`RUN_PRECOMPUTED.sh` checks the recorded files and their numerical acceptance criteria, without rerunning the scientific computations. `RUN_REPRODUCE.sh` first verifies the archive, then recalculates all checks and produces `REPRODUCIBILITY/generated/table_1.csv`, `convergence.csv`, raw program outputs and `verification_report.json`. It checks the fresh table against the manuscript values and cross-checks the CSV files and logs; it compares the selected numerical outcomes to the explicit acceptance criteria in `tools/reproduce.py`. It exits nonzero on a failure. `tools/stress_test.py` exercises 13 rejection cases, including missing or corrupted files, altered numerical evidence with recomputed hashes, and disabled Python assertions. Generated results are ignored by the release manifest; the original inputs are not changed. Floating-point results are tested within declared tolerances, not by demanding binary-identical outputs across machines.

## Numerical methods

The three-site finite sums use 80-digit mpmath arithmetic for the new tests (70 digits in the original program). The smooth-chain test analytically integrates the two Gaussian coordinates within each mixture component and integrates the remaining quartic coordinate by adaptive quadrature. Harmonic checks use the exact Gaussian kernel formula evaluated in floating point, with a fixed RNG seed and 2,000 triples. A separate small finite Trotter example uses a six-node Gauss–Hermite rule in each of six dimensions. The original oscillator examples use centered second-order finite differences on two domains with Dirichlet endpoints and the lowest 40 eigenpairs. The refined table uses Richardson extrapolation on [-10,10] (3999 and 7999 nodes), checks the wider [-12,12] domain with 9599 nodes and 60 eigenpairs, and compares with an independently assembled Hermite-basis Hamiltonian of sizes 80 and 120. The two numerical routes agree in variance within 1e-8. The second table row changes from b=2.04244, H=1.34112 to b=2.04245, H=1.34113; the submission table must use the refined numbers. These convergence diagnostics are not error enclosures. The first transition energy squared in the recorded output is auxiliary, not a computation of the minimum level spacing used by spectral rigidity criteria.

## Citation and licensing

Cite the DOI assigned to the exact archived release on Zenodo together with the article. The intended immutable release tag is `v1.0.0`; use the version-specific DOI assigned to that release, not the mutable main branch. Metadata are supplied in `CITATION.cff` and `.zenodo.json`. Code and author-generated numerical data use BSD-3-Clause (see `LICENSE` and `DATA_LICENSE.md`).
