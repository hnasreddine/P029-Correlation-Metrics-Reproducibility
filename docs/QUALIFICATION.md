# Release qualification — v1.0.0

The release is a numerical supplement to an analytical article, not an exact certificate. The public repository contains neither the unpublished manuscript nor editorial/research notes. The manuscript-source record identifies the exact R10 Polished baseline; the original Table 1 values are retained separately from the refined table.

## Numerical checks

- Atomic counterexample: 24 configurations; all four moments and relative defect agree with the manuscript's reported values. The response-ratio test includes both signs.
- Weak-coupling checks: sixth-order defect 0.125, fourth-order logarithmic slack 0.04, higher-order coefficient 1/36. The high-precision finite sums converge to the predicted values.
- Three smooth-chain examples: negative defects from one-dimensional quadrature after Gaussian integration. These are floating-point checks, not interval-certified signs.
- Original harmonic and finite Trotter checks: 2,000 and 216 triples respectively; no violations at the stated tolerances. The six-node quadrature is a finite regression, not a continuum convergence test.
- Independent oscillator comparison: second-order differences on a fixed domain at 3999 and 7999 interior nodes, Richardson extrapolation, a wider domain with 60 eigenpairs, and Hermite-basis Hamiltonians of sizes 80 and 120. The extrapolated and basis variances agree within 1e-8 for all three cases. The corrected double-well row uses b=2.04245 and H=1.34113 rather than 2.04244 and 1.34112. No theorem changes.
- The refined table, raw logs, convergence CSVs and JSON report are cross-checked. Reference values and numerical acceptance criteria are separate from fresh calculations.

## Failure detection

Run `python tools/stress_test.py`. The 13 negative cases reject missing/changed/unlisted files, duplicate checksums, symlink substitution, empty counterexample records, nonzero violation counts, NaN, missing oscillator records, wrong cumulant coefficients, inconsistent CSVs even with refreshed digests, protected output paths and disabled assertions. Reproduction does not modify versioned scientific bytes. The checksums detect accidental corruption; authenticity of a release still depends on its pinned Git commit and archived version DOI.

## Environment and limitations

The pinned dependency environment is Linux/Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. A clean extraction and both runners were tested with these installed dependencies. Installation on a fresh networked machine and other OS/Python combinations is not certified. Numerical quadrature and diagonalization are not interval enclosures; no claim of independent mathematical proof certification or historical novelty is made.
