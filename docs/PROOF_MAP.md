# Numerical reproduction map (R10 Polished)

| Article location | Computation | Acceptance check |
|---|---|---|
| Proposition 2.3 (`prop:counter`) | 24 atomic configurations | Four moments and relative defect agree with reference values within 1e-9; defect negative |
| Proposition 2.4 (`prop:response-test`) | Response ratios of rare-spin and Ising endpoints at fields 1 and 2, and positive/negative chain tests | Opposite monotonicity and signs; selected examples, not a proof of the universal equivalence |
| Theorem 2.7 and Appendix A | Original high-precision sixth-order and fourth-order slack tests | Coefficients 0.125 and 0.04; relative errors below 0.005 at smallest coupling |
| Appendix A, higher cumulants | Endpoint with zero fourth cumulant, nonzero sixth cumulant; other endpoint Ising | Predicted order-eight coefficient 1/36; relative error below 0.002 at smallest coupling |
| Proposition 2.8 (`prop:smooth`) | Three Gaussian-mixture chains integrated by one-dimensional quadrature | Defects strictly negative at selected admissible parameters; not a uniform sign certification |
| Theorem 2.9 | Original harmonic kernel and quartic Trotter regression | No violations among 2,000 harmonic triples at tolerance 1e-12 or 216 grid triples at tolerance 1e-10 |
| Theorem 2.15, Table 1 | Original two-grid calculation plus Richardson extrapolation and independent Hermite-basis diagonalization | Original rows reproduce baseline; refined rows agree with the independently calculated variances within 1e-8 and reproduce the updated printed table |

The code does not test every assumption of the mathematical proofs, establish continuum Trotter convergence, certify an infinite-volume result, or establish historical originality. The table values are approximations to the analytic lower-bound expression, not certified lower enclosures of the interacting inverse correlation length. All model inputs are explicit in the source files. There is no random sampling of external data.
