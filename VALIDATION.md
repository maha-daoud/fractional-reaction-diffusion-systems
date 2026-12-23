# Preliminary verification

An independent Python/SciPy transcription of the mathematical assembly and fixed-point algorithm was executed. This is not a MATLAB execution and does not establish MATLAB compatibility.

- The reformulated disjoint-triangle integration agrees with the original tensor quadrature formula to a maximum relative matrix difference of approximately 3.13e-10 on the tested meshes.
- The tested fractional stiffness matrices were symmetric and had strictly positive smallest eigenvalues (orders 0.5 and 0.75).
- The manufactured polynomial example was run with d1 = 1, d2 = 2, beta = 3, dt = 0.01 and T = 0.1. Both components converged in the nonlinear iteration. Approximate L2 errors on the polygonal computational domain:

| Target h | s1 | s2 | u error | v error |
|---|---:|---:|---:|---:|
| 0.4 | 0.5 | 0.75 | 0.20365948 | 0.24108510 |
| 0.25 | 0.5 | 0.75 | 0.14752167 | 0.14465918 |

- The local polynomial case (s1 = s2 = 1) also ran.
- The exponential example (s1 = s2 = 0.75, d1 = 1, d2 = 2, beta = 3, target h = 0.25, dt = 0.01, T = 0.1) produced finite nodal values, with final infinity norms about 0.69513 and 0.35492.

These limited checks are not a spatial or temporal convergence-rate certification. The Newton option and MATLAB scripts remain to be tested in MATLAB; run the smoke test before public release.
