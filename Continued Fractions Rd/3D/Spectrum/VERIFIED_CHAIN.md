# Verified full dimension spectrum in 3D

The complete replay verifies 15 links, 29 pressure signs, and 453,261
grid-node inequalities. Each bound below is recomputed from a positive
witness using Arb and controlled binary64 rounding. Upper ratios are
rounded upwards and lower ratios downwards to eight decimal places.
The full scalar bounds, residuals, witness hashes and software versions
are recorded in `REPLAY_CERTIFICATE.json`.

The deleted sets are specified exactly in `CERTIFICATE.json`. In the table:

- B = {(1,-1,0),(1,1,0),(1,0,-1),(1,0,1)}.
- C = {(1,-2,0),(1,2,0),(1,0,-2),(1,0,2)}.
- T = {(1,-1,0),(1,0,-1)}.
- u = (1,0,0), v = (2,0,0).
- Q(e) = (2*e1+1)^2 + 4*e2^2 + 4*e3^2, with e in N x Z x Z.

| Step | Deleted set D | Endpoint a | Previous endpoint b | Q cutoff | Retained k0 | Upper ratio bound | Lower ratio bound |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | empty | 2.573455 | 3.000000 | 677 | 4092 | 0.99599819 | -- |
| 2 | empty | 2.552329 | 2.573455 | 257 | 887 | 0.99608513 | 1.00275791 |
| 3 | {v} | 2.544331 | 2.552329 | 245 | 826 | 0.99606690 | 1.02138889 |
| 4 | C | 2.517261 | 2.544331 | 241 | 803 | 0.99622283 | 1.00053065 |
| 5 | C union {v} | 2.508270 | 2.517261 | 229 | 738 | 0.99620238 | 1.03500105 |
| 6 | T | 2.475331 | 2.508270 | 221 | 696 | 0.99649474 | 1.00038627 |
| 7 | C union {u} | 2.434000 | 2.475331 | 205 | 605 | 0.99576576 | 1.00373612 |
| 8 | B union {v} | 2.390000 | 2.434000 | 189 | 553 | 0.99122488 | 1.00687280 |
| 9 | B union {v} | 2.380000 | 2.390000 | 173 | 469 | 0.99665940 | 1.08288271 |
| 10 | B union {v} | 2.375446 | 2.380000 | 165 | 428 | 0.99692862 | 1.10153867 |
| 11 | B union C | 2.344355 | 2.375446 | 161 | 417 | 0.99709338 | 1.09270699 |
| 12 | B union {u} | 2.284032 | 2.344355 | 149 | 360 | 0.99823478 | 1.04080361 |
| 13 | B union C union {u,v} | 2.219045 | 2.284032 | 129 | 291 | 0.99831089 | 1.10555583 |
| 14 | {Q<=25} | 2.074668 | 2.219045 | 109 | 202 | 0.99882810 | 1.07378575 |
| 15 | {Q<=45} | 1.857000 | 2.074668 | 77 | 73 | 0.54862464 | 1.15407455 |

Every upper test uses N=32. Lower tests use N=32 except steps 2, 6 and 7,
which use N=48. Lower truncation radii are R=24 at steps 2, 4 and 7,
and R=16 at the other steps. Step 6 uses the full box for both pressure
tests; every other step uses the reflection-invariant quarter-box.

The initial endpoint b=3 is an ambient bound. The first row contributes
[a,h(E)], whose nonemptiness follows from the second row's lower test.
Every subsequent row contributes [a,b], with exact shared endpoints.

The terminal interval is [0,1.857000]. After deleting {Q<=45}, exactly
50 digits, the one-map prefix has pressure zero at exponent zero. At
1.857000, the 1715-map subsystem {49<=Q<=400} has a sum of infimum-derivative
weights greater than 1.12624415. The all-index norm-tail certificate
completes the spectrum-lemma argument for this interval.

All finite norm-tail shell checks pass through Q=65536, and the analytic
infinite completion passes for each exponent, including the terminal one.
The links and terminal interval therefore establish DS(S_E)=[0,h(E)]
under the paper's spectrum lemma with K=4 and its Section 7 derivative,
interpolation and lattice-tail estimates.
