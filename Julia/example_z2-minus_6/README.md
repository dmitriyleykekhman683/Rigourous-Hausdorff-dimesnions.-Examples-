# Rigorous dimension bounds for the Julia set of z² − 6

This folder reproduces the two-disk example in Section 4.8 of
*Rigorous Hausdorff Dimension Bounds for Quadratic Julia Sets. Part 1*.

The map is `f(z) = z*z - 6`. The disks have centers `+5/2` and `-5/2`,
both with radius `1`. The verifier checks the geometry directly, so no
separate disk-data file is required.

## Certified results

| Candidate degree K | Construction updates | Verification degree L | Certified bounds for d = dim_H J |
| --- | --- | --- | --- |
| 0 | 0 | Analytic | 1/3 < d < 2/3 |
| 1 | 20 | 2 | 0.44 < d < 0.462 |
| 2 | 20 | 2 | 0.449 < d < 0.455 |

K is the degree in each of `t` and `conjugate(t)` separately. Both
nonconstant candidates were constructed at `s0 = 0.4519` and normalized
by a common scalar. The same stored family is tested at both ends of
its stated dimension bracket.

## Verify the stored certificates

From this directory, run:

```sh
python -m pip install -r requirements.txt
python verify_three_cases.py
```

Verification requires only Python and mpmath. NumPy is not required.
A successful run includes:

```text
PASS K=0: 1/3 < dim_H J(z^2-6) < 2/3.
PASS K=1: 0.44 < dim_H J(z^2-6) < 0.462.
PASS K=2: 0.449 < dim_H J(z^2-6) < 0.455.
All three stored certificates verified.
```

The program also prints geometric bounds and the scalar residual checks.
`verification_output.txt` records a successful run. A failed check stops
the program with a nonzero exit status. The verifier refuses to run with
Python's `-O` or `-OO` options, which would disable its assertions.

## Reproduce the numerical candidate construction (optional)

```sh
python -m pip install -r requirements-construction.txt
python construct_candidates.py
```

This performs twenty normalized updates from the constant family for
each of K=1 and K=2, rounds the coefficients to twelve decimal places,
and compares them with the stored certificate. The recorded run reports
`True` for both comparisons; see `construction_output.txt`.
The construction script does not overwrite the certificate data.
Certification checks the saved polynomials directly and does not assume
that the numerical iteration has converged.

## Files

| File | Purpose |
| --- | --- |
| `verify_three_cases.py` | Checks the geometry, positivity, and residual signs for all three cases. |
| `certificates.json` | Exact decimal coefficients, combined matrices, endpoints, and displayed scalar bounds for K=1 and K=2. |
| `requirements.txt` | Dependency needed for verification. |
| `construct_candidates.py` | Optional numerical construction of the stored candidates. |
| `requirements-construction.txt` | Dependencies for the optional construction. |
| `verification_output.txt` | Successful verification output. |
| `construction_output.txt` | Successful construction and comparison output. |
| `SHA256SUMS.txt` | Checksums identifying the distributed source, data, requirements, and logs. |

## Arithmetic and verification method

The strings in `certificates.json` define exact rational numbers, including
the real polynomial coefficients and the trial exponents. Translation and
combination of the inverse branches use Python's exact `Fraction` arithmetic.
The remaining operations use `mpmath.iv` at sixty decimal digits with outward
interval enclosures, including conversion of the exact rationals.

The verifier checks:

1. The repelling fixed point `beta=3` lies in the positive disk.
2. Both disks avoid the critical value `-6`.
3. Both inverse branches map each disk strictly into its prescribed destination.
4. The K=0 residual inequalities hold by the explicit analytic bounds.
5. The stored K=1 and K=2 coefficient matrices are real symmetric and the
   corresponding polynomials have positive lower bounds on the full disks.
6. The combined branch matrices agree exactly with the stored rational data.
7. The residual signs at both trial exponents hold uniformly on the full
   complex disks, including explicit bounds on the omitted Taylor terms.

The analytic justification is in Section 4.8: the residual signs establish
opposite pressure signs, and Bowen's formula gives the dimension bounds.
The numerical verification uses no grid sampling.

## Tested environment

- Python 3.12.16
- mpmath 1.3.0
- NumPy 2.3.5 for optional construction only

The interval verification uses mpmath's real interval operations and Python's
exact integers and rational arithmetic. No MATLAB, INTLAB, or C++ compiler
is needed for this example.
