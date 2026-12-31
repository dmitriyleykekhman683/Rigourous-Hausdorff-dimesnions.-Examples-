# Rigorous dimension bounds for the Basilica Julia set

This folder reproduces the Basilica example, `f(z) = z*z - 1`, in
Section 4.2 of *Rigorous Hausdorff Dimension Bounds for Quadratic Julia
Sets. Part 1*. The exact decimal dimension bracket is

    1.268354815 < dim_H J(z^2-1) < 1.268354816.

The computation uses 1510 disks, local polynomial degree K=12 in each
of t and conjugate(t), and verification Taylor degree L=36.

## Verify the stored certificates

Requirements: Python 3, a C++17 compiler, and MPFR. No third-party Python
package is needed for this verification. On Debian/Ubuntu, suitable
development packages are `g++`, `libmpfr-dev`, and `libgmp-dev`.

From this folder, run:

```bash
python reproduce.py --verify-stored
```

The driver reconstructs the disks with exact integer/rational arithmetic,
compiles the C++ verifier in a temporary directory, checks both stored
certificates, and checks rejection of seven invalid or inconclusive
certificates. It also checks containment of the exact decimal trial
exponents and the conservative bounds reported in the paper.

A successful run ends with:

```text
CERTIFIED: 1.268354815 < dim_H J(z^2-1) < 1.268354816
```

`verification_output.txt` records a successful complete run. A failed
check terminates with a nonzero exit status. Both Python verification
entry points reject `-O` and `-OO`, because the exact geometry routine
uses assertions.

## Reconstruct the disks separately

```bash
python verify_basilica_disks.py
```

This reconstructs the 1510 centers, radii, and 3020 branch destinations,
and verifies the final geometry. It writes `basilica_disks.csv`,
`basilica_disk_summary.json`, and `verification_report.txt` in this
folder. The full reproduction driver also performs this step. It checks
that the geometry in each binary certificate equals the reconstructed
CSV data exactly.

## Regenerate the polynomial candidates (optional)

```bash
python -m pip install -r requirements-construction.txt
python reproduce.py
```

This reconstructs the geometry, generates new polynomial candidates,
and verifies them, leaving the supplied binary certificates unchanged.
NumPy is needed only for this optional construction. The candidates
start from the constant family and use normalized updates
$\sum A C_j A^*$, followed by exact Hermitian symmetrization in the stored
binary format. Candidate generation is ordinary floating-point
computation; certification does not assume convergence of that iteration.
Regenerated coefficients and iteration counts can depend on NumPy,
BLAS, and platform. The verification checks must still pass.

## Files

| File | Purpose |
|---|---|
| `reproduce.py` | Complete compilation, geometry, certificate, and rejection checks. |
| `verify.cc` | C++ positivity and transfer-residual verifier. |
| `ball.hpp` | Complex-ball arithmetic and directed MPFR real powers. |
| `edge.hpp` | Local analytic expansions and omitted-term bounds. |
| `lower.bin`, `upper.bin` | Stored polynomial certificates, including geometry. |
| `verify_basilica_disks.py` | Exact integer/rational disk construction and verification. |
| `basilica_disks.csv` | Centers, dyadic radii, and zero-based branch destinations. |
| `basilica_disk_summary.json` | Geometric summary. |
| `verification_report.txt` | Exact geometry verification report. |
| `generate.py` | Optional numerical polynomial construction. |
| `requirements-construction.txt` | Pinned NumPy dependency for construction. |
| `verification_output.txt` | Successful stored-certificate run. |
| `construction_and_verification_output.txt` | Successful regeneration and verification run. |
| `ARITHMETIC.txt` | Arithmetic assumptions and analytic bounds. |
| `SHA256SUMS.txt` | Checksums of the distributed files. |
| `.gitignore` | Excludes caches, virtual environments, and compiled executables. |

## Arithmetic and certified bounds

The parameter c=-1 is exact. Every stored binary64 coefficient defines
an exact dyadic rational number. Each exact decimal trial exponent is
enclosed in an interval around its nearest binary64 value; the Python
driver checks this containment using `fractions.Fraction`.

| Exact trial | Uniform H bounds | Uniform residual enclosure |
|---|---|---|
| 1.268354815 | [0.988, 14.418] | [2.8e-10, 4.1e-9] |
| 1.268354816 | [0.988, 14.418] | [-2.0e-9, -1.35e-10] |

The checks apply uniformly on the full complex disks, with retained
coefficient error and omitted analytic terms included. They use no
sampling assumption. Together with hyperbolicity, the positive-operator
comparison, and Bowen's formula explained in the paper, the residual
signs give the stated dimension bounds.

The C++ verifier requires IEEE-754 binary64, round-to-nearest, gradual
underflow, and compilation without fast math or expression contraction.
The driver supplies the corresponding compiler flags; the verifier checks
rounding mode and gradual underflow at startup. Real powers use MPFR
at 96-bit precision with directed rounding. See `ARITHMETIC.txt` for
the error bounds and assumptions.

Compilation defaults to `g++`; set `CXX` to select another compiler.
Set `MPFR_LIBS` to override MPFR linker flags. On Linux the driver tries
`-l:libmpfr.so.6` and then `-lmpfr`; elsewhere it uses `-lmpfr`.
Installed `mpfr.h` is preferred; the header has a minimal public MPFR 4.x
ABI fallback requiring `gmp.h`. The binary certificates require a
little-endian host; the driver rejects other byte orders.

The binary layout is: int32 disk count N, int32 degree K, binary64
trial exponent, N complex128 centers, N binary64 radii, N pairs of int32
destinations, and N*(K+1)*(K+1) complex128 coefficients in C order
`h[i,k,l]`. The `.bin` files are proof data.

## GitHub layout and tested environment

Upload this folder as `Julia/example_z2_minus_1/`, keeping all files
together. Upload both `.bin` files and all source files. Precompiled
executables and Python cache directories are excluded from this package.

Tested with Python 3.12.16, g++ 14.2.0, Linux x86_64, and NumPy 2.3.5
for optional construction. This package uses Python and C++; no MATLAB
or INTLAB execution is claimed.
