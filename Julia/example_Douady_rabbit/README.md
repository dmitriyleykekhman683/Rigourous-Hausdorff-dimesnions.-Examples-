# Rigorous dimension bounds for the Douady rabbit Julia set

This folder reproduces the Douady rabbit example in Section 4.3 of
*Rigorous Hausdorff Dimension Bounds for Quadratic Julia Sets. Part 1*.
The map is `f(z) = z*z + c`, where c is the unique upper half-plane
root of `c^3 + 2*c^2 + c + 1 = 0`. The exact decimal bounds are

    1.39345485630 < dim_H J(z^2+c) < 1.39345485634.

The computation uses 17084 disks, local polynomial degree K=10 in each
of t and conjugate(t), and verification Taylor degree L=24.

## Verify the stored certificates

Requirements: Python 3, a C++17 compiler, and MPFR. This verification
uses only Python's standard library; NumPy is not needed. On
Debian/Ubuntu, suitable development packages are `g++`, `libmpfr-dev`,
and `libgmp-dev`.

From this folder, run:

```bash
python reproduce.py --verify-stored
```

The driver verifies the exact algebraic parameter enclosure and the
geometry, compiles the C++ verifier in a temporary directory, unpacks
both compressed certificates there, and checks positivity and residual
signs. It also checks the exact decimal trial exponents, the conservative
bounds reported in the paper, and rejection of seven invalid or
inconclusive certificates. A successful run ends with:

```text
CERTIFIED: 1.39345485630 < dim_H J(z^2+c_rabbit) < 1.39345485634
```

`verification_output.txt` records a complete successful run. A failed
check terminates with a nonzero exit status. Both Python verification
entry points reject `-O` and `-OO`, since the exact geometry routine uses
assertions.

## Compressed certificates

The supplied files are `lower.bin.gz` and `upper.bin.gz`, each about
19.4 MB. Keep them compressed when uploading this folder. The driver
automatically unpacks them using Python's standard-library `gzip`
module, checking the exact decompressed length and SHA-256 digest.
No manual decompression or extra Python package is needed.

Each decompressed certificate has exactly 33621328 bytes. Its SHA-256 is:

| Certificate | SHA-256 of decompressed bytes |
|---|---|
| lower.bin | `79b230dd96da8b3d3d1dd64a3dbc85b35555ad9259b2c85e2dd9cd6d1d8d1e38` |
| upper.bin | `ff919524e1c131857d747b5996a7099ada257c979f6a80bee6bcb6dd2808b4a9` |

These checks identify the stored inputs. The mathematical acceptance
comes from the independent geometry, positivity, and residual checks.

## Verify parameter and geometry separately

```bash
python verify_rabbit_disks.py
```

This uses exact integers, rational intervals, and integer square roots.
It proves the parameter-root enclosure, validates every nearest-lattice
decision, checks that the center search closes, and checks all 34168
inverse-branch inclusions. The stored `rabbit_disks.csv` is candidate
input whose entries are checked. The routine writes
`rabbit_disk_summary.json` and `verification_report.txt` in this folder.
The full driver also checks that the geometry inside each binary
certificate agrees exactly with the CSV.

The parameter ball is centered at

    -8831462807612647/2^56 + i*6709118349182419/2^53

with radius `2^-55`. Exact rational Rouche inequalities isolate the
specified upper half-plane root. The driver checks that the C++ header
uses the identical dyadic center and radius. Subsequent C++ bounds
include parameter uncertainty, so the result applies to the exact
algebraic parameter.

## Regenerate the polynomial candidates (optional)

```bash
python -m pip install -r requirements-construction.txt
python reproduce.py
```

This verifies the supplied geometry, generates both candidates into a
temporary directory, and independently verifies them. The supplied
compressed certificates are unchanged. Both candidates start from the
constant family and use normalized updates $\sum A C_j A^*$. The
original recorded constructions each used 243 updates and stopping
tolerance `2e-13`. Regenerated coefficients and iteration counts can
depend on NumPy, BLAS, and platform. The final verification tests must
still pass; certification does not assume convergence of the iteration.

The generator writes convergence CSV files and a construction summary
in its output directory. To keep fresh candidates and histories, run:

```bash
python generate.py --degree 10 --output-dir generated_candidates
```

That command constructs candidates only. Run the full reproduction
command above for verified results.

To reconstruct the candidate disk CSV numerically, run the following
after installing the construction requirements:

```bash
python construct_rabbit_disks.py
python verify_rabbit_disks.py
```

The first command overwrites `rabbit_disks.csv` and
`candidate_generation_summary.json` in this folder. It is an untrusted
numerical construction; the second command independently verifies its
output. The stored-certificate run does not require this numerical step.
The recorded disk constructor uses 200 radius-update passes followed by
outward grid rounding; it does not reach its numerical stopping tolerance.
Acceptance follows from the separate final inclusion checks. In the
packaged test, this construction reproduced the verified disk CSV byte
for byte; see `disk_construction_output.txt`.

## Files

| File | Purpose |
|---|---|
| `reproduce.py` | Complete compilation, parameter, geometry, and certificate checks. |
| `verify.cc` | C++ positivity and transfer-residual verifier. |
| `ball.hpp` | Complex-ball arithmetic, parameter enclosure, and MPFR powers. |
| `edge.hpp` | Analytic expansions and omitted-term bounds. |
| `lower.bin.gz`, `upper.bin.gz` | Losslessly compressed stored certificates. |
| `rabbit_disks.csv` | Lattice centers, dyadic radii, and zero-based destinations. |
| `verify_rabbit_disks.py` | Exact parameter and geometry verification. |
| `construct_rabbit_disks.py` | Optional numerical disk construction. |
| `rabbit_disk_summary.json` | Verified geometry summary. |
| `verification_report.txt` | Exact geometry verification report. |
| `candidate_generation_summary.json` | Recorded numerical disk construction settings. |
| `disk_construction_output.txt` | Successful reproduction of the verified disk CSV. |
| `generate.py` | Optional polynomial candidate generation. |
| `requirements-construction.txt` | Pinned NumPy dependency for construction. |
| `verification_output.txt` | Successful stored-certificate verification output. |
| `construction_and_verification_output.txt` | Successful fresh construction and verification output. |
| `ARITHMETIC.txt` | Arithmetic assumptions and analytic bounds. |
| `SHA256SUMS.txt` | Checksums of the distributed files. |
| `.gitignore` | Excludes caches, virtual environments, and generated files. |

The optional `.gitignore` is excluded from `SHA256SUMS.txt`; omitting it
from an upload therefore does not cause a checksum failure. The checksum
file also excludes itself.

## Arithmetic and certified bounds

Every stored binary64 coefficient is interpreted as an exact dyadic
rational. Each exact decimal trial exponent is enclosed by a binary64
interval; the Python driver proves containment using `fractions.Fraction`.
The C++ computations include both arithmetic error and analytic tails.

| Exact trial | Uniform H bounds | Uniform residual enclosure |
|---|---|---|
| 1.39345485630 | [0.9255, 32.210] | [5e-12, 2.1e-10] |
| 1.39345485634 | [0.9255, 32.210] | [-2e-10, -5e-12] |

The bounds hold uniformly on the full complex disks. No sample-grid
assumption is used. Hyperbolicity follows from the superattracting
period-three critical orbit. With the operator comparison and Bowen's
formula established in the paper, the residual signs give the bracket.

The arithmetic model requires IEEE-754 binary64, round-to-nearest,
gradual underflow, and compilation without fast math or expression
contraction. The driver supplies the compiler flags; the C++ verifier
checks rounding mode and gradual underflow at startup. Real powers use
MPFR at 96-bit precision with directed rounding. See `ARITHMETIC.txt`.

Compilation defaults to `g++`; set `CXX` to choose a compiler.
Set `MPFR_LIBS` to override linker flags. Linux tries `-l:libmpfr.so.6`
and then `-lmpfr`; other platforms use `-lmpfr`. Installed `mpfr.h` is
preferred; the public MPFR 4.x ABI fallback requires `gmp.h`.
Binary certificates require a little-endian host, checked by the driver.

The decompressed layout is: int32 disk count N, int32 degree K,
binary64 trial exponent, N complex128 centers, N binary64 radii,
N pairs of int32 destinations, and N*(K+1)*(K+1) complex128
coefficients in C order `h[i,k,l]`.

## Upload and tested environment

Upload this folder as `Julia/example_douady_rabbit/`. Keep all files
together, including both `.bin.gz` files. The package excludes
precompiled executables, uncompressed duplicates, and Python caches.

Tested with Python 3.12.16, g++ 14.2.0, Linux x86_64, and NumPy 2.3.5
for construction. This package uses Python and C++; no MATLAB or
INTLAB execution is claimed.
