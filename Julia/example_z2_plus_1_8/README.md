# Verified dimension for f(z) = z^2 + 1/8

The verified result is

    1.007344493 < dim_H J(z^2+1/8) < 1.007344494.

This directory contains degree-20 polynomial candidates on the 60
radius-1/4 disks of the paper's Section 4.1, and an independent C++
complex-ball verifier. The verification Taylor order is 44.

## Files

- `lower.bin`, `upper.bin`: the two polynomial certificates.
- `generate.py`: ordinary floating-point candidate generation (NumPy).
- `verify.cc`, `edge.hpp`, `ball.hpp`: independent verifier and arithmetic.
- `reproduce.py`: compile, regenerate, verify both exact decimal trials,
  check the displayed conservative bounds, and reject corrupted fixtures.
- `verification_output.txt`: output from verifying the supplied certificates.
- `construction_and_verification_output.txt`: successful regeneration and verification output.
- `requirements-construction.txt`: pinned NumPy dependency for optional generation.
- `SHA256SUMS.txt`: checksums of the distributed files.

## Reproduce

Use Python 3, a C++17 compiler, and MPFR. The verifier also needs
the GMP header if the MPFR header is absent. On Debian/Ubuntu, suitable
development packages are g++, libmpfr-dev, and libgmp-dev. NumPy is
needed only for optional candidate generation.

To verify the supplied coefficient files, using only Python's standard
library plus the C++ compiler and MPFR/GMP dependencies:

    python reproduce.py --verify-stored

To also regenerate and verify fresh numerical candidates (optional):

    python -m pip install -r requirements-construction.txt
    python reproduce.py

Compilation takes place in a temporary directory. Set the CXX environment
variable to select a compiler. If needed, set MPFR_LIBS to linker flags
such as `-lmpfr`; Linux also supports the installed runtime soname.

These commands were run successfully in the creation environment.
MATLAB is not used in this verification.

## What is proved

The verifier checks the 60 centers and radius 1/4, a repelling fixed point
in the first disk, avoidance of the critical value, both inverse-image
inclusions, exact Hermitian symmetry, and uniform positivity. It bounds
the full transfer residual on every disk, including both retained
coefficient errors and analytic tails. It does not use sample-point
residual testing or an assumption that candidate iteration converges.

The parameter c=1/8 is exact. Each trial is specified by an exact decimal
rational; it is enclosed by a binary64 interval of radius one ulp around
the candidate-generation exponent. All exponent-dependent operations
in verification cover this interval. The Python driver checks exact
decimal containment using fractions, and checks the pressure signs.

With outward rounding for presentation, the verified bounds are:

| Trial | Uniform H bounds | Uniform residual enclosure |
|---|---|---|
| 1.007344493 | [0.4459, 1.5297] | [1.0e-10, 6.6e-10] |
| 1.007344494 | [0.4459, 1.5297] | [-5.5e-10, -6.7e-11] |

For both trials, max ||Q||_1 < 0.844038 and the total omitted analytic
tail contribution on each disk is < 3e-22. The residual intervals also
include arithmetic error in all retained coefficients.

Hyperbolicity is established analytically in Step 1 of the paper:
the closed radius-1/4 disk about zero is mapped into itself, with
derivative modulus at most 1/2. The critical orbit is attracted to a
fixed point. Together with the positive-operator comparison and Bowen's
formula, the verified residual signs give the dimension bracket.

## Arithmetic model and certificate format

The verifier requires IEEE-754 binary64, round-to-nearest and gradual
underflow. It is compiled without fast-math or fused-expression
contraction. Basic complex operations use conservative outward error
radii. Square-root balls are validated by a residual/Rouche check.
Real powers use MPFR at precision 96 with directed rounding. The
standard compiler/libm operations must obey the documented binary64
rounding assumptions; this is not a proof-assistant verification of the
compiler or the arithmetic implementation.

The certificate layout is little-endian: int32 count and degree; binary64
trial; count complex128 centers; count binary64 radii; count pairs of
int32 destinations; and count*(K+1)*(K+1) complex128 coefficients, with
the last index varying fastest. All coefficients are interpreted as
exact binary numbers. Generation is untrusted: it is the verifier's
checks, plus the stated arithmetic model, that establish the result.

## Upload contents

Keep all these files together in `Julia/example_z2_plus_1_8/`.
Upload source code and both `.bin` certificate files; omit any precompiled
`verify` executable and Python cache directories. No separate center/radius
CSV is needed: both certificates contain the geometry, and the verifier
checks the exact expected disk set and both inverse branches.

The `.bin` files are proof input data, not executables. Each coefficient is
interpreted as its exact stored binary rational value. The stored verifier
does not require candidate generation to reproduce identical binary files.
It checks their positivity and residual signs directly.

## Tested environment

Python 3.12.16, g++ 14.2.0, Linux x86_64, NumPy 2.3.5 (generation only).
