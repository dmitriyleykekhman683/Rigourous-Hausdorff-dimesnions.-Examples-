# Verified Hausdorff dimension bounds for 5D continued fractions

This package certifies

```text
3.7 < dim_H J_E < 3.9,
E = N x Z^4, where N = {1,2,3,...},
phi_e(x) = (x+e)/|x+e|^2,
X = closed ball with center (1/2,0,0,0,0) and radius 1/2.
```

The proof uses the manuscript's Section 7 positive-eigenfunction,
derivative, interpolation, pressure, and lattice-tail estimates in
arbitrary dimension. The numerical inequalities are checked using Arb
at 128-bit precision and controlled binary64 rounding errors.

## Run the complete verification

Keep all 12 release files together. Dependencies are pinned and were
tested with Python 3.12. Run Python normally, with assertions enabled;
do not use `-O` or `PYTHONOPTIMIZE`.

```bash
python -m pip install -r requirements.txt
python test_arithmetic.py
python replay.py
python row_bounds.py
```

A successful full replay ends with

```text
CERTIFIED: 3.7 < dim_H J_E < 3.9.
```

The scripts rebuild every retained alphabet and every grid. They
recompute every required nodal inequality from the frozen witnesses.
They do not use saved pass flags or eigenvalues as proof inputs.
The replay first marks `REPLAY_CERTIFICATE.json` as incomplete, then
writes its successful report only after both endpoint checks succeed. The arithmetic tests and rounded-constant
check regenerate their respective reports.

The upper endpoint requires substantially more work than the lower
endpoint. Both use matrix-free verification: no collocation matrix
is assembled during replay.

## Files

```text
README.md
requirements.txt
verify_dimension.py
replay.py
row_bounds.py
test_arithmetic.py
ARITHMETIC_TESTS.json
REPLAY_CERTIFICATE.json
TABLE_ROW_CERTIFICATE.json
endpoint_lower_N24_R8_t3700000.npz
endpoint_upper_N20_R14_t3900000.npz
cf5d_verified_interval.tex
```

The `.npz` files contain strictly positive nodal witnesses and their
exact integer grid, cutoff, endpoint and comparison-type parameters.
Their accuracy as eigenvectors is not assumed. The JSON reports record
verified bounds, residuals, parameters, software versions and witness
SHA-256 hashes. The TeX file is a manuscript insertion with an endpoint
table; it is not a separate executable verifier.

`verify_dimension.py` also contains an optional floating candidate
constructor. SciPy eigenvectors and cubic interpolation only propose
witnesses. Candidate matrix caches are not required for replay.
To reconstruct candidates and immediately verify them, the commands are

```bash
python verify_dimension.py lower --N 24 --R 8 --coarse 8
python verify_dimension.py upper --N 20 --R 14 --coarse 8
```

Candidate reconstruction may produce different positive vectors and
requires more time and memory than replay. Only a successful independent
inequality check constitutes a certificate. After changing any witness,
rerun `replay.py` and `row_bounds.py` to regenerate matching reports.

## Grid and symmetry

The physical box is

```text
H = [0,1] x [-1/2,1/2]^4, h=1/N, N even.
```

The full alphabet and each retained set `|e|<R` are invariant under
sign changes and permutations of the four transverse coordinates.
The unique normalized positive eigenfunction has the same symmetries.
The witness is stored on sorted nonnegative transverse grid indices,
then expanded exactly to the folded box. Grid flattening uses C order
with shape `(N+1,N/2+1,N/2+1,N/2+1,N/2+1)`.

The representative-node count is `(N+1)*binomial(N/2+4,4)`:

| Endpoint | N | R | Representative nodes | Retained signed digits |
|---|---:|---:|---:|---:|
| Lower, t=3.7 | 24 | 8 | 45,500 | 75,183 |
| Upper, t=3.9 | 20 | 14 | 21,021 | 1,313,925 |

Every representative row is checked. Symmetry transfers these exact
matrix inequalities to all grid rows. All signed retained digits
remain explicit in each checked row; their different branch weights
are retained. No numerical symmetry assumption is imposed on independently
computed eigenvectors: the symmetric witness is defined by the exact
integer orbit mapping.

## Interpolation and tail comparisons

For the parameters used here, t>5/2, so the Section 7 constant is

```text
C_(t,h) = t*(2*t+1)*h^2*exp(sqrt(40)*t*h)/2.
```

The proof checks `C_(t,h)<1`. If `M_(t,R)` is the tensor collocation
matrix retaining exactly `|e|<R`, the comparisons are

```text
A_(t,R) = M_(t,R)/(1+C_(t,h)) + C_(R,l)*1*b0^T,
B_(t,R) = M_(t,R)/(1-C_(t,h)) + C_(R,u)*1*b0^T.
```

The origin is representative node zero. The tail correction is added
after interpolation division. The lower check at t=3.7 uses the valid
lower tail coefficient zero, so it uses only the retained finite sum
to obtain a lower bound for the full infinite system.

For completeness, put `p=2*t`, `rho=sqrt(2)`, `c_m=sqrt(m)/2`, and
`omega_m=2*pi^(m/2)/Gamma(m/2)`, for m=4,5. The implemented lattice bounds
are exactly

```text
L_m = omega_m/(p-m)*(R+c_m)^(m-p)*(1+c_m/(R+c_m))^(-p),
U_m = omega_m/(p-m)*(R-c_m)^(m-p)*(1-c_m/(R-c_m))^(-p),
S_l = max(0,(L_5-U_4)/2),
S_u = (U_5-L_4)/2,
C_(R,l) = exp(-sqrt(8)*t/(R-rho))*(1+rho/R)^(-p)*S_l,
C_(R,u) = exp( sqrt(8)*t/(R-rho))*(1-rho/R)^(-p)*S_u.
```

Here `omega_5=8*pi^2/3` and `omega_4=2*pi^2`. The boundary-hyperplane
subtraction, shifted radial factors, and full eigenfunction variation
factor are included.

The accepted nodal bounds are

```text
min_i (A_(3.7,8)*w_lower)_i/(w_lower)_i > 1,
max_i (B_(3.9,14)*w_upper)_i/(w_upper)_i < 1.
```

Positive-matrix comparison and the pressure/spectral-radius identity
therefore imply the claimed strict Hausdorff dimension enclosure.
The two endpoints intentionally use different grids and cutoffs.
`row_bounds.py` independently checks that the outward-rounded constants
printed in the TeX table still preserve both strict signs.

## Arithmetic certificate

1. Every branch-image denominator, cell index, remainder and grid index
   is computed in exact int64 arithmetic. Bounds exclude integer overflow
   and ensure exact conversion of the integers used by binary64 arithmetic.
2. Arb encloses every scalar power `(den/N^2)^(-t)` for every integer
   denominator in a proved encompassing range. Endpoints are exact
   rationals `tUnits/1000000`. Arb also encloses all interpolation and tail
   constants. Each conversion to an outward binary64 bound is followed by
   `nextafter` and checked with Arb.
3. The tensor value is evaluated by 31 nested positive weighted sums.
   Each branch uses ten coordinate divisions, 93 interpolation operations,
   one power multiplication, and one accumulation: 105 nonnegative basic
   floating operations. With `m=256*number_of_digits+2048`, `u=2^(-53)`,
   and `gamma=m*u/(1-m*u)`, the standard positive-sum error bound gives
   `fl(S)/(1+gamma) <= S <= fl(S)/(1-gamma)`.
4. Before evaluation, Arb guards verify that every nonzero intermediate
   remains normal and every intermediate remains finite. The five
   interpolation factors have integer denominators at most `maxden`;
   the guards use the conservative lower scale
   `min(w)*min(power)/(1024*maxden^5)`. Zero terms remain zero.
5. Every remaining scalar division, tail addition, ratio and residual
   is rounded outwards using `nextafter`. Both the strict ratio inequality
   and the corresponding strict residual inequality must pass.

Basic binary64 operations must obey IEEE-754 rounding to nearest.
The program selects and checks that mode; Numba fastmath is disabled.
NumPy transcendental functions and SciPy eigenvalues appear only in
candidate generation, not as proof bounds.

`test_arithmetic.py` independently checks 500 rational geometries,
18 raw transfer-action bounds and 18 corrected-action bounds against
exact Fraction interpolation and separate Arb evaluation. It also
checks the retained alphabet counts at R=3,8,14 (using independent
exact integer convolutions at the larger radii) and the exact symmetry
mapping.
