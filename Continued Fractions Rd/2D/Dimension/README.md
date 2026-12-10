# Verified full-lattice 2D continued-fraction dimension

The system is theta_e(z)=1/(z+e), E=N x Z, on the disk centered at 1/2
with radius 1/2. All signed retained digits satisfy |e|<R. Tail estimates
apply to the complementary alphabet |e|>=R. The analytic hypotheses are
the eigenfunction, interpolation and lattice estimates of Sections 5/7.

The certificate uses N=600, R=400 and the exact decimal endpoints
1.855800 and 1.855848. N=400 attempts did not establish both endpoint signs.

See CERTIFICATE.json and verification_report.md for the actually executed
endpoint tests and their interpretation. No saved floating eigenvalue is
used as proof. Positive witnesses are merely candidates, independently
checked by recomputing the full operator action with certified bounds.

## Reproduction

Install requirements.txt and run:

    python test_arithmetic.py
    python replay.py
    python row_bounds.py

The full replay rebuilds every action from frozen witnesses; it does not
trust reported matrices, eigenvalues, residuals or pass flags. The original
full endpoint actions were executed once; a second full replay was not run
in the authoring session. CERTIFICATE.json records their provenance.

To generate candidates, use verify_dimension.py. Its --coarse option only
controls the candidate eigenproblem; --N controls the grid actually checked.
The candidate phase uses sparse matrices and cubic interpolation. It never
turns an eigs result into a certificate without the full verified action.

## Exact geometry and symmetry

The grid is exact rational (ix/N,iy/N), 0<=ix<=N, 0<=iy<=N/2, with iy
varying fastest. Conjugation symmetry of the full signed alphabet makes
the positive eigenfunction even in the transverse coordinate. Therefore
reflection covers the full rectangular grid with half as many rows.
For the holomorphic map the imaginary coordinate is -(y+n)/|z+e|^2;
folding replaces this by |y+n|/|z+e|^2. All signed digits are still summed
individually. No factor-of-two approximation of a half-alphabet is used.

Branch-image denominators and numerators are computed as int64 integers.
Rounded reciprocal cell guesses are repaired using exact integer remainders;
assertions verify membership in a valid closed grid cell. Grid-face
representations agree exactly as tensor interpolants. Integer-range guards
exclude overflow and keep all integers used as floats below 2^50.

## Certified scalar powers without a dense denominator table

A dense table would need tens of billions of entries. Instead, for an
integer denominator d, its exact binary64 exponent k=floor(log2(d)) and
q=floor(d/2^(k-7)) identify a dyadic bin. Here 128<=q<=255, with

    a=q*2^(k-7), b=(q+1)*2^(k-7), a<=d<b,
    z=(b-d)/b, 0<z<=1/(q+1)<0.008.

Conversion d to binary64 is exact under the range guards. The bucket is
verified independently against Python's exact integer bit_length.

Use the positive binomial expansion

    (d/N^2)^(-t)=(b/N^2)^(-t)*sum_{j>=0} (t)_j/j! * z^j.

The first six terms give the lower polynomial. The remainder is bounded
by a6*zmax^6/(1-((t+6)/7)*zmax); subsequent term ratios decrease for t>1.
Arb at 128 bits bounds each scaled coefficient and the upper remainder,
which is included in the constant coefficient of the upper polynomial.
The stored binary64 lower/upper coefficients are explicitly outward bounds.
No floating pow, exp or log evaluation is trusted in the full action.

A coefficientwise ratio kappa proves P_upper(z)<=kappa*P_lower(z) for z>=0.
This also lets one sum with either polynomial and enclose both sides of
the true retained action, allowing either strict pressure sign to be tested
at each endpoint using the same witness and one full positive sum.

## Floating arithmetic enclosure

The action uses nonnegative nested bilinear interpolation and the positive
power polynomial. There are fewer than 40 floating operations per branch.
For m=96*#branches+1024, u=2^-53, gamma=m*u/(1-m*u), the exact polynomial
sum lies between fl(S)/(1+gamma) and fl(S)/(1-gamma). All further divisions,
kappa scalings, tail additions, ratios and residuals use outward nextafter.
Normality/overflow guards use Arb. Numba fastmath is disabled; IEEE-754
round-to-nearest is explicitly selected and checked.

The matrices are

    A=M/(1+Ch)+Cl*1*b0', B=M/(1-Ch)+Cu*1*b0',
    Ch=5*t*(2*t+1)/16*h^2*exp(sqrt(10)*t*h), t>3/2.

The tail is added AFTER the interpolation division. Cl/Cu include the
cube-integral L_m/U_m lattice bounds, the hyperplane subtraction, shifted
radial factors, and the full eigenfunction variation factor.

A proof requires all lower ratios >1 and lower residuals >0, or all upper
ratios <1 and upper residuals <0. A failed test is inconclusive unless the
opposite strict pressure sign is itself certified. The code reports both.

Independent tests use Fraction geometry and independent Arb exponentials,
including production-size denominators and all dyadic bin edges.
JSON floats are exact binary64 round-trip values. Human-readable inequality
bounds are rounded outwards. MATLAB/INTLAB was not run.

## Candidate regeneration and report provenance

To regenerate fresh proposals and check them, run:

    python verify_dimension.py lower --N 600 --coarse 100
    python verify_dimension.py upper --N 600 --coarse 200

The packaged proposals were resampled by prepare_finer.py from the enclosed
coarse-grid vectors. This resampling is optional for the proof: replay.py
uses the frozen final positive vectors and checks every node. Coarse-vector
accuracy, resampling accuracy and sampled diagnostics are never assumed.

assemble_certificate.py collects the saved reports of the actually executed
full checks, rather than rerunning them. row_bounds.py verifies that the
rounded table coefficients themselves preserve the strict signs. The table
uses a common endpoint interpolation bound, the lower-tail coefficient at
the lower endpoint, and the upper-tail coefficient at the upper endpoint.
