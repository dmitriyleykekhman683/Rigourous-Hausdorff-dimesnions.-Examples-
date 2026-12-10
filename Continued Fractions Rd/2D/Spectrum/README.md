# Executed 2D holomorphic continued-fraction spectrum certificate

The system is theta_e(z)=1/(z+e), E=N+iZ, on the closed disk centered at
1/2 with radius 1/2. The executed proof establishes DS(S_E)=[0,h(E)] using
the manuscript's spectrum lemma with K=4, eigenfunction derivative bounds,
and lattice-sum estimates.

The completed computation has eight overlapping spectrum links, followed
by the terminal interval [0,1.232]. All fifteen pressure tests passed at
all 4225 nodes of their full square grids: 63,375 node checks in total.
The norm-tail condition is proved for every subsequent index, including
an analytic completion beyond the finite shell enumeration.

## Reproduce the verification

Install the pinned dependencies in requirements.txt, then run:

    python test_arithmetic.py
    python verify_chain.py

The replay reads the frozen positive witnesses in the .npz files. It
rebuilds every alphabet and recomputes all pressure signs, exact endpoint
joins, terminal conditions and infinite norm-tail tests. Saved booleans,
residuals and eigenvalues are not trusted. A successful replay ends with:

    INDEPENDENT REPLAY: FULL 2D DIMENSION SPECTRUM CERTIFIED.

The complete replay result is REPLAY_CERTIFICATE.json. VERIFIED_CHAIN.md
provides a compact table. section6_verified_chain.tex is the manuscript
replacement generated from the replay certificate. make_report.py rebuilds
the table and fragment; it also assembles a full revised manuscript when
the original source is present at its authoring-workspace path.

run_chain.py searches for a chain and produces positive witnesses. It was
executed successfully to generate this proof. To start a fresh search,
move CERTIFICATE.json and the step*.npz files elsewhere first. Floating
searches can propose different endpoints on different runs; the frozen
witnesses and replay define the delivered numerical certificate. The
search considers conjugation orbits and selected nonsymmetric deletions,
then accepts only verified inequalities.

This computation was executed in Python, not MATLAB/INTLAB.

## Mathematical construction

Define Q(m+ni)=(2m+1)^2+4n^2 and order by increasing Q, resolving ties
lexicographically in (m,n). Every prefix ends at a complete shell:

    A=E minus D, F={Q<=q} minus D, k0=#{Q<=q}-#D,

where D lies entirely inside {Q<=q}. Therefore F is the first k0 surviving
digits of A. The same full-lattice suffix tail applies after this prefix.
For every link a<b, except for the initial ambient-bound link, the proof
checks P_F(a)<0, h(A)>b, and the norm-tail condition with factor 4^(2b)
at EVERY subsequent index. The first link uses the geometric bound h(E)<=2;
its nonempty interval is [a,h(E)], not [a,2]. The next lower certificate
establishes h(E)>a. The later links share exact decimal endpoints and
reach 1.232.

All pressure comparisons use the FULL square H=[0,1]x[-1/2,1/2], N=64,
h=1/N. The holomorphic image has coordinates

    ((x+m)/den, -(y+n)/den), den=(x+m)^2+(y+n)^2.

The imaginary minus sign is essential and is tested independently. No
reflection folding is used, including for the single nonreal deletion.

The interpolation constant is

    A_t=2*t*(2*t+1), B_t=max(2*t,t*(2*t+1)/2),
    C_h=(A_t+B_t)*h^2*exp(sqrt(10)*t*h)/8.

Both branches of B_t are needed: the chain includes t<3/2. The upper
finite-prefix matrix is M_F/(1-C_h). The cofinite lower matrix retains
|e|<32 and is M_(A,R)/(1+C_h)+C_(R,l)*1*b0^T. The lower tail coefficient
is the cube-integral half-lattice bound with boundary-line subtraction,
shifted radial weights, and the full eigenfunction variation factor.
All deletions are strictly inside |e|<32. The rank-one correction is added
after interpolation division.

## Arithmetic certification

* Exact int64 rational geometry locates every branch image in its
  bilinear cell. Every numerator and denominator is range checked.
* Arb at 128-bit precision bounds all distinct scalar weights, constants
  and noninteger powers. Exponents are exact rationals tUnits/10^6.
  Every conversion to a binary64 bound is checked again with Arb.
* The positive matrix-vector sum uses at most 20 nonnegative floating
  operations per branch. With m=64*#branches+1024, u=2^-53 and
  gamma=m*u/(1-m*u), its exact value lies between fl(S)/(1+gamma) and
  fl(S)/(1-gamma). Arb guards prove that no nonzero intermediate
  underflows and no intermediate overflows. Numba fastmath is disabled.
* Remaining divisions, tail additions, ratios and residuals are enclosed
  with nextafter after each operation. Upper certification requires a
  ratio upper bound below 1 and a residual upper bound below 0. Lower
  certification requires a ratio lower bound above 1 and residual lower
  bound above 0, at every node.

The platform assumption is IEEE-754 round-to-nearest for basic binary64
operations. The program selects and checks that rounding mode. No NumPy
transcendental function or SciPy eigenvalue is trusted as a proof bound.
The independent tests compare 72 sampled full actions against a separate
exact-Fraction/Arb implementation and check 300 exact image geometries.
These regression tests supplement the full production replay.

## Infinite norm-tail completion and terminal interval

Integer shell counts cover all Q<=4*128^2. Each last shell member is checked
with Arb, including a rigorous lower bound for the omitted remainder.
For every larger shell, with p=2b and r=sqrt(Q)/2, the suffix is bounded
below by a_L*r^(2-p), where

    a_L=1/2*[2*pi/(p-2)*(1+sqrt(2)/L)^(-p)
             -2/((p-1)*L)*(1-1/L)^(-p)].

The sufficient inequality a_L*L^2*(1-1/(2L))^p/4^(2b)>1 is verified for
every exponent. This proves all later norm-tail inequalities, rather
than stopping at a finite list of digits.

For the terminal interval delete {Q<=41}, exactly ten digits. The
one-map initial subsystem has P(0)=0. A finite 127-map subsystem
{41<Q<=400} has sum of infimum-derivative weights at t=1.232 strictly
greater than 1.12476766. Its dimension exceeds 1.232, and the all-index
tail certificate completes the spectrum-lemma proof of [0,1.232].

The source code and witnesses are provided for independent review. The
analytic spectrum lemma and derivative/lattice estimates are assumptions
from the manuscript; this archive certifies their numerical hypotheses.
