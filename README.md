# Executed verification of the full 4D continued-fraction dimension

Full-system certificate gives

    3.180 < dim_H J_E < 3.250.

Both use exactly the paper's grid side h=1/28 and radial cutoff R=16.
The result invokes the analytic interpolation/eigenfunction/lattice bounds
in Section 7 of the manuscript. Python calculations and a fresh replay
were executed using Arb and controlled binary64 rounding. INTLAB was NOT
executed in the authoring environment.

## Main evidence

* The finite subsystem F={e in N x Z^3: |e|<16} has 153,313 maps.
* At t=3.142, its matrix M/(1+C_h), with ZERO tail correction, has a
  verified positive-vector ratio lower bound greater than 1.08669785.
  Thus h(F)>3.142 and h(E)>3.142. This contradiction is independent of
  all infinite-tail estimates.
* At t=3.180 the full-system lower comparison has a verified ratio lower
  bound greater than 1.01664631.
* At t=3.250 the full-system upper comparison has a verified ratio upper
  bound less than 0.98404494.

The exact binary64 bounds and positive residual margins are recorded in
REPLAY_CERTIFICATE.json. The rounded table constants and their derived
pressure bounds are in TABLE_ROW_CERTIFICATE.json.

## Reproduce

Install the pinned requirements, then run:

    python test_arithmetic.py
    python replay.py
    python row_bounds.py

The replay reconstructs the alphabet, grid, scalar powers and constants,
and recomputes every matrix-vector comparison. It does not trust stored
booleans, residuals, matrix entries or eigenvalues. Each of the three
full checks can take substantial time.

To regenerate the replacement floating witnesses before verification:

    python verify_dimension.py lower
    python verify_dimension.py upper

The default exact decimal endpoints are 3.180000 and 3.250000. Coarse
candidate eigenvectors are interpolated to the target grid with cubic
interpolation. Neither the interpolation nor the candidate eigenvalues
are trusted; only the subsequent full action check supplies a certificate.
The supplied finite counterexample is a frozen positive witness, with
its finite-alphabet flag and exponent independently checked by replay.py.

## Exact grid and symmetry

The quarter-box grid is [0,1] x [0,1/2]^3, with side 1/28 in every
coordinate: 29*15^3=97,875 nodes. The full lattice is invariant under
individual transverse reflections and permutations of those three
coordinates. Its exact positive eigenfunction has these symmetries.

Witnesses are stored at all 19,720 transverse-permutation representatives
(iy<=iz<=iw). They expand to the full quarter-grid through an exact integer
mapping. The mapping is explicitly checked for invariance under the
transpositions generating the permutation group. Therefore the nodal
inequalities at representatives imply the inequalities at ALL 97,875
quarter-grid nodes. This uses exact operator symmetry, not the assumption
that floating sums at permuted nodes are bitwise identical.

The retained alphabet is NOT reduced: all 153,313 signed lattice digits
with |e|<16 are summed explicitly. Every reflected branch keeps its own
weight. Column and row order in the expanded grid is y fastest, then x,z,w,
matching the previously supplied MATLAB routine.

## Arithmetic and formulas

All branch denominators and image-cell decisions use exact int64 rational
geometry. Arb at 128-bit precision bounds each distinct power, pi, square
root, exponential and tail constant. Exact endpoint exponents are supplied
as rational integers divided by 10^6. Each binary64 bound conversion is
checked again with Arb.

Tensor interpolation is evaluated by nested nonnegative weighted sums.
There are at most 55 nonnegative floating operations per retained branch.
For m=128*#branches+1024 and u=2^-53, the standard bound

    gamma=m*u/(1-m*u)
    fl(S)/(1+gamma) <= S <= fl(S)/(1-gamma)

is used. Arb guards prove absence of overflow and of nonzero underflow.
Numba fastmath is disabled. Basic arithmetic assumes IEEE-754 rounding to
nearest, which the script selects and checks. Remaining operations are
bounded outwards with nextafter. No NumPy transcendental evaluation or
SciPy eigenvalue is accepted as a proof bound.

For t>2:

    C_h=7*t*(2*t+1)/16*h^2*exp(sqrt(28)*t*h),
    rho=sqrt(7)/2,
    S_l=max(0,(L4-U3)/2),  S_u=(U4-L3)/2,
    C_R_l=exp(-sqrt(7)*t/(R-rho))*(1+rho/R)^(-2*t)*S_l,
    C_R_u=exp(+sqrt(7)*t/(R-rho))*(1-rho/R)^(-2*t)*S_u.

The lower matrix is M/(1+C_h)+C_R_l*1*b0', and the upper matrix is
M/(1-C_h)+C_R_u*1*b0'. Tail terms are added AFTER interpolation division.
The finite counterexample instead sets the tail coefficient exactly to zero.

At the original midpoint t=3.121, the corrected formulas give

    C_h   = 0.0227492486894...
    C_R_l = 0.00171843413227...
    C_R_u = 0.0465599132456...

so the original constant columns also cannot be reused.

## Replacement table row

replacement_row.tex gives a conservative outward-rounded row and explains
which endpoints its tail coefficients refer to. A common interpolation
bound C_h=0.02513894 is used with C_R_l=0.00113352 at t=3.18 and
C_R_u=0.02212552 at t=3.25. row_bounds.py proves the corresponding pressure
inequalities from the already verified full-action bounds; it does not
replace verification by rounding alone.

## Optional independent MATLAB/INTLAB replay

Initialize INTLAB and run replay_intlab.m. The expanded full positive
vectors are supplied in CF4D_corrected_witnesses.mat. The standalone
certify_cf4d_tensor_intlab.m helper is included. This checker verifies all
97,875 quarter-grid nodes explicitly and may be much slower than the
Python symmetry-reduced replay.

CF4D_countercheck_witnesses.mat instead checks the full-system enclosure
3.142 < dimension < 3.250; load that file to confirm the contradiction
in INTLAB. That optional replay adds the valid full-system lower tail,
whereas the Python finite-subsystem contradiction uses no tail at all.
Exporting these MAT files did NOT execute INTLAB or certify a MATLAB run.
