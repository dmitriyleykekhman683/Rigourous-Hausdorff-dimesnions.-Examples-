# Hausdorff dimension computations: numerical examples

MATLAB routines accompanying the paper on rigorous Hausdorff dimension estimates for conformal fractals. The examples cover two- and three-dimensional continued fractions, a quadratic `abc` system, two- and three-dimensional Schottky systems, and Apollonian gasket systems.

All source files are kept in this single folder. Keep the helper functions and drivers together when downloading the repository.

## Floating-point estimates and rigorous certification

The routines first approximate positive transfer operators using continuous piecewise linear (P1) functions on triangular or tetrahedral meshes. They search for dimension endpoints and positive test vectors. Infinite alphabets are truncated, with an analytical upper-tail correction.

- **Without INTLAB:** the reported intervals are floating-point bracket candidates. Passing ordinary numerical checks does not certify an enclosure.
- **With INTLAB:** an independent interval checker verifies mesh admissibility, the required analytical bounds, and strict endpoint inequalities. A dimension enclosure is certified only when `cert.certified` is `true` (or `out.certified` in the 3D continued-fraction interface).

The interval checkers recompute the required bounds from the mathematical formulas and frozen input data; they do not treat the output of `eigs`, `fzero`, or the mesh generator as a proof. The implication from the verified inequalities to Hausdorff dimension uses the analysis in the accompanying paper.

The suffix `_no_intlab` identifies the uncertified drivers. The exception is `run_abc_dimension.m`, which is also an uncertified driver; its separate certification script is `certify_abc.m`.

## Requirements and setup

- MATLAB with support for local functions in scripts (introduced in R2016b), and versions compatible with the installed toolboxes and INTLAB.
- **PDE Toolbox** for generating the meshes in the `abc`, 2D Schottky, Apollonian, and 2D continued-fraction drivers.
- **INTLAB** for certified computations. Install and configure INTLAB separately using its installation instructions.
- **Parallel Computing Toolbox** for parallel workers in the Apollonian and continued-fraction candidate calculations. The continued-fraction drivers provide `UseParallel`/`useParallel` controls. To run an Apollonian driver serially, its branch-assembly `parfor` loop can be replaced by `for`.

The supplied 3D mesh construction requires no PDE Toolbox, Gmsh, or DistMesh. The 3D Schottky certified driver contains a legacy, unused PDE meshing helper; its active mesh construction uses `make_P1_mesh_ball.m`.

Set MATLAB's Current Folder to this repository folder. Alternatively, add the folder to the MATLAB path and choose a working directory for generated data. For certified runs, initialize INTLAB first:

```matlab
% If needed, add your own INTLAB installation directory to the path.
% addpath('/absolute/path/to/INTLAB')
startintlab
setround(0)
```

The INTLAB drivers expect round-to-nearest mode when generating floating-point candidates. Run one example at a time; several drivers are scripts that use variables in the current workspace. Output files are written to the current working directory and may be overwritten by another run of the same mode.

## Entry points

| Example | Without INTLAB | With INTLAB, after initialization |
| --- | --- | --- |
| Quadratic `abc` system | `run_abc_dimension` | `run_abc_dimension`, then `certify_abc` |
| 2D Schottky | `run_2D_Schotsky_modified_no_intlab` | `run_2D_Schotsky_modified` |
| 3D Schottky | `run_3D_Schotsky_whole_no_intlab` | `run_3D_Schotsky_whole` |
| Apollonian systems | `run_Hausdorff_2D_Apollonian_P1_triangle_upper_lower_no_intlab` | `run_Hausdorff_2D_Apollonian_P1_triangle_upper_lower` |
| 2D continued fractions | `run_Hausdorff_2D_triangle_no_intlab` | `run_Hausdorff_2D_triangle_blen_intlab` |
| 3D continued fractions | `run_3D_continued_fractions_no_intlab` | `run_3D_continued_fractions_intlab` |

Edit the parameters near the top of the relevant driver before running it. The example settings are editable configurations, not a complete specification of every table row in the paper. To reproduce a particular row, use its system, mesh resolution, alphabet cutoff, and tail strategy, or recheck the saved inputs from that computation.

## Quadratic abc example

```matlab
run_abc_dimension
```

This constructs a triangular mesh, assembles sparse comparison matrices, and computes candidate endpoints `sl`, `su` and positive nodal vectors `l_vec`, `u_vec`. The principal mesh setting is `h`; `endpointPadding` shifts the approximate roots outward before the endpoint tests.

For certification, continue in the **same MATLAB session**, retaining those variables:

```matlab
certify_abc
assert(cert.certified)
infsup(cert.dimension)
```

`certify_abc.m` initializes INTLAB and calls `certify_abc_intlab.m`. INTLAB must already be discoverable on the MATLAB path. On success, the script saves `abc_certificate.mat` with the certificate, mesh, endpoints, and vectors.

The mesh generator and operator assembly functions are local functions inside `run_abc_dimension.m`; no separate mesh helper is needed for this driver.

## Two-dimensional Schottky example

```matlab
% Floating-point candidates:
run_2D_Schotsky_modified_no_intlab

% Alternatively, after initializing INTLAB:
% run_2D_Schotsky_modified
```

The drivers use three disks and all six admissible branches between distinct components. They include local disk-meshing, branch-geometry, and sparse-assembly functions. The main settings are `h` and `endpointPadding`.

The certified driver calls `certify_schottky_intlab.m` and saves `schottky_certificate.mat`. There is no alphabet-truncation tail in this finite system.

## Three-dimensional Schottky example

```matlab
% Floating-point candidates:
run_3D_Schotsky_whole_no_intlab

% Alternatively, after initializing INTLAB:
% run_3D_Schotsky_whole
```

These drivers use four balls and all twelve admissible branches. They construct a tetrahedral template with `make_P1_mesh_ball.m` and translate it to each component. The certified driver additionally calls `certify_schottky3d_intlab.m` and saves `schottky3d_certificate.mat`.

The principal settings are:

- `h`: the requested cap on the actual tetrahedron diameter;
- `meshPadding`: geometric enlargement, independent of `h`;
- `endpointPadding`: outward shift of the candidate dimension endpoints;
- `meshOpts`: mesh quality, refinement, and allocation limits.

Both the uncertified and certified workflows require the separate `make_P1_mesh_ball.m` file. There is no alphabet-truncation tail.

## Apollonian gasket systems

```matlab
% Floating-point candidates:
run_Hausdorff_2D_Apollonian_P1_triangle_upper_lower_no_intlab

% Alternatively, after initializing INTLAB:
% run_Hausdorff_2D_Apollonian_P1_triangle_upper_lower
```

Choose exactly one `systemMode` assignment in the driver:

| Mode | System |
| --- | --- |
| `'full'` | All six infinite branch families, retaining indices `1:Ncut` |
| `'odd'` | The three families with indices `1,3,5`, retaining `1:Ncut` |
| `'finite12'` | The twelve branches from six families and indices `1:2`; no tail |

In `'finite12'` mode the code sets `Ncut = 2`, overriding its initial value. For infinite modes, `Ncut` controls alphabet truncation, while `M` controls the initial mesh request. `meshDelta` controls the geometric extension. The mesh is refined until the implemented size and containment checks pass, so different initial values of `M` can lead to the same accepted mesh.

`tailStrategy = 'cusps'` uses localized cusp reference nodes. The alternative `'global'` uses a global reference comparison and can be substantially more conservative. Both are checked independently in the INTLAB workflow.

Both drivers require the separate `make_P1_mesh_disk_pdetool.m`. The certified driver also requires `certify_apollonian_intlab.m`. Candidate branch assembly is parallelized; INTLAB certification runs serially on the client.

## Two-dimensional continued fractions

```matlab
% Floating-point candidates:
run_Hausdorff_2D_triangle_no_intlab

% Alternatively, after initializing INTLAB:
% run_Hausdorff_2D_triangle_blen_intlab
```

Choose one `systemMode`:

| Mode | Alphabet |
| --- | --- |
| `'four'` | The four digits `(1,0)`, `(1,1)`, `(1,-1)`, `(2,0)`; no tail |
| `'lattice'` | Positive first coordinate and arbitrary integer second coordinate |
| `'gaussian_primes'` | Gaussian-prime digits in the same half-lattice |

For infinite modes the retained digits satisfy `norm(e) < R+2`; the omitted branches are bounded by a tail estimate. Gaussian primes are generated internally, and their omitted contribution is bounded using the lattice majorant. No external prime-generation routine is needed.

The mesh and alphabet functions are local to the drivers. The certified driver calls `certify_cf2d_intlab.m`.

Important settings are `N`, `hcap`, `R`, `tailStrategy`, `useParallel`, `maxWorkers`, `geometryCacheMB`, and `branchBatchSize`. `N` sets the initial PDE mesh request; `hcap` limits the measured diameter. With `hcap = 1/N`, the mesher may refine the initial request to meet that actual cap.

`tailStrategy = 'cutoff'` uses a sharper omitted-branch denominator bound; `'paper'` uses the more conservative displayed tail estimate. Record which strategy was used when reporting results.

The uncertified driver uses elementwise interpolation errors. The certified driver uses one global maximum error in both comparison matrices to match its independent checker. Consequently, identical mesh and cutoff settings need not produce identical candidate brackets between these drivers.

Candidate assembly supports batched sparse construction, a partial triangle-ID cache, and reuse of fixed worker data. The cache budget is per copy and is not a cap on total MATLAB or worker memory. INTLAB certification is serial.

## Three-dimensional continued fractions

```matlab
% Floating-point candidates:
run_3D_continued_fractions_no_intlab

% Alternatively, after initializing INTLAB:
% run_3D_continued_fractions_intlab
```

The two entry scripts configure the shared function `cf3d_dimension.m`. They set `options.Certify` to `false` or `true`, respectively. If calling `cf3d_dimension` directly, explicitly set this option; its default is `true`.

| `options.SystemMode` | Alphabet |
| --- | --- |
| `'five'` | `(1,0,0)`, `(1,1,0)`, `(1,-1,0)`, `(1,0,1)`, `(1,0,-1)`; no tail |
| `'lattice'` | Positive first coordinate and arbitrary integer second and third coordinates; retains `norm(e) < R+2` |
| `'box'` | Finite rectangular alphabet `1:R` by `-R:R` by `-R:R`; no tail |

The wrapper scripts illustrate `'five'` and `'lattice'`; the shared function also accepts `'box'`.

Both workflows require:

1. `cf3d_dimension.m` — alphabet, sparse operator assembly, root searches, and optional certification;
2. `make_P1_mesh_cf3d.m` — construction of the continued-fraction mesh;
3. `make_P1_mesh_ball.m` — shared tetrahedral ball generator;
4. `clip_tetra_mesh_x1.m` — conforming clipping to the half-space `x1 >= 0`.

Certification additionally requires `certify_cf3d_intlab.m`. The mesh wrapper uses the ball generator and then clips the result; the measured quality of the clipped tetrahedra is reported separately.

Main options are `SystemMode`, `Hcap`, `R`, `TailStrategy`, `UseParallel`, `MaxWorkers`, `GeometryCacheMB`, `BranchBatchSize`, `EndpointPadding`, and `MeshOptions`. The wrappers set only a subset; other defaults are defined in `cf3d_dimension.m`.

**Current checker restriction:** `certify_cf3d_intlab.m` explicitly requires the verified maximum tetrahedron diameter to be at most `0.01`, in addition to an interpolation error below one and verified geometry. Larger meshes accepted by the uncertified workflow may therefore be rejected by the current checker.

The 3D lattice tail requires `t > 3/2`; the 2D infinite continued-fraction tails require `t > 1`. The supplied root searches enforce their supported parameter ranges. Both continued-fraction implementations use the one-step dimension criterion directly; no dimension-halving step is needed.

## Shared mesh helpers

| File | Used by |
| --- | --- |
| `make_P1_mesh_disk_pdetool.m` | Apollonian drivers; PDE Toolbox disk mesh |
| `make_P1_mesh_ball.m` | Both 3D Schottky drivers and the 3D continued-fraction mesh wrapper |
| `make_P1_mesh_cf3d.m` | 3D continued fractions |
| `clip_tetra_mesh_x1.m` | 3D continued-fraction mesh clipping and the 3D continued-fraction checker's self-test |

The `abc` and 2D Schottky drivers contain their own local disk mesh helpers. Both 2D continued-fraction drivers contain their clipped-disk mesh implementation.

## Interpreting mesh sizes, errors, and tails

- `N`, `M`, PDE `Hmax`, and a requested cap are input controls. Use the reported **actual maximum triangle/tetrahedron diameter**, or the checker's verified `hUpper`, when recording `h_max`.
- Geometric padding (`meshDelta`, `meshEpsilon`, or `meshPadding`) controls domain inclusion. It is distinct from mesh diameter. Follow the size restrictions actually enforced by each example.
- The interpolation error is a dimensionless relative comparison bound. It must be below one, together with the required geometry and strict endpoint tests. An error below one alone is not a dimension certificate.
- Increasing mesh resolution reduces spatial interpolation error; increasing `R` or `Ncut` controls alphabet truncation. These are separate sources of uncertainty.
- In the continued-fraction outputs, `upperTail.weightBound` is the omitted-weight bound before the eigenfunction comparison, while `upperTail.coefficient` is the coefficient added to the upper comparison matrix's reference column. They are different quantities. Apollonian outputs can use several reference columns, with their coefficients stored separately.
- A diagnostic tail value printed at `t=2` or `t=3` is a test at that exponent, not necessarily the tail value at the final upper endpoint. The saved final `upperTail` contains the endpoint data.

Use the notation and precise definitions in the paper when reporting these quantities. For certified tables, take data from the successful interval certificate and round displayed dimension endpoints outward. INTLAB's `infsup(cert.dimension)` provides interval-aware display.

## Generated data and independent rechecking

| Workflow | Output files |
| --- | --- |
| `abc`, after certification | `abc_certificate.mat` |
| 2D Schottky, certified | `schottky_certificate.mat` |
| 3D Schottky, certified | `schottky3d_certificate.mat` |
| Apollonian | `Apollonian_data_<mode>.mat`; certified runs additionally save `Apollonian_certificate_<mode>.mat` |
| 2D continued fractions, uncertified | `CF2D_data_<mode>.mat` |
| 2D continued fractions, certified | `CF2D_certification_data_<mode>.mat` and `CF2D_certificate_<mode>.mat` |
| 3D continued fractions, uncertified | `CF3D_data_<mode>.mat` |
| 3D continued fractions, certified | `CF3D_certification_data_<mode>.mat` and `CF3D_certificate_<mode>.mat` |

The uncertified `abc` and Schottky scripts leave their inputs and results in the workspace rather than automatically saving a data file.

Keep the exact saved mesh coordinates/connectivity, endpoint values, positive test vectors, and system settings to reproduce a particular certificate. A saved Boolean certification flag alone does not repeat the verification: rerun the independent checker on those inputs.

For 3D continued fractions, `certify_cf3d_saved.m` provides a rechecking entry point, for example:

```matlab
startintlab
cert = certify_cf3d_saved('CF3D_certification_data_lattice.mat');
assert(cert.certified)
infsup(cert.dimension)
```

This helper updates the saved verification results. Keep the **large data file as well as the smaller certificate file**: `CF3D_certificate_<mode>.mat` refers to its input data file and does not embed the full mesh and vectors. Rechecking saved data does not require regenerating the mesh or repeating the root search.

The other independent checkers can likewise be called directly with their documented inputs. Consult their function headers for argument names and configuration structures. Checker self-tests exercise the installation and checking logic; passing a self-test does not certify a production dimension interval.

## Troubleshooting and computational cost

- **INTLAB initialization error:** configure its MATLAB path, run `startintlab`, and use `setround(0)` before generating candidates.
- **Missing function:** keep all repository `.m` files together or add this folder to the MATLAB path.
- **Interpolation error or geometry check fails:** refine the mesh and inspect the reported actual diameters and containment diagnostics.
- **No pressure sign change:** for infinite systems, increase `R` or `Ncut` if the tail is too large; refine the mesh if interpolation dominates. These changes address different errors.
- **Strict endpoint test is inconclusive:** inspect the certificate diagnostics. Wider endpoints (`endpointPadding`) or improved positive vectors may help. A failed check is not a certified enclosure.
- **Mesh allocation limit:** a small 3D diameter cap can require many tetrahedra. Consider a coarser admissible mesh before increasing `MaxTetrahedra`; raising an allocation limit does not reduce memory requirements.
- **Large parallel memory use:** reduce the worker count or cache budget, or disable parallel candidate calculations. Worker copies, mesh storage, sparse matrices, and temporary arrays contribute to peak memory.

Three-dimensional full-volume meshes can grow approximately like the inverse cube of the target spacing, with constants determined by geometry, quality requirements, and the meshing construction. Infinite 3D alphabets also grow rapidly with the cutoff. Start with a modest candidate run and inspect memory use before refining. Small input parameters and passing preliminary diagnostics do not guarantee a successful final certification.

For reproducibility, record the repository revision, MATLAB/INTLAB and toolbox versions, selected mode and parameters, actual mesh sizes, interpolation/tail bounds, strict residual diagnostics, and the saved inputs used for each reported result.
