# Mesoscopic Tensorial Simulation (MTS)

## About The Project

This project presents a novel simulation using the Mesoscopic Tensorial Model (MTM) to study dislocation nucleation in defect-free crystals. This simulation aims to explore the formation and behaviour of dislocation nucleation patterns.

## Getting Started

### Prerequisites

Required:
- Git
- CMake (>= 3.23 for bundled CHOLMOD)
- A C++17 compiler (Clang or GCC)
- Make or Ninja
- OpenMP support (on macOS you may need `libomp`)
- Zlib development package
- OpenSSL development package
- BLAS and LAPACK development libraries (for example OpenBLAS on Linux, or
  the system Accelerate framework on macOS)
- LLVM/LLDB debugger support

Notes:
- ALGLIB, Eigen, Cereal, and CDT are included in `libs/` and built by CMake.
- CHOLMOD and its SuiteSparse ordering dependencies are included in `libs/suitesparse`.
  BLAS/LAPACK are discovered on the build machine and are not downloaded.
- Delaunay reconnection uses bundled CDT with robust predicates. No CGAL setup is needed.
- On macOS, `workingZProfile.txt` provides a minimal Homebrew setup and selects Apple Clang through `CC` and `CXX`. CMake configures OpenMP using Homebrew `libomp`; global compiler/linker flags and a system-directory `PATH` override are unnecessary. This example is not a complete replacement for your personal `~/.zprofile`.

### Installation

1. **Clone the repository**

   ```sh
   git clone https://github.com/EliasL/MTS2D.git
   cd MTS2D
   ```

### Build

Release builds live in `build/release`; optional Debug builds and scientific
tests live in `build/debug`. The default presets enable CHOLMOD and require
CMake 3.23 or newer.

In the complete MTS workspace, open the parent MTS folder in VS Code. Select
`MTS2D/CMakeLists.txt` and the `release` preset. Use **Build managed simulator**
from **Terminal → Run Build Task** to build the Release executable and record
its identity for managed simulations. From the parent MTS folder, the same
operation is `bash setup.sh --local-sim`, or use the GUI Setup page to rebuild.
Personal VS Code settings are ignored by Git.

For a standalone simulator build, run from this folder:

```sh
cmake --preset release
cmake --build --preset release
```

This standalone build does not create the manager's build manifest. To prepare
it for managed runs, use the managed build task above.

To build and run scientific tests:

```sh
cmake --preset debug
cmake --build --preset debug
./build/debug/test_MTS2D
```

Eigen-only builds support CMake 3.14 or newer. Configure explicitly with
`cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release -DMTS_ENABLE_CHOLMOD=OFF -DMTS_TANGENT_BACKEND=EIGEN`,
then `cmake --build build/release --target MTS2D --parallel 2`.

### Run

Basic usage:
```sh
./build/release/MTS2D -c path/to/config.conf -o path/to/output
```

Resume from a dump:
```sh
./build/release/MTS2D -d path/to/dump.xml.gz -o path/to/output
```

Common flags:
- `-c` config file
- `-d` dump file (resume)
- `-o` output path
- `-r` force re-run even if output folder looks complete
- `--makeDumpAt <load>` write a debug dump near the given load

### Tips

LBFGS and CG use Sylvain's sparse tangent-stiffness preconditioning by default.
It changes the coordinates seen by the optimizer; physical energy, forces, and
the `epsR` force tolerance keep their usual meaning. FIRE does not use it.

For comparisons, change just this config entry:

```ini
preconditioner=none
```

Use `preconditioner=exactTangent` to enable it explicitly, or omit the entry.
Use `preconditioner=diagonal` for ALGLIB's native diagonal preconditioning. It
assembles only the tangent diagonal and keeps physical coordinates, without a
sparse matrix or Cholesky factorization. Very small or negative diagonal entries
are floored at `1e-8` times the larger of one and the largest absolute diagonal
entry, since ALGLIB requires positive values.

The sparse mode clamps negative eigenvalues of each element's
deformation-gradient tangent before assembly. It starts with a diagonal shift
of `1e-6` times the mean assembled diagonal, with a positive floor and bounded
shift retries. For periodic meshes without contact, the shift regularizes
rigid translations. Other meshes retain translation pins where needed.

Both modes use the same pre-solve rebuild policy. By default, the preconditioner is reused
until nodal displacement since its construction
reaches `preconditionerDisplacementThreshold=0.05`. Set
`preconditionerUpdate=every` to rebuild before each minimization, or `frozen` to
reuse it until the mesh connectivity or free-node layout changes. It is always
held fixed during each optimizer call. If the initial exact-tangent factorization
fails after diagonal shifts, the solve uses ordinary minimization.

In exact-tangent L-BFGS with `adaptive` or `every`, an optimizer stall above
`epsR` can trigger up to three rebuilds from the returned physical iterate.
The iteration limit applies across all attempts. The `preconditioner` record in
`termination.json` reports cumulative exact-tangent L-BFGS solves, stall restarts,
solves recovered by a restart, and solves ending above the force tolerance.

### Tangent factorization backends

CHOLMOD supernodal Cholesky is the default; Eigen's SimplicialLLT remains available.
Choose the default at configuration time with `-DMTS_TANGENT_BACKEND=CHOLMOD` or
`-DMTS_TANGENT_BACKEND=EIGEN`, then rebuild. The simulator prints the selected
backend in its settings. Set `tangentBackend = cholmod` or
`tangentBackend = eigen` in a simulation configuration to select a backend
explicitly. New simulations use the build default when this setting is omitted.
Checkpoints store the selected backend; legacy checkpoints without this field
use Eigen. On restart, a configuration without `tangentBackend` preserves the
checkpoint selection. An explicit setting overrides it. Selecting CHOLMOD in an
Eigen-only executable raises an error.

`-DMTS_ENABLE_CHOLMOD=OFF -DMTS_TANGENT_BACKEND=EIGEN`
omits SuiteSparse and the BLAS/LAPACK dependency entirely.

Both backends use the same assembled tangent, translation handling, diagonal-shift
sequence and optimizer. Symbolic analysis is reused while the sparsity pattern
is unchanged.
Different fill-reducing permutations produce different transformed coordinates;
compare physical solutions, forces and energies rather than transformed vectors.

To build the optional timing benchmark:

```sh
cmake --preset release -DMTS_BUILD_TANGENT_BENCHMARK=ON
cmake --build build/release --target benchmark_tangent --parallel 2
./build/release/benchmark_tangent 100 3
```

The arguments are the square mesh size, number of repeats, and optional
assembly mode (`projected` by default, or `raw`). The CSV reports median times
for assembly, symbolic analysis, numerical factorization, numerical refactorization,
and pairs of triangular solves. It compares Eigen and two CHOLMOD ordering
policies on the same matrix and checks their physical solutions and residuals.
Control BLAS threads
through the chosen provider (for example `OPENBLAS_NUM_THREADS=1` for OpenBLAS or
`VECLIB_MAXIMUM_THREADS=1` for Accelerate), particularly when running several
simulations concurrently. CMake's `BLA_VENDOR` option can select a BLAS provider.

When debugging a problem that happens late in a simulation, pass
`--makeDumpAt <load>` on the command line with a load value just before the issue.
The simulation can then be resumed with `-d` to restart closer to the problem.

Set `vtuFilesPerUnitLoad` to control the regular mesh snapshot rate. The default
is 30 files per unit load. Snapshots are written at accepted loading steps.
Initial and final states and detected events can add snapshots. An energy event
is saved when the total energy falls by more than `energyDropThreshold` from the
initial guess within a load step. The default threshold is 0.01.

### Example Config

Minimal LBFGS example:
```ini
name=smallSimulation
rows=10
cols=10
boundary=periodic
reconnectionMethod=none
loading=relaxation
deformation=simpleShear
nrThreads=1
seed=0
QDSD=0.0
initialGuessNoise=0.05
meshDiagonal=major
energyFunction=contiSquare
bulkModulus=4.0

startLoad=0.15
loadIncrement=1e-5
totalLoad=0.001

minimizer=LBFGS
epsR=1e-5

LBFGSNrCorrections=10
LBFGSScale=1.0
LBFGSEpsg=1e-8
LBFGSEpsf=0
LBFGSEpsx=0
LBFGSMaxIterations=0

logDuringMinimization=false
fullMinimizationLogging=false
writeDumps=false
vtuFilesPerUnitLoad=30
plasticityEventThreshold=0.01
energyDropThreshold=0.01
showProgress=1
```

### Designing a protocol

A protocol is the whole recipe in the config. One runner combines the choices
below; there is no separate `protocol=standard` selector.

Set `energyFunction=triangularCubic` to use a cubic isochoric energy on the
staggered triangular reference mesh. The polynomial is evaluated on the
determinant-one Lagrange-reduced metric. The volumetric energy uses the same
bulk term as the Conti potentials. Set its coefficient with `bulkModulus`
or override it with `conti_kappa`.

Set `energyFunction=conti2Phase` to use the experimental Conti potential with
β = 8/3. The square initial sample and the area-preserving triangular variant
have the same stress-free energy density. Interpret the elastoplastic
decomposition and exported deformation history `T` with caution.

```ini
loading=relaxation
deformation=simpleShear
boundary=periodic
reconnectionMethod=edgeFlip
minimum_transport_distance=true

# One direction; no switching or repetition needed.
directions=horizontal
startLoad=0
loadIncrement=0.001
totalLoad=1
```

- `loading=relaxation` relaxes the mesh after each step.
  `loading=reversibility` relaxes forward, reverses the exact step to check
  reversibility, then continues from the saved forward state.
  `loading=noRelaxation` applies the deformation and reconnection without
  minimization or noise. For simple shear it requires
  `affineInitialGuess=true`, the default.
- `deformation=simpleShear` applies shear. `deformation=compression` and
  `deformation=tension` apply affine axial stretches of `1 - load` and
  `1 + load`, respectively, with transverse stretch 1. Use one unsigned
  direction, a positive load increment and periodic or fixed boundaries.
  Compression requires the final engineering strain to be less than 1.
  `deformation=directDisplacement`
  translates selected fixed nodes by the same displacement, while free nodes
  are left for relaxation. Its load amounts are distances; shear load amounts
  are strains.
- `boundary=periodic` uses a periodic cell with all nodes free.
  `boundary=fixed`, the default, fixes the outer border.
  `boundary=anchored` fixes a row and column of an open mesh. By default these are the first row and column. `boundary=periodicAnchored`
  applies those same constraints to a periodic cell.
- `directions=horizontal` shears in x with a gradient in y; `vertical` shears
  in y with a gradient in x. A minus sign reverses an individual direction,
  for example `horizontal,-vertical`. A negative `loadIncrement` reverses
  every direction in the sequence.
- `reconnectionMethod=none`, `edgeFlip`, or `delaunay` chooses reconnection.
  Delaunay uses a periodic halo for complete periodic meshes. Constrained
  Delaunay flips interior diagonals on open or cut meshes while preserving
  boundary edges and holes. Both methods retain the existing mesh vertices.
- `minimum_transport_distance=true` chooses minimum flip-distance inheritance;
  `false` chooses maximum. This affects donor inheritance during edge flips.

For a direction sequence, set `segmentLoad` to the amount of loading per
segment. For example, these settings alternate horizontal and vertical shear
in segments of 0.2 until the `totalLoad` budget is used:

```ini
directions=horizontal,vertical
segmentLoad=0.2
repeat=true
```

With `repeat=false` (the default), the last direction uses the remaining budget.
For a single direction, omit `segmentLoad`: its default of zero means no
switching. Steps are shortened to reach segment boundaries and use the exact
remaining budget. `directions=horizontal,-horizontal` with `repeat=true` gives cyclic
shear.

`totalLoad` is the cumulative loading **after initialization**, regardless of
sign or direction. Its default is 1. `startLoad` initializes the deformation
at a position along the loading path without consuming this budget. For
example, `startLoad=0.15` and `totalLoad=0.85` finish at shear 1 for positive
horizontal simple shear. Both values are nonnegative; zero `totalLoad` records
only the initialized state. There is no `maxLoad` setting.

The saved `load` is the path coordinate, starting at `startLoad`. The CSV also
records `accumulated_load = load - startLoad`, starting at zero. A restart
continues counting toward the original total budget. The direction sequence
is anchored at path coordinate zero, so a nonzero `startLoad` can initialize
partway through a segment or cycle.

The initial state is relaxed with seeded `initialGuessNoise` unless loading
is `noRelaxation`. For simple shear, `mesh.currentDeformation` records the
imposed affine deformation; a local direct displacement cannot be described
by one global matrix.

### Sequential slip

Sequential slip drives selected regions of two constrained edges in an open
sample. Use `deformation=sequentialSlip` with `boundary=anchored`.

```ini
loading=relaxation
deformation=sequentialSlip
boundary=anchored
directions=1.5,2.5,2.5
segmentLoad=1
repeat=false
startLoad=0
totalLoad=3
loadIncrement=0.001
reconnectionMethod=edgeFlip
```

System 1 drives in x from the first column. System 2 drives in y from the first
row. Negative signs select the opposite edge and reverse the displacement.
Each system uses a single sign throughout the sequence. The part of each edge
away from the other constrained edge moves, leaving the shared corner stationary.

The optional decimal fraction locates the split from the first row or column.
The zero-based split index is the fraction multiplied by the edge's node count
and rounded down. For example, `1.1,2.1` splits at row 10 and column 10 on a
100 × 100 mesh. Entries without a decimal use 0.5. The split must lie inside
the edge.

Each entry imposes one unit of displacement. Set `totalLoad` to the number
of entries and use a positive `loadIncrement`. For a prescribed displacement
at the midpoint with independent scheduling, use `deformation=directDisplacement`.
It drives the upper or right half of the constrained nodes and accepts
`anchored`, `fixed`, or `periodicAnchored` boundaries.

Boundary constraints, reference geometry, and driven node groups are restored
from the saved state. The new dump schema requires `totalLoad`, the saved
groups, and each element's accumulated plastic history; dumps from before this change are not supported.

Optional settings replace the remaining specialized loops:

| Setting | Default | Purpose |
| --- | --- | --- |
| `stepNoise` | `0` | Add noise before each relaxation, independently of initial noise. |
| `reversibilityTolerance` | `0.0001` | Displacement tolerance for the reversibility check. |
| `checkpointInterval` | `0` | Save a checkpoint before every Nth load step; zero disables it. Two files alternate. |
| `stopOnEnergyDrop` | `false` | Save an `energyDrop` dump and stop when average energy falls by more than `energyDropThreshold` between steps. |

An energy decrease during deliberate unloading can also trigger the stop.
Checkpoints can be enabled independently to keep states before the decrease.

The former simple-shear, fixed-boundary, noisy, cyclic, and energy-drop
experiments now use this shared runner. All experiment entries containing
`Test` have been removed. General parameters `GP1`, `GP2`, and `GP3` and old
config selector keys (`experiment`, `scenario`, `protocol`, and `usingPBC`)
are no longer accepted. Missing settings use the same defaults as
`Config::setDefaultValues()`; unknown keys cause an error.

The implementation is in [`src/Simulation/protocols.cpp`](src/Simulation/protocols.cpp).
Its opening comment gives pseudocode and explains where new deformation
patterns, loading behaviors, and boundaries belong. The numerical solvers and
reconnection methods remain in `Simulation` and `Mesh`.

### Deformation fields

Each element stores its accumulated plastic deformation directly as `T_p`.
The current element's elastic and plastic factors remain `F_E` and `F_P`:

```text
F = F_E F_P
T = F_E T_p
```

Between reconnections, a change of plastic well updates the stored history as
`T_p_new = F_P_new * inverse(F_P_old) * T_p_old`. An edge flip copies the donor's
`T_p` to its inheriting element (Rule I in the thesis); the new geometry supplies
`F_E`. Setting a new reference configuration resets the history.

VTU exports use `T_p11`, `T_p12`, `T_p21`, `T_p22` for accumulated plastic
deformation and `T11`, `T12`, `T21`, `T22` for history-corrected total deformation.
Matrix-history JSON and reports use these same meanings. No separate `H` matrix
is stored or exported, and old report-field aliases have been removed.

Dumps store complete state and require the current field names. Old reference
position names, plastic-counter aliases, and missing-field fallbacks have been
removed. Text configuration files still use `Config::setDefaultValues()` for
omitted options; removing old dump support does not change those defaults.

Non-improving reconnection candidates are a normal stopping condition. They
are restored without writing VTU files during ordinary runs. When
`logDuringMinimization=true`, the rejected candidate is retained as a
`rejectedReconnect` VTU pair for diagnosis. The regular CSV records
`nr_reconnect_cycles`, `reconnect_stop_reason`, and
`rejected_reconnect_energy_delta` without requiring VTU logging.

### Managed configurations and analysis

In the complete MTS workspace, use [MTSManager](https://github.com/EliasL/MTSManager)
to generate native configurations with `mts config`, prepare run folders and
submit campaigns. Use [MTSPlot](https://github.com/EliasL/MTSPlot) for response
curves, timing comparisons and mesh movies.

### Prepared run folders

A prepared folder contains `config.conf`, whose `name` matches the folder name.
Run `MTS2D /absolute/path/to/run --resume` to start or continue it. The simulator
locks the folder, selects the ordinary checkpoint with the greatest saved step,
and recovers CSV output. A prepared folder without scientific output starts from
its initial state. Existing progress without a valid checkpoint raises an error.
Completed load and sampling runs exit successfully. Explicit `-c`, `-d` and `-o`
arguments remain available for replay. Configuration files are preserved.

### Initial meshes

Use `MTS2D -c config.conf --preview-mesh preview.vtu` to export the undeformed
lattice, nodal constraints and nominal loading motion without starting a run.
For a custom initial mesh, place `initialMesh.vtu` beside `config.conf` and set
`initialMeshSha256` to the lowercase SHA-256 checksum of the file. Use a
single-piece ASCII VTU containing planar triangles on the configured lattice.
Each triangle must lie in one lattice tile. Periodic seam points use the
unwrapped lattice coordinates.

New triangular meshes stagger alternate rows by half the node spacing and
use equilateral triangles. With periodic boundaries, an odd row count adds
a half-spacing horizontal translation between vertically adjacent images.
Use an even row count for a rectangular periodic cell.
