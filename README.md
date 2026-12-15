# SofaSpeedupTools

SofaSpeedupTools is a toolkit of opt-in performance components for SOFA
25.12.00. Loading the plugin leaves scene defaults unchanged.

| Where the scene spends time | Component to try |
|---|---|
| Writing double 3×3 stiffness blocks to scalar compressed row sparse (CRS) storage | `CheckedMatrixLinearSystem` |
| Repeating symbolic analysis in EigenSimplicialLDLT on a stable stored pattern | `StablePatternSolver` |
| Numerical factorization of a narrow symmetric positive definite system | `StablePatternSolver` with `maxHalfBandwidth` |
| Widely numbered vertices on a locally connected mesh | Add `reorderBand=True` to the band trial |
| Computing local stiffness matrices in TetrahedronFEMForceField | `FastFEM` |

Use the optional Python profiler below to choose a trial. The three
C++ components work independently and can be combined.

### Migrating from the assembly preview

Replace `libSofaCheckedAssembly.so` with `libSofaSpeedupTools.so` in the
plugin loader. The example uses `SOFA_SPEEDUP_TOOLS_PLUGIN` for the
absolute library path. Keep the existing component name, data settings
and solver links. Load only one of the two libraries in a process because
both register the same component.

## Build and run

Tested with the Linux x86-64 double-precision SOFA 25.12.00 binary SDK,
CMake 3.31 and GCC 13. Use a matching SDK with LinearSystem,
LinearSolver.Direct and SolidMechanics.FEM.Elastic, a C++20 toolchain,
OpenMP, Eigen and Boost headers. Point `SOFA_ROOT` at the SDK prefix containing `lib/cmake`.
The build checks the SDK version because it depends on concrete CRS layout.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$SOFA_ROOT" -DBUILD_TESTING=ON
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
cmake --install build --prefix "$PWD/stage"
export LD_LIBRARY_PATH="$SOFA_ROOT/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export SOFA_SPEEDUP_TOOLS_PLUGIN="$PWD/stage/lib/libSofaSpeedupTools.so"
"$SOFA_ROOT/bin/runSofa" -g batch -n 100 -l "$SOFA_SPEEDUP_TOOLS_PLUGIN" examples/beam.scn
```

With nonstandard header locations pass `-DEIGEN3_INCLUDE_DIR=/path/to/eigen3`
and `-DBoost_INCLUDE_DIR=/path/to/include` at configuration. Make sure your
compiler can also find the Boost headers. The library may install under
`lib64` on some systems. The XML example runs without SofaPython3.
Set the library path before preloading the plugin. Check the log for
loading or scene errors even when the batch runner exits successfully.

## Use in a scene

### Find the expensive phase

Add the source or installed `tools` directory to the Python path. On a
disposable initialized scene, run the following with SofaPython3 and SciPy.
The call **advances the scene by 40 steps** and leaves its components in place.

```python
from Sofa import SofaLinearSystem
from PerformanceProfiler import PerformanceProfiler

report = PerformanceProfiler().measure(root, steps=32, warmup=8, system=root.system)
print(report["inclusive_ms"], report["trials"], report["cautions"])
```

Pass the actual assembled system in place of `root.system`. Omit `system`
for timers alone. The helper checks CSR copies outside the animation timer.
It suggests assembly or tetrahedron trials when stiffness consumes at least
20% of animation time. A solver trial requires at least two symbolic analyses
using at least 5% of time, changing zero-filtered patterns and a stable
stored layout. For an existing StablePatternSolver, the profiler also
screens for a stable graph and factorization taking at least 30% of animation
time. It suggests direct band storage at widths up to 128 and a reordering
trial on wider graphs. These are screening thresholds. The measurements cover
the whole graph and include nested scopes, so avoid adding their percentages.
With several systems, isolate the relevant solve before drawing conclusions.
Use separate uninstrumented runs to establish actual speedup.

### StablePatternSolver

For a symmetric positive definite system already using EigenSimplicialLDLT
with double scalar CRS, replace the solver and keep its existing system link.

```xml
<StablePatternSolver name="solver" linearSystem="@system" checkResidual="true"/>
```

By default, every inversion compares the complete row offsets and column indices and
performs a fresh numerical factorization. The solver retains explicit zeros
and reanalyzes on structural changes. It requires sorted, fully represented,
nonempty rows. `symbolicAnalyses` and `factorizations` are cumulative counts.
During validation, enable `checkResidual` to read `lastResidual` after a solve
as ‖Ax − b‖₂ / ‖b‖₂ (absolute for zero RHS). Disable it for timing.
Retaining zeros can change the ordering, rounding and fill. Verify trajectories
and physical observables on each model, especially with contact. Extra fill
can slow down scenes whose filtered pattern already remains fixed.

#### Optional band Cholesky

When coordinates are ordered along a beam or strip, coupled degrees of
freedom may all lie close together. The **half-bandwidth** is the largest
stored distance `abs(row - column)`, including explicit zeros. Read
`report["half_bandwidth"]` with the assembled system supplied. For example,
the included hexahedral beam has a half-bandwidth of 95.

```xml
<StablePatternSolver name="solver" linearSystem="@system"
    maxHalfBandwidth="128" checkResidual="true"/>
```

Set `maxHalfBandwidth` to a positive limit to try a direct Cholesky
factorization in the current degree-of-freedom order. The default is zero
and keeps the Eigen path. Use this only for symmetric positive definite
matrices. The implementation uses the lower triangle and does not check
symmetry. The scene's Eigen ordering applies to the fallback only.

- Each inversion measures the current width and repacks the full lower band
  from the current values. Factor storage requires `8 * rows * (width + 4)`
  bytes. Work grows roughly with the square of the width, so sparse graphs
  with distant couplings may fare better with Eigen.
- Width above the configured limit, factor storage over 64 MiB or a
  nonpositive or nonfinite Cholesky pivot sends the current matrix through
  structural Eigen LDLT. A failed trial never supplies a partial solution.
  Eigen may itself fail on an invalid system.
- Read `halfBandwidth`, `bandFactorizations` and `bandFallbacks` during
  validation. Successful band inversions count toward `factorizations`
  and require no Eigen symbolic analysis. Check residuals and compare
  trajectories with native SOFA. Differences from floating-point ordering
  can matter in long simulations or at contact transitions.

#### Solver-side mesh reordering

When vertex IDs are far apart despite short geometric edges, try the same
band limit with `reorderBand` enabled. Keep the scene's vertex numbering,
topology, mappings, constraints and system links unchanged.

```python
solver = node.addObject("StablePatternSolver", name="solver",
                        linearSystem="@system", maxHalfBandwidth=128,
                        reorderBand=True, checkResidual=True)
```

The default is off. A positive band limit is required. The search uses the
stored coupling graph, including explicit zeros. It groups consecutive triples
when the matrix dimension is divisible by three, which favors Vec3d meshes.
For other dimensions it orders scalar degrees of freedom. Mixed layouts
may benefit less. Degree-ordered breadth-first traversals from both ends
of each component produce candidate orders. Small components also get
neighbor smoothing and local swaps to shorten long edges.

The solver compares the **actual scalar bandwidth** against the original
order. It keeps the original on ties or regressions. Only a strictly narrower
permutation is used, subject to the same width, storage and pivot checks.
The solver packs the permuted lower triangle and right-hand side, then
returns the solution in the scene's original order. SOFA's assembled matrix
stays in place. The numeric factor is rebuilt each inversion. A change to
row offsets or column IDs triggers a fresh search, even at constant entry count.

| Data field | What to check |
|---|---|
| `halfBandwidth` | Width before reordering |
| `selectedHalfBandwidth` | Width chosen for the trial, including trials that fall back |
| `orderingBuilds` | One search on a fixed graph |
| `reorderedFactorizations` | Count of successful band factorizations using a permutation |
| `bandFallbacks` | How often Eigen LDLT was needed |

These widths refer to the most recent enabled band trial. The 64 MiB limit
applies to the factor array. Additional graph storage scales with the
number of rows and stored entries. Include ordering time when comparing
short runs or frequently changing graphs. A narrow order may still be
slower than the sparse solver. Confirm accuracy with `checkResidual` and
turn it off for timing.

### FastFEM

Replace `TetrahedronFEMForceField` for Vec3d with `FastFEM` and preserve
its parameters and links. For example, with the plugin loaded,

```python
node.addObject("FastFEM", template="Vec3d", method="large", threads=4,
               youngModulus=2e5, poissonRatio=0.3)
```

Only the assembled stiffness path changes. SOFA's element kernel runs in
OpenMP batches of up to 1024 tetrahedra, using up to 1.125 MiB of matrix
scratch per field. Serial writes preserve the original accumulation order.
The default thread limit is four. Zero or one, fewer than 64 elements, or an
active outer OpenMP region use native assembly. Budget threads across other
SOFA workers. Matrix-free scenes and other force field types do not benefit.

### CheckedMatrixLinearSystem

Keep the existing ODE and linear solver. For a solver that accepts
`CompressedRowSparseMatrixd`, replace its ordinary `MatrixLinearSystem`
with this component, preserving its name and links. If the solver previously
created an implicit system, add the component before it and set its
`linearSystem` link explicitly. Preload the plugin with `runSofa -l` or
import its absolute path through SofaRuntime.

```xml
<CheckedMatrixLinearSystem name="system"/>
<EigenSimplicialLDLT template="CompressedRowSparseMatrixd" linearSystem="@system"/>
```

```python
import os
import SofaRuntime

if not SofaRuntime.importPlugin(os.environ["SOFA_SPEEDUP_TOOLS_PLUGIN"]):
    raise RuntimeError("Cannot load SofaSpeedupTools")
node.addObject("CheckedMatrixLinearSystem", name="system")
node.addObject("SparseLDLSolver", template="CompressedRowSparseMatrixd",
               linearSystem="@system")
```

Use one system and one solver in the relevant mechanical node. Keep the
required modules for the rest of the scene. See [the beam](examples/beam.scn)
and [the Python example](examples/cantilever.py). To revert, restore
`MatrixLinearSystem` with `template="CompressedRowSparseMatrixd"` and the
same name, or restore the original implicit system.

### Check that it helps

Inspect these SOFA Data fields after animating a few steps. Counts cover
only eligible local stiffness writers and refer to the **last assembly**,
which may be one of several in a time step.

| Field | Meaning |
|---|---|
| `reusedBlocks` | All nine current destinations matched the saved hint |
| `learnedBlocks` | At least one offset was resolved again before a successful direct write |
| `fallbackBlocks` | Whole blocks passed to the native writer |
| `maxCachedBlocks` | Maximum hints used per local writer, default 1,048,576. Set to 0 for native writes |

Zero counts can mean the force field uses scalar writes, the matrix is
mapped, or `checkIndices` is enabled. The first fill typically takes the
native path. Stable order typically produces high reuse after two assemblies.
Each hint stores three offsets (24 bytes on the tested host). Memory grows
with the number of eligible calls, up to the configured count plus vector
allocation overhead. Lowering the limit does not reclaim allocated capacity.

## How it works and where it applies

Each independent local stiffness accumulator resets its cursor on assembly.
For each block, it checks current global offsets, explicit row IDs, row
bounds and all nine column IDs. A miss triggers a lookup without insertion.
If any position is unavailable the native writer receives the **whole**
block before any direct update. Otherwise the writer multiplies by the
system's current cached factor and adds in the original call order. No
values, pointers to entries, tangents or factorizations are reused across
assemblies. The build disables floating-point contraction in this code.

- SOFA's `ConstantSparsityPatternSystem` is an important baseline when
  structure and insertion order are guaranteed fixed. It performed similarly
  on the fixed meshes here. The checked path validates destinations even when
  the sequence changes. It does not repair missing topology notifications or
  guarantee a force field supports remeshing.
- Mapped writers, explicit index checking, other block types, mass, damping
  and projection follow SOFA's native paths. The implementation assumes
  serialized writes within a given accumulator. Matrix-free solvers,
  block-valued storage, rigid-only systems and GPU paths are outside scope.
- The plugin preserves stock matrix weighting behavior. In the tested SDK
  the local factor is set at accumulator creation. Qualify changes of time
  step or Rayleigh weights separately. Do not replace a specialized matrix
  system that updates weights or provides other model-specific behavior.
- Collision overlap is an independent SOFA animation-loop option. External
  geometry checks and custom contact algorithms are outside this plugin.

## Validation

The C++ test compares against SOFA before and after compression over
144 rounds plus a partially present block. Cases change the matrix size,
column pattern, offsets, factors, call order and cache limit.

With matching SofaPython3, NumPy and SciPy available, run the integration
suite from the source directory. Use a fresh output directory for each run.

```bash
python3 tests/compare.py "$SOFA_SPEEDUP_TOOLS_PLUGIN" results \
  --constant --audit-steps 40 --steps 100 --pairs 4
python3 tests/compare.py "$SOFA_SPEEDUP_TOOLS_PLUGIN" mapped-results \
  --scenes tetra --mapped --pairs 0
python3 tests/variants.py "$SOFA_SPEEDUP_TOOLS_PLUGIN"
python3 tests/accelerators.py "$SOFA_SPEEDUP_TOOLS_PLUGIN" accelerator-results
python3 tests/accelerators.py "$SOFA_SPEEDUP_TOOLS_PLUGIN" band-results \
  --band --scenes hexa tetra triangle
python3 tests/accelerators.py "$SOFA_SPEEDUP_TOOLS_PLUGIN" reorder-results \
  --shuffle 42 --scenes hexa tetra triangle
```

The audit compares hashes of CSR structure and values, positions and
velocities after each step in separate processes. It exercises disabled,
one-hint and index-checked configurations. The mapped case adds a spring
through a subset mapping. Timings use separate runs without matrix reads,
exclude eight warmup steps, alternate execution order and compare final
state hashes. Results and individual logs are in the selected directory.
The second C++ test changes the column graph while keeping row offsets
identical, crosses zero, resizes the matrix and switches between backends.
The third verifies band solves on generated positive definite matrices
and rejects a singular pivot. The fourth checks disconnected graphs,
permutations, lower-only input and explicit zeros. The `--shuffle` test
changes the vertex IDs consistently for all configurations and checks
one cached search against the native trajectory. The variants test covers
serial fallbacks and a second tile. The accelerator suite records profiler
recommendations and validates each accelerator against native SOFA.
See [benchmark results and limitations](BENCHMARKS.md).

## Distribution status

Version 0.4.0 is an evaluation build. Confirm authorship, attribution
and licensing before redistribution. Adaptations of SOFA code are
identified in the relevant source headers.
SOFA is a separate dependency. Its SDK, binaries and example meshes are
not included in this source bundle.
