# SOFA 25.12.00 performance measurements

## Version 0.4.0

Each comparison below uses the same scene and assembly settings on
both sides. Only reorderBand changes. The half-bandwidth limit is 128.
The original ordering exceeds that limit, so its solve uses Eigen LDLT.
The reordered solve uses band Cholesky. All configurations include
checked assembly and the tetrahedral cases use four-thread FastFEM.
Times are mean milliseconds per step.

| Scene | Width before | Width after | Off | On | Gain |
|---|---:|---:|---:|---:|---:|
| Shuffled hexa | 1562 | 104 | 21.838 | 5.560 | 3.93× |
| Shuffled tetra | 788 | 53 | 5.750 | 3.508 | 1.64× |
| Shuffled triangle | 1574 | 35 | 5.429 | 3.220 | 1.69× |
| Finger volume | 965 | 119 | 7.709 | 5.306 | 1.45× |

The three included fixtures use deliberately shuffled vertex IDs
(seed 42). Four runs each measured 100 steps after eight warmup steps,
excluding the initial search. Reproduce with the README --shuffle command.
The independent finger mesh retained its original numbering. Its six
runs per configuration include the search in 100 steps. With the
usual SparseLDLSolver it took 7.172 ms/step, giving 1.35× against
that baseline. Each series alternated execution order. The finger
mesh and test adapter are excluded from this source distribution.

Separate 100-step audits found one ordering search, 100 reordered
factorizations and no fallback per scene. All maximum relative residuals
were below 1e-10. These are short, no-contact examples. Host load
can change between series. Compare within each table.

## Version 0.3.0

Each value below is mean animation time per step in milliseconds.
Each configuration ran four times in fresh processes, with eight warmup
steps and 100 timed steps. The test reversed execution order each round.
All plugin columns include checked assembly. Stable and Band differ
only in the numeric backend. Best adds four-thread FastFEM for tetrahedra.
The previous settings used Stable for hexahedra, FastFEM for tetrahedra
and checked assembly alone for triangles. All settings were retimed.

| Scene | Width | Native | Checked | Stable | Band | Best | vs previous | vs native |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| hexa | 95 | 27.405 | 19.892 | 13.940 | 4.134 | 4.134 | 3.37× | 6.63× |
| tetra | 65 | 10.555 | 6.103 | 5.914 | 4.282 | 2.538 | 1.77× | 4.16× |
| triangle | 38 | 5.266 | 3.090 | 4.071 | 2.473 | 2.473 | 1.25× | 2.13× |

The band trials used maxHalfBandwidth=128. Separate audits checked the
matrix structure and every step against native SOFA. All 100 steps per
beam used fresh band factors. Matrix values after step one and states
differed slightly. The hexahedral maximum relative residual was 8.70e-14.
The largest position and velocity differences there were below 3.5e-16
and 3.9e-14. The regular beam ordering is favorable. These figures do
not predict gains on arbitrary meshes or contact solves. Reproduce with
the --band command in the README on the same host as the earlier runs.

## Version 0.2.0

Each row compares native SOFA, checked assembly alone, and checked assembly
with the indicated extra component. Four alternating runs of 100 animation
steps per configuration on the same host as the preview. The cantilevers
exclude eight warmup steps. The finger includes initial fill. No profiling,
state reads or residual checks in the timing loop. FastFEM requested four threads.

| Scene | Added component | Native ms | Checked ms | Combined ms | vs native | vs checked |
|---|---|---:|---:|---:|---:|---:|
| hexa | StablePatternSolver | 27.484 | 19.775 | 13.793 | 1.99× | 1.43× |
| tetra | FastFEM | 10.969 | 6.074 | 4.461 | 2.46× | 1.36× |
| Finger volume | FastFEM | 12.617 | 7.548 | 5.065 | 2.49× | 1.49× |

Times are per step. Separate 100-step audits found bitwise identical
matrices, positions and velocities for both FastFEM examples. The hexahedral
beam retained its stored structure and matched the initial matrix. Its
solver performed one symbolic analysis and 100 numeric factorizations.
Rounding differences propagated to later states and matrix values.
Maximum absolute coordinate and velocity differences were 2.22e-16
and 4.2e-14. Maximum relative residual was 9.3e-14.
These are short tests without contact. Repeat on the intended scene.
Use tests/accelerators.py for the cantilevers. The finger mesh is private.

## Earlier assembly preview

These are the original checked-assembly preview measurements. The toolkit
retains the same writer and component name. Re-run the comparison on your
target system to measure the current build.

Linux x86-64, Intel Core i7-4770, GCC 13 Release, Python 3.12.3.
All times below cover animation, excluding process startup, scene
initialization and file output. The comparison is against the native
scalar CRS system. Each row pools four separate pairs in alternating
execution order. The range shows individual reductions in elapsed time.
These are small, single-host examples.

| Example | Nodes | Native ms/step | Checked ms/step | Speedup | Pair savings |
|---|---:|---:|---:|---:|---:|
| tetra | 272 | 10.564 | 6.065 | 1.74× | 40.4–44.2% |
| hexa | 525 | 27.308 | 19.786 | 1.38× | 26.5–28.9% |
| triangle | 539 | 5.336 | 3.065 | 1.74× | 41.3–45.4% |
| Finger volume probe | 332 | 12.698 | 7.231 | 1.76× | 41.1–44.9% |

The three included cantilevers use EulerImplicitSolver and EigenSimplicialLDLT.
The tested grids contain 864 tetrahedra, 320 hexahedra or 960 triangles.
Each timing run discards eight warmup steps and measures 100 steps.
Separate 40-step checks matched the native matrix and state at every step.
The fixed-pattern SOFA alternative achieved 1.72×, 1.39×, 1.72×
respectively in its own comparisons with the same native configuration.
The small differences between the accelerated methods do not establish
a winner on stable meshes. The distinction is the validation of destinations.

The independent finger volume probe used SparseLDLSolver, 981 tetrahedra,
28 clamped nodes and gravity. Its 100 timed steps include initial fill.
A separate audit agreed on all 100 matrices, positions and velocities.
This application-specific mesh and probe are excluded from the package.

For a repeatable comparison on your system, run tests/compare.py as
described in the README. Check that the component sees 3×3 writes,
compare individual pairs and verify the assembled system before relying
on a timing change. No full-application speedup is implied.
