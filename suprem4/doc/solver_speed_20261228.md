# SUPREM-IV speed, 2026-12-28 (branch release/v0.49)

The question was whether SUPREM-IV can run 10 times as fast. **It now runs 2 to 3 times as fast on one core, on the
same meshes. It is not 10 times.** What more would take is at the end.

## Time

CPU time, old = v0.48 (253b2d1), one core, i5-1135G7. "Same mesh" means both versions made the same time steps on the
same meshes, so the ratio is a pure speed.

| Run | old | new | ratio |
|---|---|---|---|
| UCB CMOS161 1D PMOS source/drain, full flow, same mesh | 52 s | 18 s | 3.0 |
| UCB CMOS161 NMOS (L = 0.4 um), first 6 min of the LOCOS, nearly the same mesh | 29 s | 11 s | 2.6 |
| the same, source/drain RTA, same mesh | 106 s | 42 s | 2.5 |
| the same, well steps with their oxidations, same mesh | 129 s | 54 s | 2.4 |
| Sub-CMOS NMOS (L = 2 um), source/drain anneal, 23 000 points, same start mesh, time in the steps | 557 s | 290 s | 1.9 |
| UCB CMOS161 NMOS, full flow, new run with a larger mesh | 839 s | 430 s | 2.0 |
| Sub-CMOS NMOS, full flow, new run with a larger mesh | 1721 s | 923 s | 1.9 |

The two full 2D flows gain less, because their new runs happened to get a larger mesh after the spacer etch (17 285
points in place of 10 846, and 23 000 in place of 16 000); see "The spacer etch" below. That is chance, not a property
of the new version.

## What was slow, and what was done

A profile of the old version (own sampler; `perf` is blocked here): the linear solver of the diffusion about half, the
geometry core up to 30 % during oxidations, the flow equations of the oxide about 10 %, then the matrix assembly.

| Change | File | Effect |
|---|---|---|
| Block LU for the diffusion equations: dense blocks per node in place of UMFPACK's scalar matrix; the factor of the previous Newton iteration is used again while it converges quickly | `math/block_lu.c`, `math/solblk.c` | solver 3 to 4 times as fast |
| Each edge flux of a dopant is computed once, for the dopant's and the defect's equation | `diffuse/block_set.c` | assembly 1.3 times |
| The same block LU for the oxide flow | `finel/FEsolve.c` | flow 1.4 to 2 times |
| Point search, node index and edge flips of the core without maps and repeated searches | `core/src/locate.cpp`, `mesh.cpp`, `remesh.cpp` | core 1.2 to 2 times |
| Orientation test: the exact arithmetic only where double precision cannot decide | `geom/misc.c`, `suprem_check.cpp` | 33 to 5.5 ns per test |
| The mesh goes to the core and back as binary numbers in place of text | `mesh/ig2_meshio.c`, `core/src/str_file.cpp` | 14 % of a flow to about 1 % |
| Overlap test of the mesh splits its boxes in place of sorting them | `include/mesh_embedding.h` | test 1.4 times |

Threads were not used. The Wafer Fab runs wafers side by side with one core each, so only the speed of one core counts.

Switches for comparison: `SUPREM4_DIFF_SOLVER=umfpack`, `SUPREM4_FE_SOLVER=umfpack`, `SUPREM4_CORE_TEXT=1`.

## Checks

| Check | Result |
|---|---|
| Geometry core: 14 recorded sequences through the old and the new core | every written mesh is byte-identical |
| Mesh hand-over, binary against text, 80 time steps with etch, deposit, oxidation, implant | byte-identical |
| Overlap test on 228 meshes, 182 of them damaged | same verdict, same triangle |
| Orientation test, 40 million triples, 11 million of them collinear | no different sign |
| UCB CMOS161 NMOS up to the field implant (168 time steps) | dose 2.5e-11, same points |
| UCB CMOS161 1D PMOS source/drain, full flow | dose 8e-12, same points |
| Sub-CMOS source/drain anneal from the same mesh, both ways | profiles 0.0021 decades, junctions 0 A |
| Kernels for processors without AVX2 | same accuracy (2e-13), faster than UMFPACK there |
| `tests/run_all.sh`, parts `suprem`, `mesh` and `fab`; `run_hollauer_models.py` | pass |
| the 40 unit scripts `tests/run_*.sh` | 37 pass; `run_assembly_boundary`, `run_be_mass_term` and `run_interface_measure` do not link, in v0.48 neither |
| Address and undefined-behaviour sanitizers: LOCOS start, full 1D flow | nothing found |

## Where results change

**1. An oxide without any contact to the gas (closed nitride mask).** Its oxidant can only stay as it is, and the matrix
is singular. The old solver returned a change of -6.6e19 cm-3 for a concentration of 1.5e19, so the step was rejected
and the oxidation went on with tiny time steps. The new solver finds the change zero. The time steps differ from
there on. The old step size there depends on rounding: in the LOCOS of UCB CMOS161 NMOS, at 191 s, the old version
chooses 59.5 s with the BLAS kernel the launchers fix and 112.5 s with another one; the new version 112.5 s. In the 1D NMOS source/drain flow of UCB CMOS161 the end result moves by up to 0.24 decades and 64 A. The old
version moves as much for a first time step of 0.11 s in place of 0.1 s (0.25 decades, 36 A) or 0.2 s (0.45 decades,
52 A): this flow is that sensitive.

**2. Rounding differences become different meshes after an oxidation**, as they always did (the reason why the launchers
fix the BLAS kernel). UCB CMOS161 NMOS, full flow, largest differences: old version with another BLAS kernel 0.39 decades
and 104 A; new version 0.57 decades and 164 A. The new one is larger because of the next point.

**3. The spacer etch.** When the etched mesh has two triangles that touch at the boundary, the core makes the whole mesh
again, with many more points. Both new full flows met this, the old ones did not. The unmodified old version does the
same from the same mesh (17 285 and 24 098 points), and the new version makes the old mesh from the old starting point.
Sub-CMOS then differs by 1.14 decades at one place, the phosphorus tail at 1e15 cm-3 and 650 nm depth, and by 0.01 to
0.04 decades in the median. From the same mesh the difference is 0.0012 to 0.0021
decades and no junction moves (tested both ways: new version from the old mesh, old version from the new mesh). **This fallback is worth a repair of
its own: it changes results and costs time in either version.**

## Tried and not kept

- A looser convergence test (only the fields that still move count). It saved Newton iterations in the LOCOS, but the
  well steps changed at step 114, before any other difference. Removed.
- Starting values for the second stage extrapolated from the first: 3 % fewer solves. Removed.
- A factor in single precision: 18 % less in 2D, more in 1D.
- Kernels with four numbers per vector without AVX2: 7 times slower than with two, slower than UMFPACK.

A crash of a Sub-CMOS run (segmentation fault) was the profiler's own: the kernel log has the address inside
`libgcc_s`, the stack unwinder the profiler calls. The same run without the profiler passed that step.

## What 10 times would take

The profile is flat now: no routine has more than 12 %. More speed needs a different method, not better code:

- **Error estimate without its own solve.** Every time step solves a third nonlinear system only to choose the next step
  size, a third of all solves. The usual estimate for this scheme (TR-BDF2) needs one substitution. Expected: diffusion
  up to 1.4 times as fast. All time steps change, so all calibrated flows need a new check.
- **Several cores for one wafer.** Useful for a single run, not for a split lot, which already uses all cores.
- **Fewer points**, for example in the poly doping anneal of Sub-CMOS (20 000 to 28 000 points).

Also found: `tools/build_native64.py --legacy` does not link since v0.48 (`oxide/eta_ox.c` calls UMFPACK without a guard).
