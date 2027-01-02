# Genius speed, 2026-12-30 (branch genius-speed, from release/v0.5)

The question was whether Genius can run 10 times as fast. **It now runs 5 to 6 times as fast on a full 2D transfer
sweep, with the same currents. It is not 10 times.** Devices that use other models gain less, 1.5 to 4.6 times on short
sweeps. What more would take is at the end.

## Time

Wall time. "Old" is release/v0.5 (e510de9), built in the same way on the same computer. Full sweep: RIT Sub-CMOS NMOS,
L = 2 um, 75 000 unknowns, IALM mobility, van Dort, drain and gate sweeps; nothing else running.

| Full sweep | old | new | ratio |
|---|---|---|---|
| 1 processor | 570.8 s | 92.7 s | 6.2 |
| 4 processors | 190.5 s | 37.5 s | 5.1 |

| Part of the full sweep, 1 processor | old | new |
|---|---|---|
| Residuals | 175.0 s (523) | 32.7 s (669) |
| Jacobians | 284.6 s (425) | 12.1 s (171 built) |
| Factorization (MUMPS) | 71.7 s (425) | 27.0 s (171) |
| Substitution | 7.8 s | 10.3 s |
| Everything else | 31.8 s | 10.6 s |

Short sweeps, 1 processor, several runs side by side, so these ratios are less exact:

| Device | old | new | ratio |
|---|---|---|---|
| UCB CMOS161 PMOS | 49.4 s | 10.6 s | 4.6 |
| RIT metal-gate PMOS | 95.0 s | 22.5 s | 4.2 |
| UCB CMOS180 PMOS | 28.8 s | 7.0 s | 4.1 |
| RIT Sub-CMOS NMOS (run alone) | 78.4 s | 19.4 s | 4.0 |
| SiOG TFT with interface traps | 76.7 s | 26.3 s | 2.9 |
| 100 nm NMOS, **Lombardi mobility** | 24.7 s | 12.4 s | 2.0 |
| Power transistor, breakdown with **impact ionization** | 28.5 s | 18.8 s | 1.5 |

The van Dort search (once per SOLVE) and the import of the mesh did not change, so a short run gains less.

## What was slow, and what was done

81 % of the time was the assembly of the drift-diffusion equations, 14 % the factorization. No single function stood out:
the same numbers were computed again for every element, edge and node, on every pass.

| Change | File |
|---|---|
| Geometry, element flags and matrix positions are kept in tables, built once per SOLVE; entries go straight into the matrix | `ddm1_semiconductor_fast.cc` |
| The mobility is split into a part per node, a part per edge and a short rest; IALM needed 12 evaluations with several `pow` calls per triangle | `PMI.h` (`NodeStatic`, `NodePart`, `EdgePart`), `Si_mob_IALM.cc` |
| Outside the channel, the triangles at an edge have the same mobility: assembled once per edge | `ddm1_semiconductor_fast.cc` |
| Derivatives by hand in place of automatic differentiation | the same |
| Recombination and band gap narrowing: constants per node | `PMI.h` (`GetNodeConstants`), `Si_band_default.cc`, `PolySi_band.cc` |
| A Jacobian and its factors serve further iterations while each step reduces the residual 10 times or more. Every bias point starts with a new one; off for curve tracing and pseudo time steps | `ddm_solver.cc` (`keep_jacobian`) |
| The mobility at the nodes, which only the output uses, is computed when a file is written, not after every bias point | `mob_semiconductor.cc`, `simulation_system.cc` |

The old assembly is still there. In v0.5 and v0.6.0 it is used for impact ionization, tunneling and `Mob.Force=EJ` or `EQF`; later
versions have these in the tables too (`genius_fast_leakage_20261231.md`).
Models without a node part (all but IALM) use the tables, but call the mobility for every edge. `DDML1MIX` and `DDML1MIXA`
share the table assembly and deferred node mobility (Jacobian reuse is `DDML1`-only); `DDML2`, `EBML3`, `QDDM`, and the
other mixed-mode solvers are as before.

- `GENIUS_ASSEMBLY=legacy`: the old assembly and a new Jacobian in every iteration.
- `GENIUS_ASSEMBLY=check`: builds each Jacobian and residual both ways and prints the largest difference.

## Are the results the same?

- **Both assemblies at the same state**, six devices: a Jacobian row differs by at most 4e-11 of its terms, a residual by
  at most 9e-16.
- **Currents of the full sweep**, 458 values above 1e-11 A: within 1.1e-5, on one and on four processors.
- **Currents of the seven other devices** above 1e-11 A: within 5e-7.
- Below 1e-11 A the difference is at most about 2e-15 A, the rounding of a converged solution. Relative to a current of
  1e-13 A that is up to 1.5 %.
- **Exported fields** after a sweep (CMOS161 PMOS): potential and carriers equal in single precision, mobility within
  4e-6, hole current density within 6e-7 of its maximum (725 A/cm2). The electron current density, 4e-8 A/cm2 at most in
  this device, is rounding noise in both versions and differs. The field at one node of 17 626 differs. The old program gives either of the two values there itself, by chance (170 or 58 V/cm, in
  two of four runs each).
- One and four processors differ by 2.8e-3 in one small current of the old program. The new one has the same difference.
- Tests: the five earlier Genius regressions and `test_1d_devices.py` pass. New: `test_genius_assembly.py`, 13 s.

**Kink.** Where the field runs exactly along an edge, its transverse part is zero to rounding and has no derivative. Both
assemblies then return an arbitrary one, and `check` reports it (7e-4 of a row, in 2 of 64 Jacobians of one test case).
The solution does not depend on it.

## Tried and not used

- **Other sparse solvers.** On 10 recorded systems, the block LU of SUPREM-IV needs 0.14 s per factorization, the same as
  MUMPS: both run at about 10 GFlop/s, near the limit of one core. KLU took 0.9 s per system. UMFPACK took 0.47 s, and its
  solution was wrong as called here; this was not looked into. PETSc's own LU did not finish.
- **MUMPS options**: ordering changes nothing. Without scaling 7 % less, not worth the risk.
- **Old factors as the preconditioner of GMRES**: the extra substitutions cost what the factorizations save.

## What more would take

- Of the 92.7 s, factorization and substitution are 37 s. With an assembly that costs nothing, the sweep would still take
  48 s, 12 times as fast as before. So 10 times would need nearly that.
- Exponentials and logarithms four at a time: about 14 s less (estimate), for a maths library of our own.
- Impact ionization in the tables, and a node part for Lombardi: would bring those two cases near the others.

Not run: the example flows from start to end, the 3D examples, and the calibration comparisons.
