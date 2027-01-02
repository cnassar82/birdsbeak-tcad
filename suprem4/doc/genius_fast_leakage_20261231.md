# Fast assembly for leakage, breakdown and EJ/EQF mobility (2026-12-31)

`DDML1` now assembles tunneling (`TAT=hurkx`, `BBT=local|hurkx`), impact ionization (`GradQf`, `EVector`, `EdotJ`, `ESide`) and the
mobility forces `EJ` and `EQF` from the tables of `ddm1_semiconductor_fast.cc`. Before, any of them sent the whole region to the
element-by-element assembly. Workstream 1 of the device-simulation plan. Background: `genius_speed_20261230.md`.

## Time

Wall time on one processor, one run at a time. "Old" is v0.6.0 (357decf). First five rows: transfer and off-state sweeps of a small
2D transistor (0.3 um gate, 2 nm oxide, van Dort); last row: a short drain sweep of a power transistor.

| Case | old | new | ratio |
|---|---|---|---|
| no leakage model | 19.4 s | 20.9 s | 0.9 (assembly unchanged) |
| `tat=on` | 130.5 s | 34.2 s | 3.8 |
| `bbt=hurkx` | 105.1 s | 22.5 s | 4.7 |
| `bbt=local` | 92.7 s | 21.9 s | 4.2 |
| `impact=local` | 114.2 s | 30.8 s | 3.7 |
| power transistor, impact ionization | 14.8 s | 6.2 s | 2.4 |

The 174 s in `tat_leakage_20261231.md` is the same TAT case, measured with other programs running.

## Are the results the same?

- **Both assemblies at the same state** (`GENIUS_ASSEMBLY=check`), 28 cases: triangles, quads, stressed 3D prisms, one and two
  processors. Residuals differ by at most 6e-15 of a row's terms. Jacobian rows differ by less than 1e-9, except where the reference
  itself has no defined derivative (below): one or two comparisons in three of the cases.
- **Does the check find errors?** Nine deliberate ones, in a separate build: a factor 1 + 1e-5 on one derivative (seven kinds) or
  1 + 1e-9 on one residual term (two kinds). Each makes the test fail: derivatives in 79 to 94 % of the comparisons of a case,
  residuals in 23 and 68 %.
- **Currents** of the five transistor cases above 1e-13 A: within 1.2e-5 of v0.6.0; without a leakage model identical in every digit. The
  power transistor's drain current is 1e-14 A, where v0.6.0 itself closes the sum of the currents only to 2.4 %; there the two
  differ by up to 2.3 %.

## Changes to the reference assembly

- **Quads:** the least squares matrix of `Quad4_FVM::gradient` adds up to zero only to 5e-14, so a constant potential of 5 V gave a
  field of up to 2.5e-13 V per element. The gradient now uses differences to the first vertex. The two assemblies disagreed by up to
  5e-6 of a Jacobian row on quads for this reason, already in v0.6.0; now by 2e-10.
- **`II.Force=EdotJ`** overwrote the mobility's field of the element, so with `EJ` or `EQF` the mobility of the element's next edges
  was wrong. Decks with both change; Wafer Fab writes neither.
- The angle between edge and current is used directly, not recovered from 0.5 + 0.5 cos: rounding only.

## Where there is no derivative

A flat quasi-Fermi potential has a gradient whose direction is rounding, and a current left over from cancellation has a sign that is
rounding. Models that use them (`EJ`, `EQF`, impact ionization) then have an arbitrary derivative, in both assemblies. `check` now
prints a second line, "beyond rounding": it compares the reference with itself at five states that differ in the last digit, and leaves
out differences below 100 times that. A few such points escape the five samples; the test allows 5 % of the comparisons.

## What does not work

- **`II.Force=GradQf` with `Mob.Force=EJ` in the on state** does not converge in the test transistor (2 V on the gate), with either
  assembly and in v0.6.0. `ESide` converges, but needs over 500 Jacobians for 13 bias points.
- `DDML2`, `EBML3` and `QDDM` keep their own, slower assembly.

Test: `suprem4/tests/test_genius_assembly.py`.
