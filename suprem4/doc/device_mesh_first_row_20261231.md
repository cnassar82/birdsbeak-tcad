# The first silicon row of the device mesh

2026-12-31. 1D/2D only.

`regrid device` now takes the first silicon row under a gate from the channel doping: 0.2 to 1 nm. It was 1 nm for every device. At light doping
nothing changes that matters; at high doping the old row gave 14 to 22 % too much current.

- Rule: `inversion_row` in `suprem4/core/src/remesh.cpp`; default `surf.first=0`. A value set on the card wins.
- Test: `suprem4/tests/run_device_mesh_rows.py` (19 cases, 5 of them for the rule).

## Why not one fine row for every device

| Device | Channel field | 1 nm against 0.25 nm: VT, on-current |
|---|---|---|
| RIT 100 nm NMOS, 4.4e18 cm⁻³, deck physics | 1.2 MV/cm | 22 mV, -15 % |
| the same with van Dort | | 26 mV, -18 % |
| RIT 100 nm PMOS, 5.4e18 cm⁻³, classical | 1.3 MV/cm | 23 mV, -10 % |
| UCB CMOS161 NMOS, 0.4 um, van Dort | 0.29 MV/cm | 5 mV, -1.1 % |
| UCB CMOS161 PMOS, 0.4 um, van Dort | 0.27 MV/cm | 4 mV, -2.5 % |
| RIT PMOS150, 10 um, 67 nm oxide, deck physics | 0.01 MV/cm | 0.7 mV, +0.4 % |

On PMOS150 a 0.25 nm row buys nothing and costs quality: the largest angle of the mesh goes from 144 to 179 degrees.

## The rule

At the threshold, an inversion layer is about kT/(qE) thick, E being the surface field of the depletion charge. That is 1.6 nm at 1e17 cm⁻³ and
0.22 nm at 4.4e18. The row takes this value, 1 nm at most and 0.2 nm at least.

- E is integrated down the silicon at every gate point, to the depletion depth (twice the bulk potential) or the junction.
- The channel's doping type is the one most gate points have. The median of their fields counts, so a source that reaches under the gate does not.
- Silicon above 1e19 cm⁻³ is a source, drain or plate and is left out.
- One row for the whole mesh. Columns with different rows would shear the cells.

| Example | First row |
|---|---|
| RIT 100 nm NMOS / PMOS | 0.22 / 0.20 nm |
| RIT Advanced CMOS 2014 NMOS / PMOS | 0.69 / 1 nm |
| UCB CMOS161 NMOS / PMOS, 0.4 and 2 um | 0.89 to 0.91 / 0.96 nm |
| UCB CMOS180 NMOS / PMOS | 1 / 0.96 nm |
| UCB CMOS180 STI NMOS, RIT Sub-CMOS, PMOS150, silicon-on-glass | 1 nm |

## Results on the new default

The deck's own transfer test on a structure saved from an earlier process run:

| Device | Row | VT (low / high drain) | Linear / on-current |
|---|---|---|---|
| RIT 100 nm NMOS | 1 nm | 0.481 / 0.386 V | 81.3 / 295 uA/um |
| | 0.25 nm by hand | 0.497 / 0.407 V | 68.7 / 249 uA/um |
| | **0.217 nm, new default** | **0.498 / 0.408 V** | **68.7 / 251 uA/um** |
| UCB CMOS161 PMOS, 0.4 um | 1 nm | -0.5826 / -0.6503 V | 7.689 / 192.8 uA/um |
| | **0.963 nm, new default** | **-0.5830 / -0.6509 V** | **7.682 / 192.5 uA/um** |

Run times are the same for CMOS161 (53 s) and 76 to 90 s for the 100 nm NMOS.

## What remains

- **The RIT 100 nm example moves away from its thesis.** Its NMOS current was 288 uA/um against 299; expect about 15 % less. Part of that
  agreement came from the coarse row. The deck was not fitted again, and its report still shows v0.6.0.
- **Not fully converged at very high doping.** From 0.25 to 0.1 nm, the 100 nm NMOS loses another 5 % (classical) to 8 % (van Dort).
  `quantum=on` changes by less than 1 %.
- **Strong inversion** has a higher field than the threshold, so the 0.4 um transistors on rows of 0.9 to 1 nm still carry 1 to 2.5 % too much
  current. Their interface charge (`nint`) was fitted on that mesh, so the row was left there.
- About a quarter of gate-edge meshes have one surface point beside the gate without a row, at any first row.
- Only the two devices above were rerun through the electrical test. The others were only meshed.
