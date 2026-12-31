# Density gradient (`quantum=`) in 2D MOS transistors (2026-12-31)

`physics quantum=on|holes|both` was validated in 3D fins only. It is now compared with a Schrödinger-Poisson solution in 2D MOS
structures and solves processed transistors without help. Three faults were corrected on the way. Workstream 6 of the device-simulation plan.

- Code: `Genius-TCAD-Open/src/solver/dg/`, `src/solver/ddm_common/mob_semiconductor.cc`, `workbench/fab_electrical.py` (`mesh_card`),
  `suprem4/core/src/capi.cpp` (`surf.first`)
- Test: `suprem4/tests/test_genius_quantum_mos.py`; reference: `suprem4/tests/schroedinger_poisson.py`

**Nothing was fitted.** The density-gradient constants of silicon and SiO2 are those of the 3D work (3.6 for electrons, 5.6 for holes).

## Against Schrödinger-Poisson

n+ gate, SiO2, uniform p-silicon, 300 K. The table has the gate voltage the quantum solution needs beyond the classical solution of the same
code, in mV, at the same electron density. SP = Schrödinger-Poisson (both ladders, wave functions reaching into the oxide), DG = `quantum=on`,
vD = `vandort=on`. Genius on 0.1 nm rows.

| Na (cm⁻³) | Oxide | 1e12 cm⁻²: SP / DG / vD | 3e12 cm⁻²: SP / DG / vD | 1e13 cm⁻²: SP / DG / vD |
|---|---|---|---|---|
| 1e17 | 1.5 nm | 43 / 44 / 51 | 70 / 71 / 83 | 131 / 135 / 157 |
| 1e17 | 3 nm | 44 / 37 / 46 | 71 / 70 / 82 | 132 / 136 / 158 |
| 1e17 | 8 nm | 48 / 43 / 51 | 73 / 71 / 86 | - |
| 5e17 | 1.5 nm | 71 / 65 / 78 | 92 / 91 / 111 | 146 / 150 / 181 |
| 5e17 | 3 nm | 75 / 73 / 88 | 96 / 95 / 116 | 148 / 151 / 189 |
| 5e17 | 8 nm | 91 / 87 / 108 | 109 / 107 / 140 | - |
| 2e18 | 1.5 nm | 122 / 125 / 140 | 136 / 141 / 165 | 178 / 183 / 233 |
| 2e18 | 3 nm | 138 / 137 / 152 | 151 / 151 / 184 | 188 / 191 / 264 |
| 2e18 | 8 nm | 191 / 190 / 221 | 198 / 198 / 260 | - |

- Density gradient: within 7 mV everywhere. Electrons in strong inversion 0.995 to 1.05 of the reference, their mean depth within 13 %.
- Van Dort: 2 to 76 mV too much, growing with doping and charge.
- **Holes:** their mean depth agrees within 3 to 8 %. Their voltage shift is **not verified**: it is 25 to 140 mV larger than in the
  reference, whose single effective mass has too few valence states to judge it.

## The device mesh needs a finer first row

`regrid device` puts the first silicon row 1 nm below the oxide. At high doping the whole inversion layer lies in that row. Extra gate voltage
at 1e13 cm⁻² against the classical solution on 0.1 nm rows, with the row growth of the device mesh:

| First row | 5e17, 3 nm: classical / vD / DG | 4.4e18, 1.8 nm: classical / vD / DG |
|---|---|---|
| 0.1 nm (uniform) | 0 / 189 / 151 mV | 0 / 284 / 224 mV |
| 0.125 nm | -1 / 186 / 152 | 0 / 281 / 227 |
| 0.25 nm | -3 / 171 / 152 | -4 / 256 / 227 |
| 0.5 nm | -11 / 141 / 152 | -17 / 210 / 228 |
| 1 nm (default) | -29 / 92 / 178 | -43 / 141 / 276 |
| Schrödinger-Poisson | 148 | 217 |

Transistors from saved process runs of the examples (December 2026), VT at 1e-7 A/um with 50 mV on the drain, saturation current in uA/um at 3.3 V (0.4 um) or 1.2 V (0.13 um):

| Device | Model | 1 nm | 0.5 nm | 0.25 nm | 0.1 nm |
|---|---|---|---|---|---|
| UCB CMOS161 NMOS, 0.4 um | density gradient | 0.625 V, 345 | 0.628, 344 | 0.629, 343 | 0.629, 344 |
| | van Dort | 0.637, 343 | 0.640, 341 | 0.642, 339 | |
| | classical | 0.572, 358 | 0.576, 356 | 0.577, 356 | |
| UCB CMOS161 PMOS, 0.4 um | density gradient | 0.586, 189 | 0.588, 188 | 0.589, 187 | |
| | van Dort | 0.594, 192 | 0.596, 189 | 0.597, 187 | |
| RIT 100 nm NMOS, 0.13 um, 4.4e18 | density gradient | 0.583, 98 | 0.584, 110 | **0.587, 118** | **0.587, 118** |
| | van Dort | 0.554, 178 | 0.571, 161 | 0.580, 145 | 0.583, 134 |
| | classical | 0.396, 297 | 0.410, 277 | 0.417, 260 | 0.419, 248 |
| RIT 100 nm PMOS, 0.13 um | density gradient | 0.800, 23.8 | 0.807, 23.2 | 0.813, 22.5 | 0.814, 22.2 |
| | van Dort | 0.719, 38.0 | 0.738, 34.1 | 0.747, 31.1 | |
| | classical | 0.554, 69.5 | 0.569, 65.4 | 0.577, 62.5 | |

- **Wafer Fab now uses a 0.25 nm first row for devices with `quantum=`** (2 to 4 % more mesh points). On the three devices also run on
  0.1 nm rows, the current is then within 1 %.
- `surf.first` below 1 nm had no effect until now: the geometry core raised it to 1 nm without a message. It accepts 0.1 nm and more.
- **Classical and van Dort currents are not converged at high doping**, at 1 nm or any finer row above. The default row stays at 1 nm: the
  example decks and the IALM mobility were calibrated on it, where van Dort's excess and the coarse row partly cancel.

## Convergence of processed transistors

24 of 24 runs (the four devices above; classical, van Dort, `quantum=` for the channel carrier, the same with Fermi statistics, `both`, Fermi
statistics alone) solve all transfer curves (low and high drain voltage) and the drain sweep between them, without a voltage step cut. All
contact currents add up to zero within 3e-14 A/um. A quantum run takes 3 to 12 times as long as a classical one: the density gradient
does not use the fast DDML1 assembly.

`test cv` with a depleted polysilicon gate (CMOS161 capacitor, 7.8 nm): the inversion capacitance falls from 3.85 fF/um² (classical) to
3.79 (van Dort) and 3.70 (`on`), the accumulation capacitance at -4 V from 4.24 to 4.20 and 4.03 (`both`).

## Which setting

- NMOS: `on`. PMOS: `holes`. `both` gives the same threshold and on-current as the channel carrier alone and takes 4 to 32 % longer; it matters for a
  capacitor swept through accumulation.
- **It does not fit into a calibrated deck.** The CMOS161 and CMOS180 decks were calibrated with van Dort, the RIT 100 nm deck without any
  quantum correction. On that NMOS `quantum=on` gives 0.4 times the saturation current of the deck's classical model (0.66 of van Dort's), and
  the agreement with the thesis is lost. Workfunction and mobility would have to be fitted again.
- With IALM the density gradient can raise the on-current of a small transistor (by 29 % on the 2 nm test transistor): the carriers lie deeper,
  and the surface scattering terms were calibrated with classical profiles.

## Corrected

1. **`fermi=on` with `quantum=`** (2D and 3D): the current equations left out the Fermi correction. Threshold 57 to 59 mV too high; now within
   0.2 mV of Boltzmann, as in the classical solver. Ohmic contacts and resistive silicide contacts left
   out band-gap narrowing: with `gate_tunneling=direct` a polysilicon gate had about 1e-13 A/um at 0 V, now 1e-15 (rounding). No shipped deck combines the two.
2. **`fermi=on` was ignored in 3D test decks.** Polysilicon in 3D still uses Boltzmann statistics.
3. **Exported mobility** with `quantum=` or `vandort=on` was 2 to 17 times too low in the inversion layer (viewer only; no current changes).

New: `quantum=both`.

## Derivatives

PETSc's comparison of the Jacobian with differences, with and without Fermi statistics, metal, polysilicon and resistive gates: worst 1e-5 for
electrons and `both`. `holes` has one point at 6e-5, a wild Newton iterate. Its error follows the size of the difference step (1.2e-5, 6.2e-5, 6.3e-4 for
steps of 3e-9, 1.5e-8, 1.5e-7), so it belongs to the comparison, not to the Jacobian.

## What does not work

- `test ac` and `test cv freq=` with `quantum=`: refused, use `vandort=on`.
- Silicon nitride and HfO2 have no density-gradient constants of their own (1.0 is used, SiO2 has 5 and 20). Untested in contact with silicon.
- No comparison with measured transistors: the mobility models are calibrated with classical or van Dort profiles.
- About a quarter of gate-edge meshes have one surface point beside the gate without a row under it, at any first row.
