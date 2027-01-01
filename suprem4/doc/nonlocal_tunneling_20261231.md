# Tunneling along a path: band to band and through traps (2026-12-31)

Genius can now follow the path a carrier tunnels along instead of using the field at one point: `MODEL BBT=nonlocal` (from the valence to
the conduction band) and `MODEL TAT=nonlocal` (between the bands and the SRH traps). Device files: `physics bbt=nonlocal tat=nonlocal`.
Silicon and polysilicon, 2D only, drift-diffusion and density gradient. Workstream 4 of the device-simulation plan.
Test: `suprem4/tests/test_genius_nonlocal_tunneling.py` (26 s). Decks that do not use the new words are unchanged.

## What does not work

- **Two heavily doped published diodes are far too high** (Murphy-Armando, AB3 up to 1000 times, AB1 up to 39 times), simulated as abrupt
  junctions with the doping the paper states. The acceptance goal (a factor of 2) is missed. No model that depends on the field can fit both
  AB3 and the Klaassen diode this way: at 2 V an abrupt AB3 has a peak field of 1.15 MV/cm, the Klaassen diode at 3.3 V only
  0.87 MV/cm, and AB3 leaks ten times less. The likely reason is a graded junction in the real diodes, but their profile is not published.
- **The 96 K diode is 5 to 20 times too low** (0.4-0.6 V). It does solve, which it does not with `TAT=hurkx`.
- **Small currents at low temperature are lost in rounding.** At 96 K the anode and cathode currents agree only above 5e-8 A/cm²
  (0.34 V on this diode). The electron flux that carries less than that through 2e19 cm⁻³ silicon is below double precision.
- **No Si/SiGe tunnel transistor:** Genius has no SiGe material. A path also ends at the boundary of its region.
- **Not available** with lattice heating or the energy balance (`self_heating=`), in the HALL solver, and in 3D. These stop with an error.
- **Slow:** `tat=nonlocal` takes about 15 times as long as `tat=hurkx` on a small transistor with a fine mesh (44 s against 3 s), `bbt=nonlocal`
  2 to 3 times as long as no tunneling. A transfer test of the RIT 100 nm NMOS takes 1.4 times as long with both, a voltage pulse 6 times (151 s against 25 s). Two processes halve the added time.
- **Left out of the physics:** direct-gap and trap-to-trap tunneling, trap levels away from midgap, the quantum levels in the accumulation layer
  (only the density-gradient edge), and crystal direction (one mass for each band).

## Model

Every point of the mesh (three per triangle) starts a path along the field of its band edge, and the path follows straight lines through the
triangles until it reaches the other band. Silicon surfaces reflect it.

**Band to band** (Kane's phonon-assisted rate, for a field that changes along the path; Kao et al. 2012):

    G = C |∇Ev| √l / (Iv Ic) exp(−2 ∫κ dx) (fv − fc),    Iv, Ic = ∫dx/κ of the two branches, l = path length

C is set so that a uniform field gives A F^2.5 exp(−B/F). The hole stays at the start of the path and the electron appears at its end.

**Traps:** the SRH trap at the start of the path exchanges electrons and holes with every energy of the bands that a carrier can reach by
tunneling, and its occupation follows from the balance. Electrons and holes leave and arrive where the path meets the band, with the
occupation there. With a uniform field and flat quasi-Fermi levels this is Hurkx's formula. The local form sets a limit at pn = nie², which
the path does not have.

| Parameter (`PMI Type=Band`) | Default | Meaning |
|---|---|---|
| `A.NLBT`, `B.NLBT` | 4e14 cm^-0.5 V^-2.5 s^-1, 1.9e7 V/cm | Kane's constants for silicon at 300 K (Hurkx, Klaassen, Knuvers 1992) |
| `R.NLBT` | 1 | hole mass / electron mass along the path |
| `E.NLBT` | 0.037 eV | phonon energy, for the temperature dependence |
| `M.TAT` | 0.25 m0 | tunneling mass to the traps (shared with `TAT=hurkx`) |

Limits in the code: 100 nm longest path; no band-to-band path starts below 1e4 V/cm, no trap path below 1e3 V/cm.

## Checks

| Check | Result |
|---|---|
| Uniform field, 1 to 4 MV/cm: current / Kane's formula (triangles and quadrilaterals, along x and y) | 0.993-1.004 |
| The same on an 8 nm mesh at 4 MV/cm | 0.97 |
| Klaassen diode against an independent 1D program | within 3 % |
| Contacts at 0 V | no current |
| Holes generated = electrons generated | by construction; contact currents add up to 1e-15 A/µm |
| Derivatives of every path against differences of 1e-8 eV, summed over paths, relative to the current | BBT 2e-8, TAT 5e-5 |
| Fast and old assembly with both models | Jacobian 5e-13, residual 5e-16 |
| 1, 2 and 4 processes | within 2e-5 |
| AC conductance / DC slope: diode at 392 K; transistor, off | 1.0000; 0.9997-1.0002 |
| Trap current of a transistor against 1/lifetime, over four decades | proportional within 3 % |

## Against measurements

No tunneling constant was fitted. The doping and lifetime of the two Klaassen diodes are the values fitted earlier with `TAT=hurkx`
(`tat_leakage_20261231.md`), at 295 K below 1.9 V and at 294 K below 0.4 V.

**Reverse diode, Klaassen 1991, fig. 4:** simulated / measured.

| | 1.1 V | 1.9 V | 2.7 V | 3.3 V |
|---|---|---|---|---|
| 295 K, `bbt=nonlocal tat=nonlocal` | 1.01 | 0.93 | 0.62 | 0.57 |
| 338 K | 1.03 | 1.09 | 1.00 | 0.74 |
| 392 K | 1.12 | 1.22 | 1.24 | 1.13 |
| 295 K, `bbt=hurkx tat=hurkx`, Genius's constants | 1.02 | 0.93 | 0.46 | 0.28 |
| 295 K, `bbt=hurkx`, indirect constants | 1.02 | 0.94 | 0.56 | 0.41 |
| 295 K, `bbt=local`, indirect constants | 1.03 | 1.07 | 1.23 | 1.20 |

**Forward diode, fig. 3:** simulated / measured with `tat=nonlocal`.

| | 0.1 V | 0.2 V | 0.3 V | 0.4 V | 0.5 V | 0.6 V |
|---|---|---|---|---|---|---|
| 294 K | 0.68 | 0.77 | 0.91 | 0.90 | 0.58 | 0.52 |
| 294 K, `tat=hurkx` | 0.92 | 1.3 | 1.7 | 1.6 | 0.76 | 0.53 |
| 96 K | not resolved | not resolved | not resolved | 0.05 | 0.13 | 0.21 |

**Murphy-Armando et al., fig. 4** (lifetime fitted to AB5 with `tat=hurkx`): simulated / measured with `bbt=nonlocal tat=nonlocal`.

| Diode, stated doping | Junction | 1 V | 2 V | 3 V | 5 V |
|---|---|---|---|---|---|
| AB5, 2.5e17 cm⁻³ | abrupt | 1.1 | 0.87 | 0.61 | 0.25 |
| AB3, 1.48e18 cm⁻³ | abrupt | 140 | 1000 | 530 | 57 |
| AB3 | graded over about 10 nm | 89 | 114 | 86 | 16 |
| AB1, 3.56e18 cm⁻³ | abrupt | 2.4 | 23 | 39 | 28 |
| AB1 | graded over about 10 nm | 0.11 | 2.3 | 6.3 | 8.0 |

AB5 was simulated without impact ionization; with it the earlier 1D calculation gave 0.34 at 5 V. AB3 is too high at 0.5 V already, where only traps
count: its lifetime is longer than that of AB5.

## Constants of the local models

`BBT=local` and `BBT=hurkx` use A = 3.5e21 eV^0.5 cm⁻¹ s⁻¹ V⁻², B = 2.25e7 V cm⁻¹ eV^-1.5 and F², the formula of a direct gap. Against the published
constants for silicon (4e14 F^2.5 exp(−1.9e7/F)) they give 500 times less at 0.5 MV/cm, the same at 0.9 MV/cm and 100 times more at 2 MV/cm.
The published set is better at every temperature on the Klaassen diode (table above).

The defaults stay, so that existing decks give the same currents. `physics bbt=local bbt_constants=indirect` (or `bbt=hurkx`) selects the
published set. The factor in `BBT=hurkx` has the same limit at pn = nie² as the local trap model: on AB1 the current stops growing at 0.09 A/cm²
(0.02 of the measurement at 5 V).

## A silicon tunnel transistor

p+ source (1e20), 50 nm gate on both sides of 10 nm of silicon, n+ drain (5e18), 3 nm HfO2, VD = 1 V, abrupt junctions, 300 K:

| Model | VG = 0 | VG = 1 V | VG = 1.8 V | Best swing |
|---|---|---|---|---|
| no tunneling | 3e-16 | 6e-16 | 2e-15 A/µm | does not turn on |
| `BBT=local` | 2e-8 | 4e-5 | 3e-4 | no off-state |
| `BBT=hurkx` | 1e-13 | 1e-11 | 2e-11 | stops at the limit above |
| `BBT=nonlocal` | 3e-16 | 3e-9 | 1e-7 | **46 mV/decade** |

- The swing is below the 60 mV/decade of a thermal barrier and hardly depends on temperature: 50 mV/decade at 200 K. From 1e-14 to 1e-9 A/µm
  the average is 97 mV/decade.
- Mesh: 46, 50, 48 mV/decade with 1, 0.5 and 0.33 nm at the source junction; the current changes by up to 36 % at its foot and 27 % above 1e-12 A/µm.
- Density gradient (`QDDM`): 43 mV/decade and a third to a half of the current at 0.6 to 0.9 V. With traps (`TAT=nonlocal`, 1e-7 s) the off-current is 8e-15 A/µm and the swing 69 mV/decade.

This is not a comparison with a measurement.

## Leakage at the gate corner

Body and drain leakage of a small transistor (0.3 µm gate, 2 nm oxide, VD = 2 V, VG = −1.5 V) with a lifetime of 1e-7 s: 4.3e-11 A/µm with `TAT=hurkx`,
5.6e-10 with `TAT=nonlocal`. Two errors of the local model work against each other here. Its rate at the corner is about 10 times too high (seen with a
lifetime of 1e-3 s: 5.4e-13 against 5.6e-14), because the field at one point is higher than along the path, and its limit at pn = nie² cuts the current.
The band-to-band current there needs a fine mesh: with cells of 15 x 1.4 nm (along x and depth) at the gate corner it is 6 times, with 7.5 x 0.7 nm 13 % higher
than with 5 x 0.5 nm.

On the RIT 100 nm NMOS, run through Wafer Fab (lifetime 1e-7 s, VD = 1.2 V, VG = −0.6 to 0 V), the off-current is 1.3e-10 A/µm with either pair of models, at
most 5 % apart: its leakage comes from the wide junctions, not from the gate corner. VT and on-current do not change. Run time 299 s against 211 s.

## Error found in the AC solver

With `vandort=on` the AC solver used shifts of the band edges for a voltage that was never solved: after the last point of a DC sweep they were extrapolated
to the next one. After a coarse sweep the small-signal values were up to 10 % off. Fixed; v0.6.0 is not affected, its AC solver had no shifts.
Check: an AC solve right after a sweep in 0.25 V steps, in `test_genius_ac_mosfet.py`.

## Sources

- D.B.M. Klaassen, Solid-State Electronics 34 (1991): measured diodes, figs. 3 and 4.
- G.A.M. Hurkx, D.B.M. Klaassen, M.P.G. Knuvers, IEEE Trans. Electron Devices 39, 331 (1992): trap-assisted rate, constants A and B.
- K.-H. Kao et al., IEEE Trans. Electron Devices 59, 292 (2012): phonon-assisted rate along a path.
- F. Murphy-Armando et al., arXiv:1712.03011 (2017): three diodes, fig. 4.
