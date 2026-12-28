# Audit of the five-stream model and its CMOS161 calibration (2026-12-27)

Checked: commit `492e605` (dislocation loops, phosphorus clusters, boron cluster dissolution, `data/models/five_stream.mod`)
against release v0.47.0. Numbers marked **fitted** were used to choose a value; **check** means they were not.

## 1. Findings and fixes

| # | Problem in `492e605` | Effect | Fix |
|---|---|---|---|
| 1 | The file adds a constant inert surface recombination (2.5e-3 cm/s) to that of the growing oxide and matched the pair only at 1100 C. Below 1000 C the constant part is the larger one. | Oxidation-enhanced diffusion almost gone: boron marker x1.7 of inert at 850 C and x2.1 at 900 C, `two.dim` x8.0 and x6.1. Boron at the NMOS surface after the gate oxide 3.8e17 instead of 2.6e17. | `Krat` keeps the published product at every temperature. `five.stream` scales the injection with the total recombination (`Iboundary` in `src/diffuse/Interst.c`), so `theta` keeps its published value. |
| 2 | Dopant reaches the interface as pairs, but the interface traps and the oxide take substitutional dopant. Only the slow bulk reaction supplied it, in proportion to the size of the first node. | Phosphorus in the first node 7e16, next node 3e17, on every mesh. Trapped dose changes by 15 % with the mesh. A wet oxidation at 900 C stopped with "retry budget exhausted". | Pairs come apart at an interface at the rate they arrive, same equilibrium as in the bulk (`five_assemble` in `src/diffuse/fivestream.c`). |
| 3 | The traps also took phosphorus that is bound in clusters. | Hidden by problem 2. Without the correction Keys' anneal stops. | Traps see the unclustered part only (`P_trap_time` in `src/diffuse/Phosphorus.c`). |
| 4 | `trap.max` 6.8e14 (v0.47 uses 1.4e14, fitted to the PMOS threshold) compensated problems 1 and 2. | With both fixed it takes half of the n-well surface doping. | 1.4e14, as in v0.47. |
| 5 | The type of an end-of-range defect band was read from the highest damage at a mesh node. | N+ junction moves by 7.5 nm between a 4 and a 6 nm mesh. | At the edge of an amorphous layer the damage is the amorphization threshold. Now 3 nm. |
| 6 | "Regrown" flags and loop types were stored by node number. | Lost or shifted when a film, a regrid or renumbering came between. No effect on the CMOS161 junctions. With free implant interstitials the vacancies of the regrown layer were off by 13 times. | Regrown silicon is marked in its own defect fields; loop types follow the position. |
| 7 | A pair concentration at the solver's floor (1 cm-3, silicon without that dopant) counted as "still changing" because the solve asked for less than the floor each time. One node at the bottom of the wafer rejected the whole coupled solve. | 2D field oxidation of the 0.4 um PMOS: 12 steps in 10 minutes, none accepted in a replay. A small strip stops with an error. | `update_vars` in `src/diffuse/solve.c` counts the change a pair really makes. The replay runs without a rejected solve. `SUPREM4_SOLVE_DIAG` now names the species and node that hold a solve back. |
| 8 | Clusters grow only above the interstitial equilibrium I*, at first very steeply. A Newton step across I* overshot into the other branch and came back, without end (one n+ node, I/I* = 0.935 and 1.103 in turn). | The final RTA of the 2D NMOS takes over 40 minutes; every second or third solve is given up after 11 iterations. | A step that crosses I* at a node where clusters can grow stops just behind it (`five_cluster_switch` in `src/diffuse/active.c`). In a small n+ strip the solves given up fall from 19 to 1. Same equations; phosphorus differs by 0.07 % on average, 1.2 % at single nodes (other time steps). |
| 9 | Command reference and help pages were not regenerated. | `docs/tools/gen_command_ref.py --check` failed. | Regenerated. |

`tests/run_hollauer_models.py` has new checks for 1, 2, 5, 6, 7 and 8. They fail on `492e605` and pass now.

**Price of fix 2:** Keys' phosphorus anneal (1e14, 750 C) goes from 13.6 to 21.7 nm rms (`two.dim`: 35-43). The good value partly came from the
first node holding the phosphorus back. Michel's 14 boron anneals stay at 23.9 nm.

**Not changed, a calibration choice: the phosphorus diffusivity.** The file uses 0.01265 cm2/s, 2.98 eV (from Keys' anneal at 750 C) instead of v0.47's
3.85 cm2/s, 3.66 eV. That is 3.6 times faster at 850 C and 2.7 times at 900 C, where the gate oxide grows, and the threshold implant spreads more. One value changed, all else equal (true 1D columns):

| | v0.47 | five.stream, 2.98 eV (file) | five.stream, 3.66 eV |
|---|---|---|---|
| PMOS threshold, long channel, body 0 V | 0.502 V | 0.448 V | 0.500 V |
| CMOS161 n-well SRP | 1.16 | 1.07 | 1.09 |
| CMOS161 N+ SRP | 1.48 | 1.33 | 3.25 |
| Keys 2001, rms depth | 35-43 nm | 21.7 nm | 83.9 nm |

(These columns grow 7.0 nm of gate oxide instead of 7.8 nm, so only the differences count.)

## 2. fermi and two.dim against v0.47

All structure files are byte-identical to v0.47.0 with both models: the shipped 2D strip columns (p-well, n-well, N+, P+) of CMOS161 and CMOS180, the same eight columns with
`mode one.dim`, and a small 2D MOS deck with vertical and with viscous oxidation. Checked on the final build, after all fixes. The complete 2D devices were not rerun with these two models.

One intended difference: in `mode one.dim`, `etch oxide dry` and `etch oxide isotropic` did nothing in v0.47 and etch now (commit `c155c8e`). A one-dimensional
deck with such an etch gives a different structure with any diffusion model. The shipped decks are not affected: their 1D columns are narrow 2D strips.

## 3. CMOS161 with five.stream against v0.47

`five.stream` with `data/models/five_stream.mod` and `plus.n = 1` on all implants, against the v0.47 deck (`two.dim`). The electrical settings are those of the v0.47 deck in both cases.
**Fitted:** the SRP profiles were used for the file's damage and cluster values; the electrical settings (interface charge, series resistance, trap density) were fitted with v0.47 profiles.
**Check:** all C-V and I-V numbers of five.stream below. No value was changed to improve them.

### Worse than v0.47

- **PMOS threshold**, about 28 mV lower at both gate lengths, 55 mV in the 1D columns. Cause: the phosphorus diffusivity of the file (section 1).
- **PMOS drain current**, 5 to 15 % above UCB's measured ID-VDS at 0.4 um; v0.47 -4 to +8 %.
- **PMOS body effect** at 0.4 um: the threshold error changes by 66 mV from 0 to 3 V body bias; v0.47 37 mV.
- **P+ sheet resistance** 96 ohm/sq; v0.47 76, measured about 80.
- **CMOS180 n-well SRP** 1.33; v0.47 1.19.

### SRP (error factor, 1.00 is perfect; true 1D columns)

| | p-well | n-well | N+ | P+ |
|---|---|---|---|---|
| v0.47 | 1.30 | 1.16 | 1.48 | 1.59 |
| `492e605` | 1.28 | 1.27 | 1.41 | 1.59 |
| fixed | 1.32 | 1.07 | 1.33 | 1.59 |

### C-V and long-channel threshold (shipped strip columns, gate oxide 7.8 nm)

| | C-V rms, fF/um2 | depletion branch only | NMOS threshold, 0 V body | PMOS threshold, 0 V body |
|---|---|---|---|---|
| v0.47 | 0.141 | 0.059 | 0.583 V | 0.560 V |
| `492e605` | 0.174 | 0.227 | 0.736 V | 0.438 V |
| fixed | 0.133 | 0.054 | 0.591 V | 0.505 V |

### 2D devices

Threshold (mV) against UCB's SPICE card, |VD| = 0.05 V, body bias 0 / 1 / 2 / 3 V:

| | v0.47 | five.stream |
|---|---|---|
| NMOS 0.4 um | -41 / -21 / -47 / -45 | -33 / -9 / -34 / -30 |
| PMOS 0.4 um | +2 / +6 / +13 / +39 | -26 / -11 / +9 / +40 |
| NMOS 1 um | -25 / -10 / -22 / -34 | -14 / +2 / -10 / -21 |
| PMOS 1 um | +7 / +6 / -8 / -16 | -21 / -9 / -7 / -2 |

0.4 um against UCB's measured curves, body bias 0 V:

| | v0.47 | five.stream |
|---|---|---|
| NMOS subthreshold, gate voltage at 1 nA to 3 uA | -48 to -18 mV | -41 to -10 mV |
| PMOS subthreshold | +19 to +36 mV | -14 to -1 mV |
| NMOS ID-VDS, 2 to 4 V gate | -12 to +4 % | -12 to +3 % |
| NMOS ID-VDS, 1 V gate | +35 to +37 % | +31 to +32 % |
| PMOS ID-VDS, 1 to 4 V gate | -4 to +8 % | +5 to +15 % |

At 1 um the measured curves are usable from 1 uA up. Gate voltage at 1 and 3 uA against the measurement: NMOS v0.47 -17 / -53 mV, five.stream -7 / -43 mV; PMOS v0.47 -5 / +35 mV,
five.stream -42 / -25 mV. Currents against the card at 1 um, 1.5 to 3 V gate, body bias 0 V: NMOS -1 to +7 % (v0.47) and -1 to +6 %; PMOS -2 to 0 % and +2 to +3 %.

**Verdict:** the NMOS is slightly better than with v0.47 at both lengths, the PMOS is worse on threshold and drain current. By the four-curve rule (SRP, C-V, ID-VG, ID-VDS) five.stream is not calibrated
for CMOS161: the PMOS fails on threshold and ID-VDS. The P+ profile (1.59) and the NMOS current at 1 V gate (+31 % at 0.4 um) are open in both models.

The NMOS devices ran on the build before fix 8 up to the source/drain implant and on the final one from there; the PMOS devices ran on the build before fix 8.

## 4. Known limits

- Fix 8 does not remove every slow solve: the 0.4 um NMOS still gave up 12 in its whole RTA and recovered with shorter steps (before: 151 in the first 10.9 of 15.6 s, then stopped).
- Dopant bound in clusters still segregates into the oxide, as in v0.47.
- The loop type is decided again at each diffusion card without `continue`, from the damage left at that time.
- The threshold implant's spreading at 850-900 C rests on Keys' anneal at 750 C; no measurement of the inert phosphorus diffusivity between 800 and 900 C was used.

## 5. New boron activation time (2026-12-28)

Sections 1 to 4 describe the file before this change. In `data/models/five_stream.mod` one value changed: `act.tau.0` of boron (E 4.0 eV) from 2.0e-15 to 7.2e-15.
**Fitted** to the P+ SRP of CMOS180 alone (3e15 cm-2, 20 keV, 1050 C 5 s). **Check:** everything else below.
The CMOS161 and CMOS180 run sheets give the same P+ implant and RTA, yet the two profiles differ by a factor of 1.47. The CMOS180 profile shows no silicide, so its depth zero is
taken as the bare silicon surface (an inference; the report does not say).

| | before | now |
|---|---|---|
| CMOS180 P+, 50-180 nm, depth from the bare surface (fitted) | 1.40 | 1.11 |
| CMOS180 P+, 50-220 nm, depth zero as in section 3 | 1.65 | 1.44 |
| CMOS161 P+, 50-220 nm (check) | 1.59 | 1.38 |
| P+ sheet resistance, ohm/sq; measured 80 (CMOS161) and 64 (CMOS180) | 96 | 105 |
| Well profiles, CMOS161 p / n, CMOS180 p / n (check) | 1.31 / 1.08 / 1.17 / 1.33 | unchanged |

CMOS161 PMOS 0.4 um (check), restarted from the gate etch, same build and deck, only this file differs:

| | before | now |
|---|---|---|
| Threshold minus UCB's SPICE card, body 0 / 1 / 2 / 3 V, mV | -26 / -11 / +9 / +40 | -26 / -9 / +12 / +44 |
| ID-VDS against the measurement, 1 / 2 / 3 / 4 V gate, drain 0.5 to 3 V | +14 to +15 / +6 to +9 / +6 to +14 / +5 to +11 % | +13 to +14 / +5 to +8 / +5 to +12 / +4 to +10 % |

- **The cluster values are not tested by the P+ SRP.** With this `act.tau.0` the fit is the same with other cluster values and with `cl.ac=0` (1.10 to 1.11 and 1.38), so `cl.*` keep their
  earlier values. Commit `b988bb7` had changed three of them without support from the data; the change also weakened the cluster dissolution that the regression test guards.
- Regression tests: all 39 pass. Michel 1987: 23.9 nm rms, as before.
- **Still wrong:** the P+ sheet resistance is further off. The CMOS180 profile itself integrates to about 110 ohm/sq, so its SRP and its four-point probe cannot both be matched.
- The tail of CMOS180 beyond 180 nm stays 1.8 times off. The PMOS threshold and current errors are not caused by the P+ values; the verdict of section 3 stands.
- Not rerun: PMOS 1 um, saturation at 3 V drain, NMOS devices.
