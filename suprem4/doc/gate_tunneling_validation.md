# Gate current in Genius: tunneling against measured oxides (2026-12-31)

`physics gate_tunneling=direct|fn` and `hot_carrier=on` now solve the gate current together with the device: what leaves the gate
arrives in the silicon, and the currents of all contacts add up to zero. It works with every gate Wafer Fab exports: ideal, polysilicon
(`poly_depletion=on`), a line of the mesh, and resistive silicide, in 2D and 3D. The tunneling model is new and was compared with
published measurements. Workstream 3 of the device-simulation plan.

- Code: `Genius-TCAD-Open/include/solver/oxide_tunneling.h` (formulas), `src/solver/ddm_common/gate_current.cc`
- Test: `suprem4/tests/test_genius_gate_current.py` (the tables below, the current balance, AC)

## Model

- Tsu-Esaki integral over the energy; WKB transmission with the Franz two-band dispersion in SiO2 (mass 0.61 m0, gap 9 eV), times the
  reflection of the electrons at the interfaces (Register et al. 1999). Direct tunneling contains Fowler-Nordheim tunneling.
- Three currents: conduction band electrons, holes, and valence band electrons.
- With `quantum=on` the tunneling electrons start from the level of a triangular well, with `vandort=on` from the shifted band edge.
- `gate_tunneling=fn` is the textbook formula alone, for thick oxide. Its constants are now those of a published fit to 7.5 nm oxide
  (arXiv:1604.03353: barrier 2.9 eV, mass 0.5). The old ones gave 7 to 22 times more current.
- Hot carriers: Fiegna's lucky-electron integral, as before, with the barrier kept above 1 eV (Genius aborted above VGS = 3 V on 2 nm).

**What was fitted:** one factor, 0.46 on the hole current, to the PMOS data at 1.85 and 2.16 nm below. The mass, gap and the factor 1.0
of the two electron currents were chosen once for all oxides, looking at the data in this report. They are not an independent prediction.

## Measured oxides

Simulated / measured current density. n+ or p+ poly gate 1e20 cm⁻³, thickness as stated by the authors.

| Data | Oxide | Simulated / measured |
|---|---|---|
| Electrons, NMOS inversion, 1-2.4 V (N. Yang 1999) | 1.46 nm | 0.67-0.89 |
| | 1.55 nm | 0.48-0.62 |
| | 1.79 nm | 0.79-1.02 |
| | 2.0 nm | 0.45-0.66 |
| Electrons, accumulation, 2 / 3 / 5 MV/cm (Wu 1999) | 2.5 nm | 1.75 / 1.27 / 0.95 |
| Electrons, 9 MV/cm (Nagano 1994), `direct` / `fn` | 5.26 nm | 1.46 / 1.44 |
| Holes, PMOS inversion, 1-2.5 V (K.-N. Yang 2000) | 1.85 nm | 1.93-0.48 |
| | 2.16 nm | 1.96-0.65 |
| Gate valence electrons, NMOS substrate current (K.-N. Yang 2000) | 1.85 nm, 2.25-2.5 V | 0.56-0.74 |
| | 2.16 nm, 2-2.5 V | 0.96-1.28 |

An ideal n+ gate at 1 and 2 V, the only gate v0.6.0 gave a current for: v0.6.0 was 18 to 47 times above N. Yang's oxides at 1.46, 1.79 and
2.0 nm; now 0.60 to 1.2.

The curves of N. Yang, Wu, Register and Nagano were read from figures in S. Markov's thesis (Glasgow 2009), not from the papers.

### What does not match

- **Register's own 2.2 and 2.5 nm oxides:** 0.18-0.55 and 0.38-0.94. Wu's data for the same thicknesses give 1.1-1.5 (3.3 at
  1 MV/cm) and 0.95-1.75. The two groups differ by more than the model does from either; the thickness is the likely reason.
- **3.25 nm (Nagano):** 0.013 to 0.1, far too low. 4.26 nm: 1.7 at 9 MV/cm. No single set of constants fits all of Nagano's oxides.
- **Holes below 1 V:** up to 7 times too high, 25 at worst. At 1.23 nm, not used in the fit: 3.1-5.2 times too high at 1-1.5 V.
- **Gate valence electrons, 1.85 nm at 2 V:** 0.22; almost no current below the voltage where the bands overlap, where the measurement still
  has some.
- **7.5 nm oxide, 6-10 MV/cm (the published fit):** 0.24-0.7 for electrons from a metal gate, 7-10 times too high for electrons from the
  channel with `direct`. For thick oxide `fn` is the safer choice.
- **Not modeled:** traps in the oxide (stress-induced leakage), image force, nitrided oxide. HfO2 and nitride use the same code with
  textbook barriers and masses and have **not** been compared with data.

## Does the current balance?

Small NMOS, 2 nm oxide, 0.3 um gate. A/um:

| Gate | Gate current at VGS = 2 V | At 0 V | Sum of all contacts |
|---|---|---|---|
| ideal metal | 6.22e-10 | 6e-27 | 2e-15 |
| n+ poly | 5.93e-10 | 6e-16 | 3e-15 |
| line | 6.30e-10 | 3e-27 | 1e-14 |
| resistive silicide | 6.22e-10 | 0 | 6e-14 |
| n+ poly, van Dort | 4.45e-10 | 4e-16 | 2e-15 |
| ideal metal, `fn` | 5.03e-12 | 0 | 3e-15 |

- **Solvers:** DDML1, DDML2 and energy balance with lattice temperature agree (6.22e-10); density gradient gives 6.89e-10.
- **Processors:** one, two and three processes agree within 1e-6.
- **Derivatives:** within 2e-8 of finite differences, term by term. PETSc's Jacobian test gives the same with and without tunneling (worst 2.8e-5).
- **AC:** the gate conductance at 1 Hz is the slope of the DC current within 3e-4.
- **3D:** an extruded poly / 2 nm oxide / silicon column carries the current per area of its 2D twin within 1 % from -1 to -3 V.
- **Processed transistors** (SUPREM, 2.5 nm oxide, Wafer Fab's export; NMOS and PMOS; ideal, poly and resistive silicide gates): the contacts add up to
  zero within 5e-15 A/um, resistive silicide 4e-13.
- **Cost:** a gate and a drain sweep take 6.7 s with tunneling and 5.6 s without.
- **Without a gate current** the drain currents of this transistor are those of v0.6.0, digit for digit.

## Hot carriers

Not compared with measured gate currents. The substrate current (`impact=`) peaks near half the drain voltage, as published. The gate
current does not: with 8 nm oxide at VDS = 3 V it rises until VGS = 4.5 V, because above VGS = VDS the oxide field stops pushing electrons back.

## What does not work

- **Rounding floor:** the current of a poly gate is a sum over an ohmic contact and carries about 1e-15 to 6e-15 A/um of rounding, a resistive gate about
  1e-13. Smaller gate currents, and their slopes, mean nothing. An ideal gate has no such floor.
- **`quantum=on` with a poly gate** has 6e-14 to 1.3e-13 A/um at 0 V (1.2e-11 at 1 V): the ohmic contact of the density-gradient solver leaves out
  band-gap narrowing. An ideal gate has zero.
- **Range:** the gate has to be within 30 nm of the silicon through a single insulator. An oxide/HfO2 stack gives no gate current; Genius warns.
- **Energy balance with electron temperature** (`EB.Level=Te`) does not solve this transistor, with or without tunneling.

## Corrected on the way

- **`impact=local` with IALM mobility:** Genius aborted at some large voltage steps, also in v0.6.0. An iterate held about 1e24 carriers per cm³, and the
  exponent of the hole roughness mobility overflowed. It is now capped at a value no real density reaches; Lucent and Sdevice, with the same
  formula, have the same cap. Test: `suprem4/tests/test_genius_ac_mosfet.py`.
- **Hot carriers in equilibrium:** the term is off in `SOLVE Type=EQUILIBRIUM`; it kept Newton's iteration flipping between two states.
- **AC with van Dort on several processors** could abort when one process owned no shifted node (since the AC work of the same day, never released).

## Sources

- N. Yang et al., IEEE Trans. Electron Devices 46, 1464 (1999); J. Wu et al., IRPS 1999, p. 389; L. F. Register, E. Rosenbaum and K. Yang,
  Appl. Phys. Lett. 74, 457 (1999); S. Nagano et al., J. Appl. Phys. 75, 3530 (1994)
- K.-N. Yang et al., IEEE Trans. Electron Devices 47, 2161 (2000)
- D. Islamov et al., arXiv:1604.03353
- S. Markov, PhD thesis, University of Glasgow (2009)
