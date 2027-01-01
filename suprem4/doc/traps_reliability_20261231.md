# Traps, hysteresis and ageing in Genius (2026-12-31, hot-carrier law refitted 2027-01-01)

New in Genius: one trap model for all semiconductors, accurate in time, and the card `AGING`. New in Wafer Fab: `trap` cards and
the tests `hysteresis`, `bti`, `hci` and `tddb`. 2D only. Test: `suprem4/tests/test_genius_traps_reliability.py`
(`bti`, `hci` and the transistors from SUPREM take about 3 minutes each, the other parts 2).

## What to rely on

| Result | Status |
|---|---|
| Charge, filling and emptying of traps; VT shift of a given damage | agrees with theory (below) |
| Hysteresis window against the rate of the gate voltage | agrees with theory; not compared with a measurement |
| `bti`: VT shift of a PMOS under negative bias | law **fitted** to six published sets; rms factor 1.8, single sets up to 3.8 |
| `hci`: loss of current of the transistor behind the law | prefactor, mean free path and reach **fitted**; 10 stresses with VG up to 3 V, rms factor 1.19 |
| `hci`: the same technology, 0.8 in place of 0.7 µm | **blind**: 1.1 times too much, rms factor 1.22 |
| `hci`: another technology, 8 nm oxide | **blind**: 1.8 to 3.4 times too much |
| `hci`: a third technology, 17.5 nm oxide, 0.8 µm | **blind**: 0.3 to 0.5 of the measured loss after 1000 s and more |
| `hci`: growth of the loss from 5.5 to 7.5 V | too weak: 2.7 times, measured 3.6. Lives at a lower voltage come out about 4 times too short |
| Mobility lost to new interface traps (IALM) | **fitted** to one NMOS, within 3 % at five carrier densities; 6 % of the loss in the hot-carrier test (1.47 % with it, 1.39 % without) |
| `tddb`: life against field and temperature | law **fitted** to one oxide (rms factor 1.8); a second one (**blind**) lives 6 times longer than predicted |

All absolute lives depend on the process. The constants are keys of the cards, for values measured on your own.

## Traps

`PMI Region=... Type=Trap string<Type>=Bulk|Interface double<Bulk.Density>=|double<IF.Density>=` now gives uniform traps without a
profile. Six nearly identical copies of the model are one class (`include/material/trap_levels.h`).

Corrected:

- **Charge was lost in transients.** The traps had a time scheme of their own, so the currents of a diode with traps missed each
  other by 0.09 to 0.3 %. They now use the scheme and the steps of the solver: 5e-9 to 3e-8.
- **Steps follow the traps.** The error control ignored them. With the default steps, rates are now right within 0.4 % at first and
  3.4 % in the tail; with `TStepMax` at 2 % of the trap time, within 0.6 %.
- **Band-gap narrowing and temperature** were missing when the occupancy was stored after a solve.
- New fields in `.vtu` files: `trapped_charge[cm-3]` and `interface_trapped_charge[cm-2]`.

| Check | Expected | Simulated |
|---|---|---|
| Charge of a level at 0 V and at 0.5 V forward, three kinds of trap | Fermi, Shockley-Read-Hall | within 1.2e-3 of the density |
| Rate of emptying / filling over `c_n (n + n1) + c_p (p + p1)` | 1 | 1.0000 / 0.995 to 0.999 |
| Trapped charge after 28 cut steps against none | equal | 4e-4 of the density |
| Derivatives in a transient, DDML1, DDML2 and EBML3 | finite differences | within 1e-6 |
| Current at 0 V | 0 | 3e-18 A at most |

`trap` cards of a device file give single levels or exponential tails from a band edge (12 levels). Coupling of `tat=hurkx` to these
traps, optional in the plan, was not done: tunneling uses its own midgap traps.

The cross sections belong to a thermal velocity of 1e7 cm/s (300 K) for both carriers. Published ones often use 2.3e7 (electrons) and
1.65e7 cm/s (holes): multiply them by 2.3 and 1.65. `trap` and `dit=` traps do not scatter carriers: `nint=` is fitted with them present.

**Corrected 2027-01-01:** the energy that a captured carrier gives to the crystal had the sign of kT ln(Nc/Nv)/2 wrong in every solver
(in `DDML2` also its size). DC heat does not change, because both captures happen equally often; transients with self-heating do.
The AC solver took interface traps for bulk traps in the heat.

## Hysteresis

The gate goes up and down at each rate, from a steady state. The window is the difference of the two thresholds at a constant
current, from half the difference of drain and source current, in which most of the charging current of the gate cancels.

0.5 µm NMOS, 5 nm oxide, 5e11 cm⁻² acceptors 0.2 eV above midgap with a cross section of 1e-20 cm² (full window q N/C = 116.0 mV):

| Rate (V/s) | 1e-2 | 1e5 | 1e7 | 1e8 |
|---|---|---|---|---|
| Window (mV) | 0.14 | 115.4 | 98.8 | 24.6 |

- **Start well below VT.** From -0.2 V, 0.28 V below VT, 11 % of the traps were full from the start and the window was 102 mV.
- **Very fast gates show a window without any trap:** 3.4 mV at 1e8 V/s and 32 mV at 1e9 V/s, because the two halves of the charging
  current differ a little. When the gate current exceeds the criterion, the result says so and leaves that rate out of `window_mV`.

## The AGING card

`AGING Type=Stress` keeps, for every node of the silicon/insulator interfaces that age, the field of the oxide and the hot carriers that
arrive. `AGING Type=Damage` puts fixed charge and interface traps there, in place of earlier damage:

    dNf  = Nf E^Nf.Power                          E in MV/cm, only where the field pulls holes to the surface
    dNit = Nit E^Nit.Power (1 nm/t)^Nit.Tox       the same E; t: thickness of the insulator
           + min(HC.Max, HC.Rate K^HC.Power)      K: hot carriers that arrive, in A/cm

    K = sum over the silicon elements of  J A exp(-HC.Energy/(HC.LambdaN F)) exp(-distance/HC.Reach)/HC.Reach

J is the current density, A the area and F the force on the quasi-Fermi level, as for impact ionization. Electrons (`HC.LambdaN`) and holes
(`HC.LambdaP`) are separate sources and both count. Time and temperature are in the prefactors, which `workbench/reliability.py`
computes. `HC.Peak=` in place of `HC.Rate=` scales the damage so that its largest density has this value.

- **Which interfaces age:** all those of a semiconductor that has a gate, also below spacers of nitride or any other insulator. Without a
  gate that Genius can see through a single insulator (SiO2/HfO2), all those of the silicon: there only hot carriers make damage, and a
  warning says so.
- **Oxide field:** from the nearest gate within 200 nm in 2D (up to 2026-12-31: 30 nm), at most 1.5 times as far as the nearest gate of
  the device, or 30 nm.
- **A gate behind a second insulator (SiO2/HfO2)** gives no oxide field: the field of the SiO2 is unknown, also beside the gate, where
  a path through SiO2 alone leads to its corner. Genius warns, and `test bti` and `test tddb` answer `no_oxide_field`. Up to 2026-12-31 they gave a
  false field from that path (5.7 MV/cm at -3 V in the test).
- **New traps start in the steady state** of the solution they were made in. Before, a transient right after the damage began with
  neutral traps, and the current was 4.8 times too high for the first nanoseconds.

A fixed charge of 1.34e11 cm⁻² shifts VT by -30.93 mV (q N/C: -31.09 mV); the time power and activation energy of the law come back as
0.141 and 0.151 eV (0.14 and 0.15); two processes give the same shift; removing the damage restores the curve exactly.

Limits: rates of the fresh device; no recovery after the stress; no model for positive bias stress; **damage lowers the mobility only
with IALM** (below); the oxide field needs one insulator between gate and silicon; no hot carriers in 3D (`HC.Rate` stops with an error).

## Negative bias stress (`test bti`)

The form is that of Ogawa and Shiono (1995): `dNf = 1.35e11 E^1.5 t^0.14 exp(-0.15 eV/kT)`, `dNit = 2.2e12 E^1.5 t^0.25
exp(-0.20 eV/kT)/t_ox`. Both prefactors were fitted to six sets (2.2 to 2.7 nm oxide, 100 to 140 °C) in fig. 3.6 of [Ji's
thesis](https://researchonline.ljmu.ac.uk/id/eprint/5975/1/518399.pdf). Predicted over measured:

| Sets | Ratio |
|---|---|
| 100 °C, 8.4 MV/cm | about 0.5 |
| 140 °C, 7.5 MV/cm | 1.3 to 3.8 |
| 140 °C, 9.1 MV/cm | 1.1 to 1.7 |

Laboratories differ by more than the temperature effect: a free fit reaches a factor 1.18 only with a *negative* activation energy. The
measured time powers run from 0.16 to 0.35. Fast pulse data at room temperature were left out of the fit: they include charge that
recovers within microseconds, which this model does not have.

## Hot carriers (`test hci`)

Measured devices: [Aminzadeh, Oregon State 1993](https://ir.library.oregonstate.edu/downloads/6q182n489), NMOS with lightly doped drains,
15 nm oxide, drawn length 0.7 and 0.8 µm (Technology I) and 8 nm oxide, 0.7 µm (Technology II), 20,000 s of stress.

**The law.** Every element of the silicon sends `J exp(-3.7 eV/(l F))` hot carriers on their way (J: current density, F: force on the
quasi-Fermi level, as for impact ionization); `exp(-distance/r)/r` of them reach a point of the interface. With their sum K in A/cm:

    dNit = 3.8e13 cm^-2 (K t)^0.22,    l = 4.6 nm,    r = 9 nm          (2026-12-31: 7.6e12, 6.8 nm, 12 nm)

**The transistor:** 1e17 cm⁻³ in the channel (VT 0.52 V, measured 0.53); extensions of 1.5e18 cm⁻³ that reach 0.20 µm below the gate. The
thesis gives a drawn length of 0.7 µm and an effective one of 0.35 to 0.45 µm; here it is 0.30 µm. Traps in the channel cost far more current than
those in the extension, so this overlap matters more than any constant of the law.

**Substrate current.** Ionization coefficients of the silicon surface (Slotboom 1987: 2.45e6 cm⁻¹, 1.92e6 V/cm) fit better than those of the
bulk on both technologies. Simulated over measured:

| Transistor | Level | Scatter factor | Growth from 5.5 to 7.5 V, VG 1.5 V |
|---|---|---|---|
| First version (1e18, 0.15 µm, bulk coefficients), 0.7 µm | 1.38 | 1.54 | 3.0 (measured 7.2) |
| Now, 0.7 µm | 0.96 | 1.25 | 5.0 |
| Now, 0.8 µm | 0.98 | 1.23 | 5.1 (measured 7.1) |
| 8 nm oxide (2e17 in the channel, 2.8e18, 0.20 µm), VD 5 V, VG 0.8 to 4 V | 0.97 | 1.14 (first version 1.22) | |

Some twenty shapes of the extension were tried. Only extensions so weak that the current is 2 to 7 times too small grow faster (5.1 to 6.5);
with the right current the growth is 4.0 to 5.0. So the doping profile explains a part of the missing growth, not all of it. The rest needs carriers that heat
up over a distance, which this law does not have.

**Where the constants come from:**

| Constant | From |
|---|---|
| Prefactor, mean free path 4.6 nm | loss of current of the 0.7 µm device after the 10 stresses below. rms factor at 3.6, 4.1, 4.6, 5.7 nm: 1.20, 1.17, 1.16, 1.19 (at a reach of 12 nm) |
| Time power 0.22 | 15 points from 30 to 20,000 s at VG = 1.5 V; at 2 V 0.22, at 3 V 0.18 |
| Reach 9 nm | shift of VT after 7.5 V: simulated 15 to 18 mV, measured 14; with 12 nm 26 mV |
| 3.7 eV | literature. Only energy over path counts |

The path is an effective one. Surface ionization corresponds to 6.8 nm; the shorter path makes up for the field that grows too slowly.

**Loss of saturation current at VD = VG = 5.5 V, 0.7 µm** after 20,000 s (simulated / measured in %, **fitted**):

| Stress VD (V) | VG 1 V | 1.5 V | 2 V | 3 V |
|---|---|---|---|---|
| 5.5 | | 0.66 / 0.63 | | |
| 6 | | 0.91 / 0.92 | | 0.72 / 0.77 |
| 6.5 | | 1.18 / 1.02 | | |
| 7 | 1.25 / 1.43 | 1.47 / 1.72 | 1.55 / 1.54 | 1.44 / 1.08 |
| 7.5 | | 1.78 / 2.27 | | 1.87 / 1.40 |

**Blind:** compared after the constants were chosen. All fresh transistors were matched to VT and substrate current only.

| Device | Stress | Simulated / measured loss |
|---|---|---|
| 0.8 µm, Technology I | VG 1.5 V, VD 5.5, 6, 7, 7.5 V | 1.12, 1.17, 1.05, 0.91 (first version: 1.66, 1.54, 1.15, 0.93) |
| | VG 3 V, VD 6, 7.5 V | 0.98, 1.53 (1.36, 1.49) |
| 8 nm oxide, Technology II | VD 5 V, VG 1, 1.5, 2, 2.5, 3 V | 2.1, 1.8, 2.4, 2.5, 3.4 (2.3, 2.0, 3.0, 3.3, 4.9) |

The blind results improved with every step to a shorter path, as the fitted ones did. The 8 nm oxide still gets worse with the gate voltage:
the law has no barrier that depends on the field across the oxide.

**A third technology, blind.** [Simon Fraser University 1996](https://summit.sfu.ca/_flysystem/fedora/sfu_migrate/6998/b18000745.pdf): 0.8 µm, 17.5 nm oxide, stress at
6 V and the largest substrate current (here VG = 2.5 V), 100 to 100,000 s. The transistor comes from SUPREM with the published extension (phosphorus
2e13 cm⁻², 40 keV, 70 minutes at 900 °C, 0.2 µm spacers); the channel doping is fitted to VT, the source and drain implants are assumed. Measured values
were read from figures 5.7 and 5.10, whose scale is logarithmic (about ±10 %).

| Time (s) | Linear current, VG 2 V (%) | VG 5 V (%) | Shift of VG in saturation (mV) |
|---|---|---|---|
| 1e2 | 1.6 / 1.1 | 0.9 / 1.9 | 17 / 0 |
| 1e3 | 2.9 / 6.1 | 1.5 / 4.8 | 28 / 55 |
| 1e4 | 5.3 / 15.5 | 2.6 / 12.5 | 47 / 125 |
| 1e5 | 10.7 / 22 | 4.7 / 12.8 | 84 / 235 |

Simulated / measured. The damage there grows faster with time, about t^0.4 between 100 and 10,000 s. The first version of the law was a
little closer here (12.3 % at 1e5 s), because its path is longer.

**Density along the channel** after 6 V, VG = 1.5 V (1e10 cm⁻²; measured less the 1.5e10 of the source side; not fitted):

| Distance from the drain junction (nm) | 220 | 197 | 170 | 145 | 115 | 83 | 45 |
|---|---|---|---|---|---|---|---|
| Measured | 6.2 | 2.1 | 4.3 | 3.8 | 4.2 | 5.8 | 16.1 |
| Simulated | 0.3 | 0.6 | 1.1 | 1.9 | 3.8 | 8.0 | 18.7 |

The largest density, 9e11 cm⁻², is 65 nm beyond the junction, where charge pumping does not measure.

**Doubts about the measured densities.** The thesis contradicts itself: the 1 V curve of fig. 4-9 (6 V) and fig. 3-10 (7 V) are the same
data; the mean density is 4.5e10 cm⁻² after 7 V (fig. 4-7) but 1.3e11 after 6.5 V (fig. 4-8); the pumping current of fig. 3-8 gives 1.3e12.
The shift of VT and the change of the swing (97 to 100 mV/decade) support the low values. The law therefore rests on the loss of current
and the shift of VT, and the densities are only a check.

**What to expect.** The test reports

- the place and density of the damage, and the losses of current: good to a factor of about 1.5 on the technology of the law, and 2 to 3
  times too large or too small on two others;
- `life_ratio`: time to the same loss of saturation current at the supply over that under stress. It compares two runs with real damage,
  not the largest numbers of hot carriers: those lie in the drain extension, where traps cost little current. For a 0.4 µm transistor from
  SUPREM the two differ by a factor of 3 (75 against 26 times for 5 to 3.3 V, first constants). Give `vgs.supply=`, the worst gate voltage at the
  supply; without it the supply is taken at `vgs.stress`. Between 7.5 and 5.5 V the ratio is about 4 times too small (first version: 20),
  so the real life is longer;
- with a supply below 3.7 V, a warning: one pass through the drain cannot give a carrier the 3.7 eV of this law. Real devices reach
  that energy in other ways and live shorter;
- a warning when the traps reach `max=` (1e13 cm⁻²): the law was fitted to less than 1e12, so the losses after that time are no prediction;
- `lifetime_s` only with `measured=` (loss in %) and `measured.time=` from your transistor at these stress voltages.

**Your own constants:** `rate=`, `power=`, `lambda=`, `reach=`, `energy=` and `max=` on `test hci`. Steps:
[device-simulation.md](../../docs/device-simulation.md#calibrating-hot-carrier-ageing).

Trapped electrons, which dominate the measured loss above VG = 4.5 V, and the effect of temperature are not modelled.

**PMOS:** the law is that of an NMOS, and there is no measurement of a PMOS behind it. Holes get a shorter free path (0.605 times, the
ratio of Genius' two values for impact ionization), and the test gives no `life_ratio` and no life, because both depend exponentially on
that path.

## Mobility lost to new interface traps

After `AGING Type=Damage`, every silicon node near the interface takes the damage of its nearest point, and IALM adds
`AGED.N` (electrons) or `AGED.P` (holes) times that density to its scattering charge `NINT`. Without ageing nothing changes. The other
mobility models do not have it: there, new traps only add charge.

- **Fixed charge scatters like charged traps.** Under a conducting channel about 0.44 of the traps are charged, so 1 cm⁻² of fixed charge counts as
  1/0.44 traps. This share is calculated from the occupancy, not measured; up to 2026-12-31 fixed charge did not scatter at all.
- **`ACC.COUL` weighs only `NINT`**, no longer the damage: it is a correction of the fresh oxide in accumulation.
- **The occupancy is not followed** from bias to bias: between threshold and strong inversion the share of charged traps goes from 0.38 to 0.5,
  a change of 10 to 15 % of the small scattering part.

`AGED.N` = 0.04 is **fitted** to [Matsuoka et al. 1995](https://ir.library.osaka-u.ac.jp/repo/ouka/all/51664/jap_78_5_3252.pdf): NMOS, 2 µm,
7.7 nm oxide, uniform traps from a current through the oxide. Simulated and measured curves were evaluated with the same formulas.
Change of 1/µ per trap, in 1e-15 V·s:

| Electrons in the channel (1e12 cm⁻²) | 1.1 | 2.2 | 3.3 | 4.4 | 5.5 | 6.6 |
|---|---|---|---|---|---|---|
| Measured, stress from the gate | 1.6 | 1.22 | 1.00 | 0.86 | 0.79 | 0.74 |
| Simulated, 0.04 | 1.89 | 1.25 | 0.99 | 0.86 | 0.78 | 0.76 |
| Simulated, 0 (charge only) | 1.49 | 0.84 | 0.59 | 0.48 | 0.42 | 0.41 |
| Measured, stress from the channel | 1.19 | 0.92 | 0.70 | 0.57 | 0.50 | 0.45 |

Half or more of the measured change is not scattering: the traps go on filling above threshold, and the formula counts that as lost
mobility. Stress from the channel fits better with 0.01. The table is for 1e11 traps per cm² of the whole gap; with
4e11 the simulated values are 8 to 14 % too high, and 36 % at the lowest carrier density. Limits: one transistor at room temperature, and no data for holes (`AGED.P` is
the same share; no published value was found).

## Life of the gate oxide (`test tddb`)

Genius gives the field at every node of the interface for each stress voltage. The weakest node breaks first (Weibull), so areas and
uneven fields are included: `t63 = [sum (A_i/A0) t63_i^-slope]^(-1/slope)`. Medians for 1e-3 cm² (E in MV/cm, kT in eV):

    E model     ln t50 = -9.356 + (1.7901 - 0.1225 E)/kT
    1/E model   ln t50 = -11.299 + (247.2/E)(1 + 0.0237/kB (1/T - 1/300 K))

| Comparison | E model | 1/E model |
|---|---|---|
| **Fit**: [Suehle, NIST 2001](https://zenodo.org/records/1266252/files/article.pdf), 22 nm oxide, 125 to 400 °C, rms factor | 1.76 | 2.16 |
| **Blind**: [Sandia 1993](https://www.osti.gov/biblio/10122461), 25 to 200 °C, mean of predicted over measured life | 0.17 | 0.24 |
| the same, scatter around that mean | factor 3.0 | factor 9.7 |
| Activation energy at 8 and 11 MV/cm (Sandia: 0.94 and 0.27 eV) | 0.81, 0.44 eV | |

- The NIST paper does not give the area. 1e-3 cm² is assumed, close to Sandia's 1.07e-3 cm².
- The two models part at low field. For a 10 nm oxide, 0.1 cm², 125 °C and 100 ppm, 10 years allow 4.7 V (E) or 5.6 V (1/E).
- The Weibull slope is an input (default 2). It sets the step from 63 % to 100 ppm: a factor of 100 with slope 2, 10,000 with slope 1.
- Below about 5 nm life follows the gate voltage and these laws do not hold. The result says so.

## On transistors from SUPREM

All four tests run on transistors simulated from their process: 0.4 µm polysilicon gate on 10 nm oxide, nitride spacers, lightly doped drains, silicide,
`regrid device`, exported as by Wafer Fab (`test_processed`). This checks that the tests work there, not that the numbers are right.

| Test | Result | Expected |
|---|---|---|
| `hysteresis`, 2e11 cm⁻² acceptors | window 92.2 mV at 1e5 V/s, -0.2 mV at 1e-2 V/s | q N/C = 92.8 mV, 0 |
| `hci`, 5 V | most hot carriers arrive at the edge of the gate, 4 nm below it | |
| `bti`, -6 V | 5.9 MV/cm, VT -69 mV after 10 years | |
| `tddb`, 11 V | 10.9 MV/cm through 10.0 nm | |

The hot-carrier law predicts a loss of 88 % in 10 years at 5 V for this transistor. That is far outside its range, and the result says so.

## Not done

- No positive bias stress, no recovery, no mobility loss outside IALM, no trapped electrons in the oxide, no 3D.
- No hot carriers that heat up over a distance, and no barrier that depends on the oxide field. The growth with the drain voltage and the
  errors on other technologies point to both.
- Hysteresis has no measured counterpart here.
