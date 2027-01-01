# Traps, hysteresis and ageing in Genius (2026-12-31)

New in Genius: one trap model for all semiconductors, accurate in time, and the card `AGING`. New in Wafer Fab: `trap` cards and
the tests `hysteresis`, `bti`, `hci` and `tddb`. 2D only. Test: `suprem4/tests/test_genius_traps_reliability.py`
(`bti` and `hci` take about 3 minutes each, the other parts 2).

## What to rely on

| Result | Status |
|---|---|
| Charge, filling and emptying of traps; VT shift of a given damage | agrees with theory (below) |
| Hysteresis window against the rate of the gate voltage | agrees with theory; not compared with a measurement |
| `bti`: VT shift of a PMOS under negative bias | law **fitted** to six published sets; rms factor 1.8, single sets up to 3.8 |
| `hci`: loss of current of the transistor behind the law | prefactor **fitted**; 10 stresses with VG up to 3 V, rms factor 1.23 |
| `hci`: the same technology, 0.8 in place of 0.7 µm | **blind**: 1.3 times too much, rms factor 1.42 |
| `hci`: another technology, 8 nm oxide | **blind**: 2 to 5 times too much |
| `hci`: growth of the loss from 5.5 to 7.5 V | too weak: 1.9 times, measured 3.6. Lives at a lower voltage come out too short |
| Mobility lost to new interface traps (IALM) | **fitted** to one NMOS, within 3 % at five carrier densities; 6 % of the loss in the hot-carrier test (1.44 % with it, 1.36 % without) |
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

`AGING Type=Stress` keeps, for every node of an interface with a gate within 30 nm, the field of the oxide, the carriers, and the
field that heats them. `AGING Type=Damage` puts fixed charge and interface traps there, in place of earlier damage:

    dNf  = Nf E^Nf.Power                          E in MV/cm, only where the field pulls holes to the surface
    dNit = Nit E^Nit.Power (1 nm/t)^Nit.Tox + min(HC.Max, HC.Rate [I/W exp(-HC.Energy/(HC.Lambda F))]^HC.Power)

Time and temperature are in the prefactors, which `workbench/reliability.py` computes. The heating field F is the mean of the
quasi-Fermi force behind the carrier over 65 nm along the silicon surface, whatever insulators cover it. With the local force the
damage sat on a single mesh node; the mean changes by 10 % between 5 and 1 nm spacing. An earlier version stopped at the edge between
gate oxide and spacer and lost the damage beyond it.

A fixed charge of 1.34e11 cm⁻² shifts VT by -30.93 mV (q N/C: -31.09 mV); the time power and activation energy of the law come back as
0.141 and 0.151 eV (0.14 and 0.15); two processes give the same shift; removing the damage restores the curve exactly.

Limits: rates of the fresh device; no recovery after the stress; no model for positive bias stress; **damage lowers the mobility only
with IALM** (below); one insulator between gate and silicon.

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

    dNit = 7.6e12 cm^-2 (K t)^0.22,    l = 6.8 nm,    r = 12 nm

**What was wrong before** (first version of this report, loss of current 40 to 90 times too small):

- *The carriers were heated only along the interface.* With the gate well below the drain the current leaves the surface before it is
  hot: along the interface the heating field grows only from 0.116 to 0.129 MV/cm between 5.5 and 7.5 V. The hot place is 50 nm deep.
- *The transistor was wrong.* It had 14 nm of gate over the drain extension. The thesis gives a drawn length of 0.7 µm and an effective
  one of 0.35 to 0.45 µm, so about 150 nm. Traps in the channel cost 0.3 % of the saturation current per 1e12 cm⁻² and 10 nm, those in
  the extension 0.01 %.
- *The damage stopped at the drain.* 45 nm inside the channel there were 1e4 cm⁻² where 1.6e11 were measured.

**The transistor now:** 9e16 cm⁻³ in the channel, from VT (0.54 V, measured 0.53); 1e18 cm⁻³ in the extensions, from the substrate
current: 50 values at 5.5 to 7.5 V and both lengths, scatter factor 1.4, single ones 0.36 to 1.56 times the measurement. At VG = 1.5 V
and 0.7 µm it goes from 1.08 times at 5.5 V to 0.53 times at 7.5 V, so it too grows too slowly with the drain voltage.

**Where the constants come from:**

| Constant | From |
|---|---|
| Prefactor | loss of current of the 0.7 µm device at VG = 1.5 V and five drain voltages |
| Time power 0.22 | 15 points from 30 to 20,000 s at VG = 1.5 V; at 2 V 0.22, at 3 V 0.18 |
| Reach 12 nm | shift of VT after 7.5 V: simulated 14.0 mV, measured 14 |
| 3.7 eV | literature |
| Mean free path 6.8 nm | the substrate currents, not the damage: scatter factor 1.39, against 1.98 with the 10.6 nm of bulk silicon. Their best value is 5.7 nm. 6.8 nm was chosen as a published value for the silicon surface that could not be confirmed |

**Loss of saturation current at VD = VG = 5.5 V, 0.7 µm** (simulated over measured in %; fitted only at VG = 1.5 V, but all of them were seen
while the form of the law was chosen):

| Stress VD (V) | VG 1 V | 1.5 V | 2 V | 3 V | 4.5 V |
|---|---|---|---|---|---|
| 5.5 | | 0.87 / 0.63 | | | |
| 6 | | 1.06 / 0.92 | | 0.87 / 0.77 | |
| 6.5 | | 1.25 / 1.02 | | | |
| 7 | 1.20 / 1.43 | 1.44 / 1.72 | 1.50 / 1.54 | 1.36 / 1.08 | 0.98 / 0.93 |
| 7.5 | | 1.63 / 2.27 | | 1.61 / 1.40 | |

**Blind:** the loss of current of these devices was compared only after the constants were chosen (run with l = 6.77 nm, then rounded to 6.8:
1 % more loss). The substrate current of the 0.8 µm device had been used for the extension and the mean free path.

| Device | Stress | Simulated / measured loss |
|---|---|---|
| 0.8 µm, Technology I | VG 1.5 V, VD 5.5, 6, 7, 7.5 V | 1.66, 1.54, 1.15, 0.93 |
| | VG 3 V, VD 6, 7.5 V | 1.36, 1.49 |
| 8 nm oxide, Technology II (extension 2e18 cm⁻³ from its substrate current, matched within 1.22 times at VG 1 to 4 V) | VD 5 V, VG 1, 1.5, 2, 2.5, 3 V | 2.3, 2.0, 3.0, 3.3, 4.9 |

**Density along the channel** after 6 V, VG = 1.5 V (1e10 cm⁻²; measured less the 1.5e10 of the source side):

| Distance from the drain junction (nm) | 220 | 197 | 170 | 145 | 115 | 83 | 45 |
|---|---|---|---|---|---|---|---|
| Measured | 6.2 | 2.1 | 4.3 | 3.8 | 4.2 | 5.8 | 16.1 |
| Simulated | 1.2 | 1.8 | 2.9 | 4.5 | 7.6 | 13.3 | 25.5 |

The largest density, 9e11 cm⁻², is 65 nm beyond the junction, where charge pumping does not measure.

**Doubts about the measured densities.** The thesis contradicts itself: the 1 V curve of fig. 4-9 (6 V) and fig. 3-10 (7 V) are the same
data; the mean density is 4.5e10 cm⁻² after 7 V (fig. 4-7) but 1.3e11 after 6.5 V (fig. 4-8); the pumping current of fig. 3-8 gives 1.3e12.
The shift of VT and the change of the swing (97 to 100 mV/decade) support the low values. The law therefore rests on the loss of current
and the shift of VT, and the densities are only a check.

**What to expect.** The mesh hardly matters (1.416 % with 5 nm at the drain, 1.415 % with 2.5 nm, 1.455 % with 10 nm). The test reports

- the place and density of the damage, and the losses of current: good to a factor of about 1.7 on the technology of the law, and 2 to 5
  times too large on the other one;
- `life_ratio`: life at the supply over life at the stress voltage. The loss grows too slowly with the drain voltage, and life goes
  with its power 1/0.22 = 4.5: between 7.5 and 5.5 V the ratio is about 20 times too small, so the real life is longer;
- with a supply below 3.7 V, a warning: one pass through the drain cannot give a carrier the 3.7 eV of this law. Real devices reach
  that energy in other ways and live shorter;
- `lifetime_s` only with `measured=` (loss in %) and `measured.time=` from your transistor at these stress voltages.

Trapped electrons, which dominate the measured loss above VG = 4.5 V, and the effect of temperature are not modelled.

**PMOS:** the law is that of an NMOS, and there is no measurement of a PMOS behind it. The holes get a shorter free path (0.605 times, the
ratio of Genius' two values for impact ionization), and the test gives no `life_ratio` and no life, because both depend exponentially on
that path.

## Mobility lost to new interface traps

After `AGING Type=Damage`, every silicon node near the gate takes the trap density of the nearest point of the interface, and IALM adds
`AGED.N` (electrons) or `AGED.P` (holes) times that density to its scattering charge `NINT`. Without ageing nothing changes. The other
mobility models do not have it: there, new traps only add charge.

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
the same share, unchecked).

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

## Not done

- No positive bias stress, no recovery, no mobility loss outside IALM, no trapped electrons in the oxide, no 3D.
- None of the four tests has been run against a transistor that was also simulated from its process.
- Hysteresis has no measured counterpart here.
