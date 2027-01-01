# Traps, hysteresis and ageing in Genius (2026-12-31)

New in Genius: one trap model for all semiconductors, accurate in time, and the card `AGING`. New in Wafer Fab: `trap` cards and
the tests `hysteresis`, `bti`, `hci` and `tddb`. 2D only. Test: `suprem4/tests/test_genius_traps_reliability.py` (about 4 minutes).

## What to rely on

| Result | Status |
|---|---|
| Charge, filling and emptying of traps; VT shift of a given damage | agrees with theory (below) |
| Hysteresis window against the rate of the gate voltage | agrees with theory; not compared with a measurement |
| `bti`: VT shift of a PMOS under negative bias | law **fitted** to six published sets; rms factor 1.8, single sets up to 3.8 |
| `hci`: where the damage forms, growth with the drain voltage | growth 3.0 from 5.5 to 7.5 V, measured 3.5 and 3.7 (**blind**) |
| `hci`: loss of current | **about 40 to 90 times too small**. Not usable; the test gives a life only from a measured loss |
| Mobility lost to new interface traps (IALM) | **fitted** to one NMOS, within 3 % at five carrier densities; small in the hot-carrier test |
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

Measured device: [Aminzadeh, Oregon State 1993](https://ir.library.oregonstate.edu/downloads/6q182n489), NMOS with lightly doped drains,
15 nm oxide, drawn length 0.7 and 0.8 µm, 20,000 s. The doping is not published, so mine is a guess (2e18 cm⁻³ drain extension).

- **Fitted:** the prefactor, to 1.76e11 cm⁻² at VD = 6 V and VG = 1.5 V, and the time power 0.26, to the loss of current.
- **Taken from literature:** threshold 3.7 eV, mean free path 10.6 nm (1.3 eV over the 1.23e6 V/cm of impact ionization).

Blind comparison, damage relative to VG = 1.5 V at VD = 6 V. With other guesses of the doping the agreement is worse:

| VG (V) | 1 | 1.5 | 2 | 3 | 5 | 6 |
|---|---|---|---|---|---|---|
| Measured | 0.93 | 1 | 0.96 | 0.72 | 0.41 | 0.31 |
| Simulated | 0.93 | 1 | 0.96 | 0.75 | 0.27 | 0.16 |

Blind comparison with the drain voltage: from 5.5 to 7.5 V the loss of current grew 3.5 times (0.8 µm) and 3.7 times (0.7 µm); the
simulated damage grows 3.0 times. In life that is a factor of 2, to the safe side when going down from stress to supply.

**The loss of current itself fails:**

| Saturation current at VD = VG = 5.5 V after 20,000 s, VG = 1.5 V | Measured | Default mobility | IALM, traps add charge only | IALM, traps also scatter |
|---|---|---|---|---|
| stress at VD = 6.5 V | -1.0 % | -0.017 % | -0.0269 % | -0.0270 % |
| stress at VD = 7.5 V | -2.3 to -2.7 % | -0.029 % | -0.0466 % | -0.0468 % |

**The mobility is not the reason.** An earlier version of this report said so; the last two columns show it was wrong (next section).
The place of the damage is the likely one. The simulated traps sit within 0.1 µm of the drain, where the saturated channel hardly feels
them; the measured ones reach 0.2 µm into the channel. Check, with the same density along the whole gate and the same transistor:

| Traps along the whole gate (cm⁻²) | Charge only | Charge and scattering |
|---|---|---|
| 1.6e11 (measured peak at VD = 6 V: 1.76e11) | -1.4 % | -1.5 % |
| 1e12 | -8.5 % | -9.5 % |

So traps of the measured density are enough for a loss of 1 % if they reach far enough. This is an upper bound, not a simulation of the
experiment: the real profile falls off from the drain. What is missing is a law that puts damage further into the channel. Also open: the
fitted density is that of the last point the measurement could reach, with more damage expected over the drain extension. The test reports

- the place and density of the damage, and the losses as a **lower bound** (with source and drain exchanged the loss is 5 (IALM) to
  12 times larger, as it should be);
- `life_ratio`: life at the supply over life at the stress voltage, from the simulated rates;
- with a supply below 3.7 V, a warning: one pass through the drain cannot give a carrier the 3.7 eV of this law, so `life_ratio`
  grows without bound (1e11 from 2.5 to 1.2 V). Real devices reach that energy in other ways and live shorter;
- `lifetime_s` only with `measured=` (loss in %) and `measured.time=` from your transistor at these stress voltages.

Trapped electrons, which dominate the measured loss above VG = 4.5 V, and the effect of temperature are not modelled.

**PMOS:** the law is that of an NMOS, and there is no measurement of a PMOS behind it. The holes get a shorter free path (0.605 times, the
ratio of Genius' two values for impact ionization), and the test gives no `life_ratio` and no life: the two free paths differ by a factor of
2000 in `life_ratio` from 0.3 to 0.15 MV/cm.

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
