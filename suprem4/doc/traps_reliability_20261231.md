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
| `hci`: loss of current | **60 to 90 times too small**. Not usable; the test gives a life only from a measured loss |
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

Limits: rates of the fresh device; no recovery after the stress; no model for positive bias stress; **damage does not lower the
mobility**; one insulator between gate and silicon.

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

| Saturation current at VD = VG = 5.5 V after 20,000 s, VG = 1.5 V | Measured | Simulated |
|---|---|---|
| stress at VD = 6.5 V | -1.0 % | -0.017 % |
| stress at VD = 7.5 V | -2.3 to -2.7 % | -0.029 % |

Reasons: traps here only add charge, while real ones also scatter; the measured damage reaches 0.2 µm into the channel, the simulated
one less than 0.1 µm; and the fitted density is that of the last point the measurement could reach, with more damage expected over
the drain extension. A larger prefactor cannot repair this. So the test reports

- the place and density of the damage, and the losses as a **lower bound** (with source and drain exchanged the loss is about 12 times
  larger, as it should be);
- `life_ratio`: life at the supply over life at the stress voltage, from the simulated rates;
- with a supply below 3.7 V, a warning: one pass through the drain cannot give a carrier the 3.7 eV of this law, so `life_ratio`
  grows without bound (1e11 from 2.5 to 1.2 V). Real devices reach that energy in other ways and live shorter;
- `lifetime_s` only with `measured=` (loss in %) and `measured.time=` from your transistor at these stress voltages.

Trapped electrons, which dominate the measured loss above VG = 4.5 V, and the effect of temperature are not modelled.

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

- No positive bias stress, no recovery, no mobility loss, no trapped electrons in the oxide, no 3D.
- None of the four tests has been run against a transistor that was also simulated from its process.
- Hysteresis has no measured counterpart here.
