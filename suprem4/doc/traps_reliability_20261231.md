# Traps, hysteresis and ageing in Genius (2026-12-31, hot-carrier law refitted and audit corrections 2027-01-01)

New in Genius: one trap model for all semiconductors, accurate in time, and the card `AGING`. New in Wafer Fab: `trap` cards and
the tests `hysteresis`, `bti`, `hci` and `tddb`. 2D only. Test: `suprem4/tests/test_genius_traps_reliability.py`
(`bti`, `hci` and the transistors from SUPREM take about 3 minutes each, the other parts 2).

## What to rely on

| Result | Status |
|---|---|
| Charge, filling and emptying of traps; VT shift of a given damage | agrees with theory (below) |
| Hysteresis window against the rate of the gate voltage | agrees with theory; not compared with a measurement |
| `bti`: VT shift of a PMOS under negative bias | law **fitted** to six published sets; rms factor 1.8, single sets up to 3.8 |
| `hci`: loss of current of the transistor behind the law | prefactor, mean free path and reach **fitted**; 10 stresses with VG up to 3 V, rms factor 1.19 (single stresses 0.83 to 1.40) |
| `hci`: the same technology, 0.8 in place of 0.7 µm | **blind**: right on average, rms factor 1.22 |
| `hci`: another technology, 8 nm oxide | constants **blind**: 1.0 to 1.9 times too much (1.8 to 3.4 before the heating distance). The heating distance was added knowing this result |
| `hci`: a third technology, 17.5 nm oxide, 0.8 µm | **blind**: 0.2 to 0.4 of the measured loss after 1000 s and more, worse than before (0.3 to 0.5) |
| `hci`: growth of the loss from 5.5 to 7.5 V | 3.6 times as measured, **fitted**: it sets the mean free path. Without the heating distance 2.7 |
| Mobility lost to new interface traps (IALM) | **fitted** to one NMOS, within 3 % at five carrier densities; 6 % of the loss in the hot-carrier test (measured with the law of the first fit). Holes: no measured value |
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

**Corrected after the audit of 2027-01-01:**

- **Interface traps in `EBML3`** put the capture of electrons into the energy of the holes and the other way round, and several derivatives were
  missing. Largest error of a matrix entry on a capacitor at 700 K: 99 % with all temperatures, 10 % in a transient with the hole temperature, now 2.5e-5;
  the solve takes 53 matrices in place of 145. `EB.Level=Te` with interface traps crashed.
- **Degeneracy.** `gn` and `gp` are one quantity (gp = 1/gn). Taken apart, a level had no equilibrium: 2.2e-15 A at 0 V with `gn=2`, now 7e-19 A. A card with both,
  gn·gp not 1, is refused.
- **A second trap card** (for instance one that only prints) doubled the charge of the traps of ageing.
- **The gap and the band densities** of the trap levels are those of the local lattice temperature in every solver, and strain is in the quasi-Fermi levels that
  `DDML2` and `EBML3` store.
- **AC:** heat of traps and of recombination at the surface in the equations of the carrier temperatures. It changes no admittance of a transistor by more than 1e-7
  from 1 Hz to 10 GHz.
- **Several processes (not in the audit, found while testing).** Elements below the gate could lose their surface scattering where the mesh is split between processes; the
  search for them is as old as the imported Genius sources. In one NMOS the drain current was 0.4 % too high on three processes and 0.002 % on four, and right on two, which
  depends on where the split falls. One process was always right. Now one to four give the same current to nine digits. 3D devices use the same search; they were not run.

Known limits: one thermal velocity for both carriers; the levels of a band tail are spread over the gap at 300 K, also with `temp=` and `temps=`; a wrong `PMI` card
gives a warning and is left out, as with every material model of Genius.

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

    K = sum over the silicon elements of  J A exp(-HC.Energy/(HC.LambdaN G)) exp(-distance/HC.Reach)/HC.Reach
    dG/ds = (F - G)/HC.Relax               along the way s of the carriers; HC.Relax=0: G = F

J is the current density, A the area, F the force on the quasi-Fermi level, as for impact ionization, and G the field that has heated the carriers.
Electrons (`HC.LambdaN`) and holes (`HC.LambdaP`) are separate sources and both count. `Field=Positive` takes the field that pulls electrons to the surface;
the fixed charge is then negative. Time and temperature are in the prefactors, which `workbench/reliability.py`
computes. `HC.Peak=` in place of `HC.Rate=` scales the damage so that its largest density has this value.

- **Which interfaces age:** all those of a semiconductor that has a gate, also below spacers of nitride or any other insulator. Without a gate all
  those of the silicon: there only hot carriers make damage, and a warning says so.
- **Oxide field:** from Gauss' law for the part of each node's control volume in the insulator that touches the silicon, weighted by $\sum_m \varepsilon_m A_m$ using the Si/insulator face areas (`boundary_face_area`, excluding insulator/insulator sidewalls). So it holds for any stack of insulators, beside the edge of the gate, and symmetrically at $\text{SiO}_2$/$\text{Si}_3\text{N}_4$ spacer triple points (dividing by a single region's $\varepsilon$ inflated the $\text{SiO}_2$-side corner field by 12 % and cut TDDB `t63_E` by 27.5×). Before, it was the voltage over the distance to the gate, which is only right below a flat gate on one insulator:
  SiO2/HfO2 had no result, and nodes beside the gate took the field of its corner. Mid-channel values did not change (3.919 MV/cm at 5 nm, 3.328 at 60 nm).
  6 nm of equivalent oxide as SiO2/HfO2 and as SiO2 alone both give 6.589 MV/cm.
- **"Below gate"** in the damage table marks the nodes whose way to the gate is within 15 degrees of the normal of the interface, up to 2 µm away. Only these
  count for the largest field and for the life of the oxide. The rule adds about a quarter of the oxide thickness at each end of the gate (0.265 to 0.835 µm
  for a gate drawn from 0.28 to 0.82 µm on 60 nm).
- **The tunneling current through a stack** is still not calculated; Genius warns.
- **New traps start in the steady state** of the solution they were made in. Before, a transient right after the damage began with
  neutral traps, and the current was 4.8 times too high for the first nanoseconds.

A fixed charge of 1.34e11 cm⁻² shifts VT by -30.93 mV (q N/C: -31.09 mV); the time power and activation energy of the law come back as
0.141 and 0.151 eV (0.14 and 0.15); two processes give the same shift; removing the damage restores the curve exactly.

Limits: rates of the fresh device; no recovery after the stress, and traps do not reduce the field that makes them; **damage lowers the mobility only
with IALM** (below); no hot carriers in 3D (`HC.Rate` stops with an error).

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

- **Thickness:** the 1/t of the traps was measured from 2.2 to 2.7 nm. Above 5 nm the result says so and gives the `nit=` that keeps the traps of those thin oxides
  (`nit.tox=0`). Two more powers can be given apart for charge and traps: `nf.field=`, `nit.field=`.
- **Positive stress:** no built-in constants, because SiO2 suffers little and other stacks differ. With `nf=` or `nit=` of your process the test runs (default `nit.tox=0`), and the charge is that of
  trapped electrons. 1.40e11 cm⁻² of them shift VT of an NMOS with 5 nm oxide by +32.2 mV (q N/C: +32.4 mV).

## Hot carriers (`test hci`)

Measured devices: [Aminzadeh, Oregon State 1993](https://ir.library.oregonstate.edu/downloads/6q182n489), NMOS with lightly doped drains,
15 nm oxide, drawn length 0.7 and 0.8 µm (Technology I) and 8 nm oxide, 0.7 µm (Technology II), 20,000 s of stress.

**The law.** Every element of the silicon sends `J exp(-3.7 eV/(l F))` hot carriers on their way (J: current density, F: force on the
quasi-Fermi level, as for impact ionization); `exp(-distance/r)/r` of them reach a point of the interface. With their sum K in A/cm:

    dNit = 1.78e14 cm^-2 (K t)^0.22,    l = 4.9 nm,    r = 9 nm,    heating distance 65 nm

(Earlier fits without heating distance: 7.6e12, 6.8 nm, 12 nm on 2026-12-31; 3.8e13, 4.6 nm, 9 nm on the morning of 2027-01-01.)

**The heating distance.** Carriers take up the energy of the field over a distance, and lose it over the same: `dG/ds = (F - G)/65 nm` along their way, and G takes
the place of F in the law. 65 nm is the published value for electrons in silicon (Slotboom et al., IEDM 1991), **not fitted**. A field that peaks over less than that heats
them less than its peak says. This is what the short, steep junction of the 8 nm technology needed: its loss was 2.3 times too large, now 1.3 times. Genius solves the
equation along the slope of the quasi-Fermi level on the mesh of the device (`aging.cc`, `heating_field`), with the same result on one, two and three processes. `relax=0`
gives the old form.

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
with the right current the growth is 4.0 to 5.0. So the doping profile explains a part of the missing growth, not all of it.

**Where the constants come from:**

| Constant | From |
|---|---|
| Prefactor | mean loss of current of the 0.7 µm device after the 10 stresses below |
| Mean free path 4.9 nm | growth of that loss from 5.5 to 7.5 V: 3.6 measured, 3.3 at 5.2 nm, 3.6 at 4.9 nm. The scatter of the 10 stresses does not decide it (rms factor 1.19 for both, and for 4.6 nm without heating distance) |
| Time power 0.22 | 15 points from 30 to 20,000 s at VG = 1.5 V; at 2 V 0.22, at 3 V 0.18 |
| Reach 9 nm | shift of VT after 7.5 V: simulated 13 to 16 mV, measured 14; with 6 nm 2 mV |
| Heating distance 65 nm | literature, electrons |
| 3.7 eV | literature. Only energy over path counts |

The path is still an effective one: surface ionization corresponds to 6.8 nm.

**Loss of saturation current at VD = VG = 5.5 V, 0.7 µm** after 20,000 s (simulated / measured in %, **fitted**):

| Stress VD (V) | VG 1 V | 1.5 V | 2 V | 3 V |
|---|---|---|---|---|
| 5.5 | | 0.54 / 0.63 | | |
| 6 | | 0.82 / 0.92 | | 0.64 / 0.77 |
| 6.5 | | 1.15 / 1.02 | | |
| 7 | 1.37 / 1.43 | 1.53 / 1.72 | 1.57 / 1.54 | 1.44 / 1.08 |
| 7.5 | | 1.95 / 2.27 | | 1.96 / 1.40 |

**Blind:** no constant was fitted to these devices, and all fresh transistors were matched to VT and substrate current only. The *form* of the law was not blind: the heating
distance was added because the 8 nm oxide and the growth asked for it. In brackets: 4.6 nm without heating distance, then the first version.

| Device | Stress | Simulated / measured loss |
|---|---|---|
| 0.8 µm, Technology I | VG 1.5 V, VD 5.5, 6, 7, 7.5 V | 0.90, 1.03, 1.08, 0.99 (1.11, 1.15, 1.03, 0.90; 1.66, 1.54, 1.15, 0.93) |
| | VG 3 V, VD 6, 7.5 V | 0.82, 1.54 (0.96, 1.51; 1.36, 1.49) |
| 8 nm oxide, Technology II | VD 5 V, VG 1, 1.5, 2, 2.5, 3 V | 1.21, 0.97, 1.29, 1.33, 1.90 (2.0, 1.7, 2.4, 2.4, 3.3; 2.3, 2.0, 3.0, 3.3, 4.9) |

**What is left: the loss rises too much with the gate voltage**, on both oxides (from VG 1 to 3 V by 1.4 and 1.6 times).

**Not added, on purpose:**

- *A barrier that the field of the oxide lowers.* It is lowest where the oxide field pulls the carriers in, that is at high gate voltage. It would add damage there, where the
  law already gives too much.
- *A power of K of its own, apart from that of the time.* It would be fitted to the same growth with the drain voltage that the free path is fitted to, so these data cannot
  tell the two apart.

**A third technology, blind.** [Simon Fraser University 1996](https://summit.sfu.ca/_flysystem/fedora/sfu_migrate/6998/b18000745.pdf): 0.8 µm, 17.5 nm oxide, stress at
6 V and the largest substrate current (here VG = 2.5 V), 100 to 100,000 s. The transistor comes from SUPREM with the published extension (phosphorus
2e13 cm⁻², 40 keV, 70 minutes at 900 °C, 0.2 µm spacers); the channel doping is fitted to VT, the source and drain implants are assumed. Measured values
were read from figures 5.7 and 5.10, whose scale is logarithmic (about ±10 %).

| Time (s) | Linear current, VG 2 V (%) | VG 5 V (%) | Shift of VG in saturation (mV) |
|---|---|---|---|
| 1e2 | 1.3 / 1.1 | 0.9 / 1.9 | 13 / 0 |
| 1e3 | 2.2 / 6.1 | 1.5 / 4.8 | 20 / 55 |
| 1e4 | 4.0 / 15.5 | 2.5 / 12.5 | 34 / 125 |
| 1e5 | 7.4 / 22 | 4.4 / 12.8 | 58 / 235 |

Simulated / measured. **The heating distance made this one worse** (10.5 % at 1e5 s without it, 12.3 % with the first version). The damage there grows faster with time,
about t^0.4 between 100 and 10,000 s, so another mechanism is at work that no free path of this law can give.

**Density along the channel** after 6 V, VG = 1.5 V (1e10 cm⁻²; measured less the 1.5e10 of the source side; not fitted):

| Distance from the drain junction (nm) | 220 | 197 | 170 | 145 | 115 | 83 | 45 |
|---|---|---|---|---|---|---|---|
| Measured | 6.2 | 2.1 | 4.3 | 3.8 | 4.2 | 5.8 | 16.1 |
| Simulated | 0.3 | 0.5 | 0.9 | 1.5 | 3.0 | 6.2 | 14.5 |

The largest density, 1.3e12 cm⁻², is 100 nm beyond the junction, where charge pumping does not measure.

**Doubts about the measured densities.** The thesis contradicts itself: the 1 V curve of fig. 4-9 (6 V) and fig. 3-10 (7 V) are the same
data; the mean density is 4.5e10 cm⁻² after 7 V (fig. 4-7) but 1.3e11 after 6.5 V (fig. 4-8); the pumping current of fig. 3-8 gives 1.3e12.
The shift of VT and the change of the swing (97 to 100 mV/decade) support the low values. The law therefore rests on the loss of current
and the shift of VT, and the densities are only a check.

**What to expect.** The test reports

- the place and density of the damage, and the losses of current: good to a factor of about 1.5 on the technology of the law, up to 2 times too large on a second one and
  3 to 5 times too small on a third;
- `life_ratio`: time to the same loss of saturation current at the supply over that under stress. It compares two runs with real damage,
  not the largest numbers of hot carriers: those lie in the drain extension, where traps cost little current. For a 0.4 µm transistor from
  SUPREM the two differ by a factor of 3 (75 against 26 times for 5 to 3.3 V, first constants). Give `vgs.supply=`, the worst gate voltage at the
  supply; without it the supply is taken at `vgs.stress`. Between 7.5 and 5.5 V the ratio now follows the measurement, because the free path is fitted to it; further down
  it is an extrapolation;
- with a supply below 3.7 V, a warning: one pass through the drain cannot give a carrier the 3.7 eV of this law. Real devices reach
  that energy in other ways and live shorter;
- a warning when the traps reach `max=` (1e13 cm⁻²): the law was fitted to less than 1e12, so the losses after that time are no prediction;
- `lifetime_s` only with `measured=` (loss in %) and `measured.time=` from your transistor at these stress voltages.

**Your own constants:** `rate=`, `power=`, `lambda=`, `reach=`, `relax=`, `energy=` and `max=` on `test hci`. Steps:
[device-simulation.md](../../docs/device-simulation.md#calibrating-hot-carrier-ageing).

Trapped electrons, which dominate the measured loss above VG = 4.5 V, and the effect of temperature are not modelled.

**PMOS:** the law is that of an NMOS, and there is no measurement of a PMOS behind it. Holes get the heating distance of electrons and a shorter free path (0.605 times, the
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
4e11 the simulated values are 8 to 14 % too high, and 36 % at the lowest carrier density. Limits: one transistor at room temperature.

**Holes (`AGED.P` = 0.04) are not fitted: no measured mobility of a PMOS against its interface traps was found.** With the Coulomb constant of holes in IALM, 0.04 makes the change of 1/µ
per trap 1.9 times that of electrons. Equal changes would need 0.021. What there is speaks for leaving it:

- Radiation damage in NMOS and PMOS: interface defects scatter holes more than electrons ([Ren et al. 1996](https://www.osti.gov/etdeweb/biblio/407248), abstract, no number).
- µ = µ0/(1 + α Nit) with α between 1e-12 cm² (depletion) and 1e-13 cm² (inversion) for a PMOS ([Aichinger, TU Wien](https://iue.tuwien.ac.at/phd/aichinger/Electrostatics-NBTI-degradation.html),
  an order of magnitude). Simulated, 2 µm PMOS, 7.7 nm oxide, evaluated like the NMOS above, holes in the channel from 1.1e12 to 6.6e12 cm⁻²: α = 1.7 to 0.7e-13 cm² with 0.04,
  1.5 to 0.5e-13 with 0.021, 1.2 to 0.4e-13 with charge alone.

The quoted value fits both, so it does not decide. Treat the mobility part of a PMOS result as an estimate.

**Local charge in place of the fixed share** of 0.44 was not done: it would change the small scattering part by 10 to 15 % between threshold and strong inversion, less than the
scatter between the two stresses in the table, and `AGED.N` would have to be fitted again with it.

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
| `hci`, 5 V | most hot carriers arrive at the edge of the gate, 12 nm below it | |
| `bti`, -6 V | 6.0 MV/cm, VT -69 mV after 10 years | |
| `tddb`, 11 V | 11.0 MV/cm through 10.0 nm | |

The hot-carrier law predicts a loss of 80 % in 10 years at 5 V for this transistor, and a life 13,000 times longer at 3.3 V. Both are far outside its range, and the result says so.

## Not done

- No constants for positive bias stress, no recovery, no mobility loss outside IALM, no trapped electrons in the oxide, no 3D.
- Hot carriers: the loss rises too much with the gate voltage, and the fast growth with time of the third technology is missing.
- Hysteresis has no measured counterpart here.
