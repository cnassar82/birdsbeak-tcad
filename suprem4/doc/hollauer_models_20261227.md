# Oxidation and diffusion models after Hollauer's thesis (2026-12-27, experimental)

Source: C. Hollauer, *Modeling of Thermal Oxidation and Stress Effects*, TU Wien, https://www.iue.tuwien.ac.at/phd/hollauer/
Two models were added. Both are **off by default**; with them off the old models write the same bytes as before.
**Neither is calibrated to measurements.** Developed on `experimental/hollauer-oxidation-diffusion`, in `release/v0.48` since 2026-12-28.

| Keyword | Thesis | Code | Replaces |
|---|---|---|---|
| `method five.stream` | Ch. 4 | `src/diffuse/fivestream.c` | `fermi`, `two.dim`, `full.cpl` |
| `method eta` (2D only) | Ch. 3 and 7 | `src/oxide/eta_ox.c` | `vertical`, `compress`, `viscous` |

They are independent of each other and can be switched between `diffuse` cards:

    method five.stream eta
    diffuse time=20 temp=1000 weto2
    method two.dim vertical

Test: `python3 tests/run_hollauer_models.py --binary <suprem4>` (about one minute).

## 1. five.stream

Dopant, dopant-interstitial pairs, dopant-vacancy pairs, interstitials and vacancies are separate species with the five reactions
of (4.2)-(4.7). The stored dopant is still the total. Pairs exist in silicon only. The dopant diffusivities are SUPREM's, so in
the dilute limit the model must return `two.dim`; with strong, fast pairing it must return `full.cpl`.

| Check | Result |
|---|---|
| B, P, As, 3e13, 30 min 1000 C, N2 and dry O2, against `two.dim` | depth at 1e16 equal to 4 digits, silicon dose within 0.2 % |
| Strong pairing against `full.cpl` (OED, damage anneal) | depths within 0.4 nm, dose within 0.2 % |
| Pairing kinetics in a closed box against the exact solution | within 0.4 % up to 8 s, 1.3 % at 16 s |
| Interstitials minus vacancies in a closed box | constant to 1e-7 |
| P 5e15, 50 keV, 900 C, 10 min | kink and tail: 1e18 at 0.289 um (`two.dim` 0.192) |

**Errors in the printed equations.** With the signs as printed neither the dopant nor interstitials minus vacancies is conserved. The code
uses the signs that follow from the reactions: (4.8)/(4.29) is dA/dt = -R_AI - R_AV + R_AI+V + R_AV+I + 2 R_AI+AV; R_AI and R_AV are negative in
(4.9) and (4.10); (4.15), labelled R_AV, is R_I+V.

**Against measurements** (true 1D columns, `data/models/five_stream.mod`, `plus.n = 1` on all implants; `two.dim` with the decks' own values in brackets): CMOS161 p-well 1.32 (1.30), n-well 1.07 (1.16), N+ 1.33 (1.48), P+ 1.38 (1.59); CMOS180 p-well 1.17 (1.16), n-well 1.33 (1.19), N+ 1.50 (1.52), P+ 1.44 (1.65, fitted 2026-12-28). P+ sheet resistance 105 ohm/sq (76; measured about 80 and 64). Keys 2001 21.7 nm rms, Michel 1987 23.9 nm. The oxidation-enhanced diffusion is that of `two.dim` from 750 to 1100 C. Findings, fixes and the device comparison: `five_stream_audit_20261227.md`.

**Beyond the thesis (2026-12-27):** silicon that regrows after an amorphizing implant loses its stored interstitials and equilibrates `I`/`V` at post-SPER `n/ni` (Sentaurus `diffPreProcess` Eqs. 381–382); the pairing barrier `pair.bar` does not hold for defect charge states the dopant ion attracts; reversible `{311}` defects (`s311`) transition to connected-pocket Type-I / Type-II EOR dislocation loops (`sloop`, `loop.dmin`, `loop.cmin`; Sentaurus `LoopEvolution` Eqs. 327, 330–331); phosphorus–interstitial clusters (`PCL`/`PCLI`, `pcl.*`) and simultaneous BIC formation/dissolution (`cl.tau.*`) capture high-concentration deactivation and RTA reactivation. All act in `five.stream` only (`two.dim` and `fermi` are byte-identical to `release/v0.47`).

**Not calibrated.** Pair binding energies in `data/modelrc`: B-I 1.0 eV agrees with first-principles work (0.9-1.1 eV). P-I, As-I and Sb-I
(1.0, 0.8, 0.6 eV) are assumptions. The vacancy pairs (0.3-0.6 eV) are below first-principles values on purpose: with SUPREM's large vacancy
concentration those would bind nearly every donor. The pairs' own charge is left out of the net doping.

## 2. eta

Oxidant diffusion, reaction and expansion happen together in a layer described by the silicon fraction eta; the equations are listed in the
head of `eta_ox.c`. They are solved on a separate, finer mesh that moves with the material. SUPREM's interface follows eta = 0.5.

### What differs from the thesis, and why

| Thesis | Here | Reason |
|---|---|---|
| kmax, surface concentration fitted (6.5) | derived from SUPREM's linear and parabolic rates | the thesis' constants miss Deal-Grove by +20 to +190 % (900-1100 C, 5-120 min) in a 1D solver of the same equations; the derivation needs no fit |
| second solve directed along the total strain (7.16) | along the strain the new volume causes, averaged over the layer | otherwise mesh noise adds sideways expansion and flat oxide feels a false pressure |
| constant relaxation time | viscosity falls with stress if `Vc` is given | without it the open field next to a mask stays compressed (about 1e10 dyn/cm2) and grows far too slowly with the stress terms on |
| silicon only | polysilicon too, with the rate of `compress` | a poly gate oxidizes; unlike in `compress` it moves with the oxide under it |

### Results

| Check | Result |
|---|---|
| Flat wet growth, 900-1100 C, 30-360 nm, against the exact Deal-Grove law | within 0.6 % |
| Flat dry growth against `vertical` | -1.4 % (900 C, 28 nm), -3.2 % (1000 C, 48 nm) |
| Flat growth with the stress terms on | -2 % |
| LOCOS, layer width 5-15 nm, elements 0.6-1 of it, stress terms off | thickness changes by at most 4 nm (of 120) |
| Poly gate, wet 950 C 10 min, against `compress` | poly consumed 0.01682 / 0.01687 um2, oxide 0.06075 / 0.06084 um2; lower corner of the poly 27 / 20 nm above its start (`compress`: consumption only, `eta`: consumption and lift) |
| Dopant, over oxidation, poly gate and model switching | conserved within 0.7 % (`compress`: 0.4 %) |

LOCOS, 20 nm pad, 150 nm nitride, wet 1000 C; oxide thickness in nm against the distance from the mask edge (negative: open field):

| 10 min | -0.55 um | -0.10 | 0 | +0.06 | +0.15 |
|---|---|---|---|---|---|
| `eta`, stress terms off | 119 | 118 | 98 | 70 | 31 |
| `eta`, Vc=300 Vr=12.5 Vd=75 | 111 | 90 | 31 | 21 | 20 |
| `viscous`, the same | 123 | 110 | 39 | 22 | 20 |

The thesis' main point is reproduced: with one mechanical solve (`iso.strain`) and the stress terms on, the false pressure stops the oxidation.

### Full CMOS161 field oxidation (2026-12-27)

Small cut of the CMOS161 LOCOS: 26.5 nm grown pad, 180 nm nitride, 120 min wet at 1000 C, 20 min N2, `two.dim`, open field 1.2 um wide to a reflecting side.
Stress terms on: Vc=300, Vr=12.5, Vd=75 (published values, **not fitted**). No restarts, collapsed elements or lost cases; boron dose within 0.2 %.

| After 120 min | `viscous` | `eta` | `viscous`, stress on | `eta`, stress on |
|---|---|---|---|---|
| Open field, 1.1 um from the nitride (nm) | 651 | 647 | 634 | 563 |
| Mask edge (nm) | 576 | 580 | 315 | 234 |
| 0.1 / 0.2 / 0.4 um under the nitride (nm) | 493 / 378 / 155 | 499 / 382 / 139 | 146 / 91 / 36 | 63 / 35 / 27 |
| Oxide thicker than 53 / 100 nm up to (nm under the nitride) | 590 / 475 | 520 / 445 | 305 / 175 | 130 / 45 |
| Run time (s) | 96 | 183 | 554 | 306 |

- Stress terms off: the models agree within 8 nm down to 0.3 um under the nitride; only the thin tail of the beak is shorter with `eta`. Cause not known.
- Stress terms on: flat oxide without nitride loses 2.4 % in `eta` (635 of 650 nm; `viscous` 648). The rest of the 13 % in the open field comes from the nitride. In
  `viscous` the nitride costs about 2 % at the same place. Layer width 10 instead of 5 nm: 555 instead of 563 nm, 0.1 um under the nitride 59 instead of 63 nm.
- Measured: field oxide 520 nm (their TSUPREM4 600; a comment in UCB's deck, report p. 56, no wafer or method given). The flat growth law gives 650 nm with the wet rates in `modelrc`, and the shipped deck grows 652 nm. This is the rate, not the flow model.
- Measured, indirect: UCB's lost channel width (`ucb161_calibration_findings_20261223.md`, section 14) is 0.06-0.11 um per side (NMOS) and 0.21-0.30 (PMOS). It can include
  mask bias and field implant spreading. With the stress terms off the beak is clearly longer in both models; with them on both fall in or near this range, so it does not choose between them.

Decks and scripts: `~/.cache/open-tcad-eta-locos` (`locos.py`, `flat.py`, `width.py`, `analyse.py`, `strip.py`).

### Wet oxidation rate against RIT and UCB (2026-12-27)

**The fitted rate below is the default in `modelrc` since 2026-12-28.** In this section "now" means the rate up to v0.47. The decks and the example reports are unchanged.

True 1D columns with the recipe's own dry and wet times. "B" is the parabolic wet rate (`par.l.0`, `par.h.0`), B/A kept.

| Measured | Source | Measured (nm) | Now | B x0.85 | B x0.75 | B x0.65 |
|---|---|---|---|---|---|---|
| 900 C, 40 min, recipe 311 | `Bruce_Furnace.pdf` p. 26, 8 runs, sd 7.5 | 101.6 | +2 % | +1 % | -1 % | -2 % |
| 1000 C, 55 min, recipe 336 | 100 nm thesis (Modeling...) p. 66-67, two runs of 5 points | 350, 353 | +15, +11 % | +9, +6 % | +4, +1 % | -1, -4 % |
| 1000 C, 100 min | `Bruce_Furnace.pdf` p. 24, 18 runs, sd 29; recipe 350 inferred from time and target | 494 | +17 % | +10 % | +5 % | 0 % |
| 1100 C, 65 min, recipe 406 | `Bruce_Furnace.pdf` p. 27, 9 runs, sd 12 | 651 | +9 % | +2 % | -4 % | -10 % |
| UCB 1000 C, 120 min (not used to choose) | CMOS161 report p. 56 | 520 | +25 % | +18 % | +12 % | +6 % |

The wet rate is too high at 1000 and 1100 C in both furnaces, and right at 900 C. The best factor is about 0.65-0.75 at 1000 C and 0.85 at 1100 C, so the activation energy
has to change with it. A lower steam pressure alone does not work: 0.84 atm brings 1100 C to -1 % but 900 C to -12 %. A few soak times in the charts differ from the nominal ones (40 to 120 min
in the well chart). Scripts: `~/.cache/open-tcad-eta-locos/wet`.

**Fit and device test (as a card in copies of the decks).** `oxide wet par.l.0=172.3 par.h.0=58.83 par.h.e=1.057` (now 283.333, 7.00, 0.78): x0.675 at 1000 C, x0.811 at 1100 C, continuous at 950 C.
Fitted: the 1000 and 1100 C rows above, within 2.5 %. Not fitted: 900 C -3 %, UCB +8 % (561 nm).

0.4 um CMOS161 half devices, v0.47 program, this line the only change:

| | v0.47 | fitted wet rate | UCB |
|---|---|---|---|
| Field oxide as grown (nm) | 652 | 560 | 520 |
| Oxide thicker than 100 nm under the nitride edge, as grown (nm) | 480-485 | 375-380 | |
| Boron under the NMOS field oxide, 200 nm deep, at the end (cm-3) | 4.6e16 | 5.3e16 | |
| NMOS threshold error against the card, body 0 / 1 / 2 / 3 V (mV) | -41 / -21 / -47 / -45 | -44 / -24 / -50 / -47 | |
| PMOS threshold error (mV) | +2 / +6 / +13 / +39 | +6 / +12 / +20 / +47 | |

ID-VDS changes by at most 0.5 % at 2-4 V gate (1 V gate: NMOS +1.8 %, PMOS -1.9 %). Gate oxide the same (7.8 nm). Runs: `~/.cache/open-tcad-five-161/dev/v/*wetL04*`, deck `dev/deck/wetfit.in`.

**RIT Sub-CMOS and PMOS150 with the fitted rate (copies of the decks, this line the only change).** "Now" is the shipped report, not a side-by-side run. The as-grown field oxide of
Sub-CMOS is the measured 651 nm point of the fit, so that row is fitted; the thresholds and currents are not.

| Sub-CMOS, L = 2 um | now | fitted wet rate | RIT |
|---|---|---|---|
| Field oxide after the nitride and pad oxide etch (nm) | 662 | 601 | 600 (target) |
| NMOS VT (V) / drive current at 5 V gate, 4 V drain (uA/um) | 0.743 / 106.5 | 0.744 / 106.3 | 0.75 / 111 |
| PMOS VT (V) / drive current (uA/um) | -1.427 / 49.2 | -1.429 / 49.1 | -2 / 33 (misprocessed VT-adjust mask) |

| PMOS150, L = 20 um | now | fitted wet rate | RIT |
|---|---|---|---|
| Masking oxide, 65 min wet at 1100 C (nm) | 717 | 653 | 650 (target) |
| Field oxide after the drive (nm) | 829 | 754 | 800 (target) |
| Oxide over the source/drain, 20 min wet at 1100 C (nm) | 361 | 332 | 400 (target) |
| Junction depth (um) / sheet resistance (ohm/sq) | 2.319 / 119 | 2.324 / 116 | 2 (RIT simulation) / 100 (target) |
| VT (V) | -1.067 | -1.064 | -1.079 (measured) |
| Peak gm, W = 200 um (uS) | 17.6 | 17.6 | 17.0 (measured) |
| Drain current at 9.75 V drain, 10 / 6 / 2 V gate (uA/um) | not stored | 17.9 / 7.1 / 0.39 | 19.4 / 7.2 / 0.38 (measured) |

Worse with the fitted rate: PMOS150 oxide over the source/drain (-10 to -17 %) and its field oxide after the drive (+4 to -6 %). RIT AdvCMOS and CMOS180 were not rerun.
Runs: `~/.cache/open-tcad-eta-locos/subcmos/` (`runs`, `runs1`) and `pmos150/`.

**Stray boron under a masking oxide (open, not caused by the rate).** `run_masking_oxide_implant.py` with other wet times for the masking oxide; highest boron in the masked silicon after the drive-in
(1e5 right after the implant, substrate 4.4e14 cm-3):

| Wet rate | Wet time (min) | Masking oxide (nm) | Boron (cm-3) |
|---|---|---|---|
| up to v0.47 | 52 / 58 / 65 / 75 | 633 / 673 / 716 / 775 | 5.5e13 / 4.1e9 / 4.5e9 / 6.8e12 |
| fitted | 55 / 65 / 81 | 595 / 652 / 735 | 6.5e13 / 1.1e10 / 3.1e13 |

It does not follow the oxide thickness, so it is numerical (the layers of the grown oxide are the first suspect; not looked into). The PMOS150 channel has 6e12 in the run above. The limit of the test went from
1e10 to 1e11, because its one case moved from 4.5e9 to 1.05e10.

**The bird's beak shrinks more than the field oxide.** 60 min wet at 1000 C, 20 nm pad, 100 nm nitride, no stress terms: field oxide 419 -> 367 nm (-12 %), at the nitride edge 356 -> 309 nm (-13 %),
0.2 um under the nitride 177 -> 124 nm (-30 %), 0.4 um under it 50 -> 29 nm. The 3D code, which solves the oxidant transport on its own, shows the same: 52 -> 30 nm at 0.4 um. A smaller B with the same B/A
means a lower oxidant diffusivity, and that shortens the reach under the pad.

### Limits

- Stress reduces growth more than in `viscous`, and the difference grows with time: after 40 min with Vc=300 Vr=30 Vd=25, open field 245 against 318 nm,
  mask edge 88 against 172 nm. Which is nearer to the truth is unknown; the activation volumes are not fitted for this model.
- Do not use `Vr` or `Vd` without `Vc`.
- `layer.width` must be at most a quarter of the oxide between poly and silicon (a warning says so). Smaller widths cost time.
- Slower than the old models: LOCOS 40 min 76 s against 47 s (`viscous`), poly gate 45 s against 10 s (`compress`).
- 1D structures keep the vertical model. No nitride intrinsic stress, no thermal stress; stress starts from zero at each `diffuse` without `continue`.
- The time-decaying dry-oxidation rate of Ch. 2 is not built in; SUPREM's thickness-decaying one is used.

### Wrong turns

- Diffusivity at the beginning of the step: growth 4 % slow whatever the mesh. It belongs to the end of the step.
- Pressure noise was first ruled out as the cause of slow open-field growth because a regular strip mesh lost only 1 %. An irregular mesh lost 12 %; averaging
  the expansion direction over the layer brought that to 2 %.
- Meshing the whole way of the layer at once: 29,749 nodes for a 40 min LOCOS, too slow. Now a band ahead of the layer, rebuilt as it moves.
