# Oxidation and diffusion models after Hollauer's thesis (2026-12-27, experimental)

Source: C. Hollauer, *Modeling of Thermal Oxidation and Stress Effects*, TU Wien, https://www.iue.tuwien.ac.at/phd/hollauer/
Two models were added. Both are **off by default**; with them off the old models write the same bytes as before.
**Neither is calibrated to measurements.** Branch `experimental/hollauer-oxidation-diffusion`.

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

**Against measurements** (true 1D columns, `data/models/five_stream.mod`, `plus.n = 1` on all implants; `two.dim` with the decks' own values in brackets): CMOS161 p-well 1.32 (1.30), n-well 1.07 (1.16), N+ 1.33 (1.48), P+ 1.59 (1.59); CMOS180 p-well 1.17 (1.16), n-well 1.33 (1.19), N+ 1.50 (1.52), P+ 1.65 (1.65). P+ sheet resistance 96 ohm/sq (76; measured about 80 and 64). Keys 2001 21.7 nm rms, Michel 1987 23.9 nm. The oxidation-enhanced diffusion is that of `two.dim` from 750 to 1100 C. Findings, fixes and the device comparison: `five_stream_audit_20261227.md`.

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
