# Calibration Parameters

This chapter walks through every calibrated parameter card at the top of `decks/ucbcmos161/process.in`: what physical mechanism it governs, the equation SUPREM-IV evaluates, how it moves electrical and profile metrics, and what range real silicon wafers allow.

Most of these cards are built directly into SUPREM-IV's startup defaults (`suprem4/data/modelrc`). Since 2026-12-25 those defaults include the boron segregation `Seg` and interstitial injection `theta` pair, which were fitted jointly and should be kept together. Transient-enhanced diffusion (TED) remains off by default unless a deck sets `plus.n` on its implants (which `ucbcmos161` does). All five UCB decks (`ucbcmos161`, `ucbcmos161_1d`, `ucbcmos161_3d`, `ucbcmos180`, `ucbcmos180_sti`) and three RIT decks (`rit_pmos150`, `rit_siog_tft`, `rit_subcmos2014`) explicitly set `Seg.0=89.7 Seg.E=0.64`. Two RIT decks (`rit_advcmos2014`, `rit_finfet10nm`) and both Polito decks (`polito_finfet5nm`, `polito_nanosheet14nm`) retain the earlier `41.44` at `0.5127` eV fit, and `rit_advcmos100` retains Athena's `1126` at `0.91` eV, preserving their validated baselines.

## How to Read the Parameters

Most diffusion and interface constants come in Arrhenius pairs: `.0` is the prefactor and `.E` is the activation energy in eV, giving a temperature-dependent coefficient:

$$
X(T) = X_0 \, e^{-E/kT}, \qquad k = 8.617\times10^{-5}\ \text{eV/K}
$$

- **Evaluate at process temperature, never by prefactor alone.** `theta.0=5.711` does not mean more silicon is injected than oxidized; at 1000 °C it evaluates to 0.97 %.
- **Prefactor and activation energy are strongly coupled.** At 1050 °C, shifting `.E` by 0.1 eV changes $X(T)$ by the same factor (2.4×) as rescaling `.0`. To adjust `.E` while holding $X$ fixed at a reference temperature $T_r$, update the prefactor using $X_0' = X_0\, e^{(E'-E)/kT_r}$.

Every parameter table below reports two bounds:

- **Hard limit:** Where the mathematical model or underlying physics breaks down.
- **Realistic range:** The span of published measurements and TCAD defaults. A dagger (†) marks an engineering estimate where published data are sparse.

### Overview

| Cards | What they control | Value at 1000 °C | Fit them to |
|---|---|---|---|
| [`theta`](#interstitial-injection-during-oxidation-theta) | Interstitials injected by oxidation | 0.97 % of oxidized Si | Well depth after an oxidizing drive-in |
| [`Dim`, `Dimm`, `Dvm`, `Dvmm`](#phosphorus-diffusion-at-high-concentration-dim-dimm-dvm-dvmm) | Phosphorus diffusion at high doping | 5× intrinsic at $10^{20}\ \text{cm}^{-3}$ | N+ junction depth |
| [`phosphorus oxide Dix`](#phosphorus-diffusion-in-oxide-dix) | Phosphorus passing through oxide | $1.9\times10^{-17}\ \text{cm}^2/\text{s}$ | Flat-band voltage and $V_T$ under an n+ gate |
| [`/gas Trn`](#phosphorus-evaporation-gas-trn) | Phosphorus lost from bare surfaces | $8.0\times10^{-9}\ \text{cm/s}$ | Retained dose after an inert anneal |
| [`Seg`](#boron-segregation-at-the-oxide-seg) | Boron split between Si and SiO₂ | $m = 0.26$ | Surface boron, NMOS $V_T$, and body effect |
| [`/oxide Trn`](#boron-transport-across-the-oxide-interface-trn) | Rate at which interface segregation equilibrates | $1.7\times10^{-7}\ \text{cm/s}$ | PMOS $\Delta L$ after a short RTA |
| [`boron Dix`, `Dip`](#boron-diffusion-in-silicon-dix-dip) | Boron diffusion in silicon | $1.5\times10^{-14}\ \text{cm}^2/\text{s}$ intrinsic | P-well and P+ junction depth |
| [`act.tau`, `act.thresh`](#dopant-activation-in-silicon-acttau-actthresh) | Activation speed in short anneals | $\tau = 27\ \text{s}$ (P), $14\ \text{s}$ (B) | S/D sheet resistance after RTA |
| [`act.poly`](#active-doping-in-polysilicon-actpoly) | Active doping in polysilicon gates | Temperature-independent | Gate C–V in inversion |

## Interstitial Injection During Oxidation: `theta`

```text
interst silicon /oxide theta.0=5.711 theta.E=0.70
interst poly    /oxide theta.0=5.711 theta.E=0.70
```

During thermal oxidation, a small fraction $\theta$ of consumed silicon atoms is not incorporated into the growing SiO₂ network and is injected into the silicon crystal as self-interstitials. Because boron and phosphorus diffuse largely via interstitials, they diffuse faster under a growing oxide (oxidation-enhanced diffusion, OED).

The injected interstitial flux is:

$$
g = \theta(T)\, N_{Si}\, v, \qquad \theta(T) = \theta_0\, e^{-\theta_E/kT}
$$

where $N_{Si} = 5\times10^{22}\ \text{cm}^{-3}$ and $v$ is the velocity of the receding silicon surface. Balancing injection against interface recombination ($K_I$) determines how far the interstitial concentration $C_I$ rises above equilibrium $C_I^*$:

$$
\mathbf{J}_I\cdot\mathbf{n} + K_I\,(C_I - C_I^*) = g
$$

| | Set value | Hard limit | Realistic range |
|---|---|---|---|
| `theta.0` | 5.711 | $0 \le \theta(T) \le 1$ | 0.1† to 2 with `theta.E=0.5481`; higher at higher energy |
| `theta.E` | 0.70 eV | $\ge 0$ | 0 to 1 eV† |
| $\theta$ at 1000 °C | 0.97 % | | 0.07 % to 1.4 % |

**Raising `theta`** deepens wells and lowers surface doping after oxidizing steps. Purely inert anneals are unaffected.

- Original SUPREM-IV shipped with `theta.0=1.97` (`theta.E=0.5481`), fitted to a broad set of OED measurements. In a 30 min dry oxidation at 850 °C, the current default raises surface $C_I/C_I^*$ to 12, compared with 3.9 for the pre-2026-12-25 value (`0.35`, `0.5481` eV) and 18 for `1.97`. Carroll and Sturm measured 11.5 at 850 °C and ~24 at 750 °C [1], where the current set gives 22 (assuming dry oxygen, as the abstract omits the ambient).
- The measured UCB CMOS161 n-well profile pins $\theta$ at 1100 °C (1.54 %). Electrical data alone leave `theta.E` degenerate across 0.60 to 0.70 eV (each paired with a slightly different `Seg`); Carroll and Sturm's temperature trend selects 0.70 eV.
- Active only with `method two.dim`, `full.cpl`, `steady`, or `five.stream`. Under `method fermi`, point defects stay at equilibrium and `theta` has no effect.
- The `poly` card does nothing in `ucbcmos161`: among standard models, SUPREM-IV oxidizes polysilicon only under `method compress` (and experimentally under `method eta`), whereas this deck runs `method viscous`.

## Phosphorus Diffusion at High Concentration: `Dim`, `Dimm`, `Dvm`, `Dvmm`

```text
phosphorus silicon Dim.0=0.0  Dim.E=4.00  Dvm.0=4.44  Dvm.E=4.00
phosphorus silicon Dimm.0=0.0 Dimm.E=4.37 Dvmm.0=44.2 Dvmm.E=4.37
```

Phosphorus migrates by pairing with interstitials and vacancies. In heavily doped n-type silicon, the raised Fermi level increases the population of negatively charged defects, accelerating diffusion at high electron concentrations $n$:

$$
D_P = \left[D_{ix} + D_{im}\frac{n}{n_i} + D_{imm}\left(\frac{n}{n_i}\right)^2\right]\frac{C_I}{C_I^*}
    + \left[D_{vx} + D_{vm}\frac{n}{n_i} + D_{vmm}\left(\frac{n}{n_i}\right)^2\right]\frac{C_V}{C_V^*}
$$

In the parameter names, `i` and `v` denote interstitial and vacancy mechanisms; `x`, `m`, and `mm` denote neutral, singly negative, and doubly negative charge states. The intrinsic carrier density $n_i$ is roughly $7\times10^{18}\ \text{cm}^{-3}$ at 1000 °C.

The neutral term keeps its default (`Dix.0=3.85 Dix.E=3.66`). At 1000 °C and $n = 10^{20}\ \text{cm}^{-3}$ ($n/n_i = 14$), the three active terms contribute:

| Term | Contribution to $D_P$ |
|---|---|
| Neutral (`Dix`) | $1.3\times10^{-14}\ \text{cm}^2/\text{s}$ |
| Singly charged (`Dvm`) | $0.9\times10^{-14}\ \text{cm}^2/\text{s}$ |
| Doubly charged (`Dvmm`) | $4.4\times10^{-14}\ \text{cm}^2/\text{s}$ |

**Why the vacancy split matters:** The prefactors 4.44 and 44.2 are Fair's published constants [2]. Classic SUPREM-IV and TSUPREM-4 assign them to interstitials (`Dim`, `Dimm`), whereas `modelrc` moves them to vacancies (`Dvm`, `Dvmm`). During an inert equilibrium anneal both assignments give identical profiles. Under interstitial supersaturation (during oxidation or post-implant TED), however, placing the high-concentration terms on vacancies keeps heavily doped N+ junctions from experiencing an unphysical burst of diffusion during a short RTA.

| | Set value | Hard limit | Realistic range |
|---|---|---|---|
| `Dvm.0` + `Dim.0` | $4.44 + 0\ \text{cm}^2/\text{s}$ | each $\ge 0$ | sum 2 to 9† at 4.00 eV |
| `Dvmm.0` + `Dimm.0` | $44.2 + 0\ \text{cm}^2/\text{s}$ | each $\ge 0$ | sum 22† to 175 at 4.37 eV |
| `Dvm.E`, `Dim.E` | 4.00 eV | $> 0$ | 3.4 to 4.4 eV |
| `Dvmm.E`, `Dimm.E` | 4.37 eV | $> 0$ | 3.4 to 4.4 eV |

**Raising `Dvm.0` or `Dvmm.0`** deepens N+ junctions and flattens the surface peak while leaving lightly doped regions like the n-well virtually unchanged.

- A junction depth constrains only the sum (`i` + `v`). Separating the interstitial and vacancy shares requires OED or TED data.
- The upper bound of 175 (4× Fair's value) comes from fitting the emitter of RIT's 1991 NPN bipolar transistor.
- `Dim.E` and `Dimm.E` have no effect while `Dim.0` and `Dimm.0` are zero.

## Phosphorus Diffusion in Oxide: `Dix`

```text
phosphorus oxide Dix.0=7.23 Dix.E=4.44
```

Controls how quickly phosphorus diffuses through SiO₂, determining whether phosphorus from an n+ polysilicon gate can penetrate a thin gate oxide into the channel:

$$
D_{ox} = D_{ix,0}\, e^{-D_{ix,E}/kT}, \qquad \text{distance} \approx \sqrt{D_{ox}\, t}
$$

| | Set value | Hard limit | Realistic range |
|---|---|---|---|
| `Dix.0` | 7.23 cm²/s | $\ge 0$ | set by $D_{ox}$ below |
| `Dix.E` | 4.44 eV | $> 0$ | 3.5 to 4.5 eV |
| $D_{ox}$ at 1000 °C | $1.9\times10^{-17}\ \text{cm}^2/\text{s}$ | | $1\times10^{-17}$ to $1\times10^{-16}\ \text{cm}^2/\text{s}$ |

**Raising `Dix.0`** allows more phosphorus through thin gate oxides, shifting NMOS $V_T$ downward.

- Taken from Ghezzo and Brown's review [3] and shared by TSUPREM-4. Classic SUPREM-IV's default (`7.6e-3`, `3.5` eV) is 5.5× faster at 1000 °C, causing spurious gate-oxide penetration during 1000 °C anneals.
- The quoted range applies to dry thermal SiO₂; heavily phosphorus-doped oxide (PSG) behaves like a glass and diffuses much faster.

## Phosphorus Evaporation: `/gas Trn`

```text
phosphorus silicon /gas Trn.0=0.60 Trn.E=1.99
phosphorus poly    /gas Trn.0=0.60 Trn.E=1.99
```

Models out-diffusion (evaporation) of phosphorus from bare silicon or polysilicon into an inert ambient. The surface loss flux scales linearly with the surface concentration $C_s$:

$$
F = h\, C_s, \qquad h = T_{rn,0}\, e^{-T_{rn,E}/kT}
$$

At 1000 °C, $h = 8.0\times10^{-9}\ \text{cm/s}$, so a bare surface at $10^{19}\ \text{cm}^{-3}$ loses roughly $5\times10^{12}\ \text{cm}^{-2}$ per minute.

| | Set value | Hard limit | Realistic range |
|---|---|---|---|
| `Trn.0` | 0.60 cm/s | $\ge 0$ (0 = sealed surface) | 0 to 1.5 cm/s at 1.99 eV |
| `Trn.E` | 1.99 eV | $\ge 0$ | 1.8 to 2.3 eV |

**Raising `Trn.0`** depletes more dose from uncapped silicon and polysilicon surfaces, increasing sheet resistance.

- Classic SUPREM-IV and TSUPREM-4 use `1.5` cm/s for an atomically clean surface. Because a thin native oxide retards evaporation, real furnace anneals fall between 0 and 1.5 cm/s.
- The 1.99 eV activation energy matches the measured sublimation energy of phosphorus on silicon ($199 \pm 22\ \text{kJ/mol}$, or $2.06 \pm 0.23\ \text{eV}$ [4]).
- Acts only at exposed silicon/gas or poly/gas boundaries; any oxide or nitride cap disables it.

## Boron Segregation at the Oxide: `Seg`

```text
boron silicon /oxide Seg.0=89.7 Seg.E=0.64
boron poly    /oxide Seg.0=89.7 Seg.E=0.64
```

Boron prefers SiO₂ over silicon. At equilibrium across the Si/SiO₂ interface, the concentration ratio defines the segregation coefficient $m$:

$$
m = \left.\frac{C_{Si}}{C_{SiO_2}}\right|_{eq} = S_0\, e^{-S_E/kT}
$$

Because $m < 1$, thermal oxidation depletes boron from the silicon surface, with stronger depletion at lower temperatures:

| Parameter set | $m$ at 900 °C | 1000 °C | 1100 °C | 1200 °C |
|---|---|---|---|---|
| **Built-in default:** Fair and Tsai, wet or near-dry O₂ [5] (`89.7`, `0.64` eV) | 0.16 | 0.26 | 0.40 | 0.58 |
| Intermediate fit of 2026-12-25 before `PolySi` BGN was restored (`23.34`, `0.4812` eV) | 0.20 | 0.29 | 0.40 | 0.53 |
| Set of 2026-12-23 (`41.44`, `0.5127` eV), kept in `rit_advcmos2014`, `rit_finfet10nm`, and the Polito decks | 0.26 | 0.39 | 0.54 | 0.73 |
| Built-in default until 2026-12-25 (`875`, `0.91` eV) | 0.11 | 0.22 | 0.40 | 0.67 |
| Original SUPREM-IV (`1126`, `0.91` eV) | 0.14 | 0.28 | 0.51 | 0.87 |
| Fair and Tsai, truly dry O₂ [5] | 0.51 | 0.67 | 0.83 | 1.0 |

| | Set value | Hard limit | Realistic range |
|---|---|---|---|
| `Seg.0` | 89.7 | $> 0$ (0 blocks all transport) | set by $m$ below |
| `Seg.E` | 0.64 eV | | 0.33 to 0.91 eV |
| $m$ at 1100 °C | 0.40 | $> 0$ | 0.4 to 0.8 |
| $m$ at 900 °C | 0.16 | $> 0$ | 0.1 to 0.5 |

**Raising `Seg.0`** retains more boron at the silicon surface, increasing NMOS $V_T$ and body effect.

- Even trace moisture (~20 ppm H₂O) shifts a dry oxidation to the wet segregation curve [5], making the wet/near-dry row appropriate for typical furnaces.
- **Both 900 °C and 1100 °C match Fair and Tsai [5] directly.** Earlier on 2026-12-25, while `PolySi` bandgap narrowing was temporarily disabled, `Seg` at 900 °C had been fitted to `0.20` (`23.34`, `0.4812` eV). Once `PolySi` BGN (`+34 mV`) was restored and 2D NMOS was benchmarked against the **wide-device** BSIM3 SPICE card (excluding the 30–37 mV LOCOS narrow-width `K3` shift absent in a 2D cut), `0.20` sat +13 to +42 mV too high across body biases, whereas Fair and Tsai's published `0.16` matches 0.4 µm wide-device $V_T(V_B)$ within 9.9 mV RMS (`−9 / +17 / −5 / 0 mV` at $V_B = 0\text{–}3\ \text{V}$) and improves 1D gate C–V rms from 0.089 to 0.083 fF/µm². PMOS is insensitive to `Seg`. This fit pairs with `theta.0=5.711 theta.E=0.70`.
- UCB CMOS150 still shows low NMOS thresholds with either value; it was not included in the fit.
- A non-growing oxide absorbs very little boron regardless of $m$, because boron diffuses only ~0.2 nm into SiO₂ in 30 min at 900 °C. SUPREM-IV tracks that sub-cell penetration depth (`diffuse/film_exchange.c`) until boron crosses the first oxide cell, removing the dependence on oxide mesh row thickness. For a BF₂ extension ($10^{14}\ \text{cm}^{-2}$, 10 keV through 7.5 nm oxide, 30 min at 900 °C), loss is 6 to 7 % (5 % when fully resolved); with $m = 0.16$ the exact loss is ~3 %, and with $m = 0.51$ it is negligible.
- **Why the earlier default (`875`, `0.91` eV) was retired:** Before 2026-12-23, a growing oxide absorbed only about half the boron dictated by $m$, and `875` compensated for that bug. Now that newly grown oxide properly holds $C_{Si}/m$, `875` depletes too much boron from the surface.

## Boron Transport Across the Oxide Interface: `Trn`

```text
boron silicon /oxide Trn.0=1.66e-7 Trn.E=0.0
boron poly    /oxide Trn.0=1.66e-7 Trn.E=0.0
```

While `Seg` sets the equilibrium partition ratio, `Trn` sets how quickly the interface approaches equilibrium. The flux from silicon into oxide is:

$$
F = \frac{h}{\sqrt{m}}\left(C_{Si} - m\, C_{SiO_2}\right), \qquad h = T_{rn,0}\, e^{-T_{rn,E}/kT}
$$

Flux vanishes when $C_{Si} = m\,C_{SiO_2}$. Over time $t$, the interface exchanges boron across an effective oxide thickness of roughly $\sqrt{m}\,h\,t$: with the older `1e-8` setting that was 0.3 nm in a 5 s, 1050 °C RTA and ~60 nm in 30 min at 900 °C; the built-in `1.66e-7` default is 17× faster. Because boron diffuses so slowly inside SiO₂, bulk oxide diffusion limits actual transfer further (see [`Seg`](#boron-segregation-at-the-oxide-seg)): equilibrium holds right at the interface, not across the full oxide thickness.

| | Set value | Hard limit | Realistic range |
|---|---|---|---|
| `Trn.0` | $1.66\times10^{-7}\ \text{cm/s}$ | $\ge 0$ (0 = blocked) | $1\times10^{-8}$† to $1.7\times10^{-7}\ \text{cm/s}$ |
| `Trn.E` | 0 eV | $\ge 0$ | 0 in published sets (physically thermally activated) |

**Raising `Trn.0`** returns more screen-oxide boron into the silicon during an RTA, slightly spreading the P-LDD under the gate and increasing PMOS $\Delta L$. With sub-cell oxide diffusion active (since 2026-12-23), boron diffusivity inside SiO₂ bottlenecks that exchange: in a 1D P-LDD test, raising `Trn.0` by 17× changed the retained silicon boron by less than 1 %.

- Below ~$1\times10^{-10}\ \text{cm/s}$, even a 30 min, 900 °C furnace anneal fails to equilibrate the interface.
- $1.66\times10^{-7}\ \text{cm/s}$ matches TSUPREM-4's default (`0.1 µm/min`).

!!! note "Why older decks used `Trn.0=1e-8` on coarse oxide meshes"
    Boron diffuses only ~0.08 nm through SiO₂ in 5 s at 1050 °C, so almost none should reach the interface from deep inside a screen oxide. Before sub-cell film exchange (`diffuse/film_exchange.c`) was added on 2026-12-23, a single 2 nm oxide mesh row released its boron far too readily. The legacy benchmark below (8 nm oxide doped to $10^{20}\ \text{cm}^{-3}$ on silicon, measuring boron transferred into silicon without sub-cell exchange) shows how `1e-8` acted as a coarse-mesh workaround for 4-layer oxides:

    | `Trn.0` | Oxide layers | After 5 s at 1050 °C | After 60 min more |
    |---|---|---|---|
    | `1.66e-7` | 4 (default) | $6.8\times10^{12}\ \text{cm}^{-2}$ | $2.3\times10^{13}\ \text{cm}^{-2}$ |
    | `1.66e-7` | 32 | $1.4\times10^{12}\ \text{cm}^{-2}$ | $2.2\times10^{13}\ \text{cm}^{-2}$ |
    | `1e-8` | 4 (default) | $2.2\times10^{12}\ \text{cm}^{-2}$ | $2.3\times10^{13}\ \text{cm}^{-2}$ |
    | `1e-8` | 32 | $1.1\times10^{12}\ \text{cm}^{-2}$ | $2.2\times10^{13}\ \text{cm}^{-2}$ |

    With sub-cell film exchange enabled in current releases, the oxide's own diffusivity governs short-time exchange automatically, so new decks should keep the standard `Trn.0=1.66e-7` default.

## Boron Diffusion in Silicon: `Dix`, `Dip`

```text
boron silicon Dix.0=0.347 Dix.E=3.46 Dip.0=0.41 Dip.E=3.46
```

Boron diffuses by pairing with point defects through a neutral component and a singly positively charged component proportional to the hole concentration $p$:

$$
D_B = \left(D_{ix} + D_{ip}\frac{p}{n_i}\right)\left[F_i\frac{C_I}{C_I^*} + (1-F_i)\frac{C_V}{C_V^*}\right]
$$

The fractional interstitialcy keeps its default $F_i = 0.94$. Only electrically active boron is mobile; clustered or unactivated boron stays immobile.

In lightly doped silicon ($p = n_i$), only the sum $D_{ix,0} + D_{ip,0} = 0.757\ \text{cm}^2/\text{s}$ matters (preserving Fair's textbook intrinsic diffusivity [2]). The ratio between `Dix.0` and `Dip.0` governs how much faster heavily doped P+ regions spread.

| | Set value | Hard limit | Realistic range |
|---|---|---|---|
| `Dix.0` + `Dip.0` | 0.757 cm²/s | each $\ge 0$ | 0.5 to 0.8 cm²/s at 3.46 eV |
| `Dip.0` share of sum | 54 % | 0 to 100 % | 45 % to 95 % |
| `Dix.E`, `Dip.E` | 3.46 eV | $> 0$ | 3.4 to 3.7 eV† |

**Raising `Dix.0`** deepens every boron profile. **Raising `Dip.0`** selectively deepens P+ junctions and the P-LDD.

- Fair and TSUPREM-4 place 95 % in the hole-dependent term (`0.037 + 0.72`); the classic SUPREM-IV.GS manual places 45 % there (`0.28 + 0.23`).
- To tune P+ junction depth without shifting p-well depth, adjust the `Dix`/`Dip` split while keeping their sum constant.
- Before 2026-12-23, `ucbcmos161` temporarily cut both diffusivities by ~3× during the 900 °C TEOS anneal to mimic fluorine retardation from the BF₂ implant. Boron–interstitial clusters (`cl.ac`) now handle that step physically. (Fitting the base of RIT's 1991 NPN transistor required scaling both terms up by 1.7×.)

## Dopant Activation in Silicon: `act.tau`, `act.thresh`

```text
phosphorus silicon act.tau.0=4e-15 act.tau.E=4.0 act.thresh=1e20
boron      silicon act.tau.0=2e-15 act.tau.E=4.0 act.thresh=1e19
```

Implanted dopants become electrically active only after moving onto substitutional lattice sites. Below `act.thresh` ($C_{th}$), activation is instantaneous. Above `act.thresh`, the active concentration $C_a$ relaxes toward equilibrium $C_{eq}$ (capped by solid solubility) with time constant $\tau$:

$$
\frac{dC_a}{dt} = \frac{C_{eq} - C_a}{\tau}, \qquad \tau = \tau_0\, e^{+\tau_E/kT}
$$

Notice the positive sign in the exponent: higher temperatures give shorter $\tau$ and faster activation. Over an isothermal step of length $t$, active doping covers a fraction $1 - e^{-t/\tau}$ of the remaining gap to $C_{eq}$.

| $\tau$ at | 900 °C | 1000 °C | 1050 °C | 1100 °C |
|---|---|---|---|---|
| Phosphorus | 10 min | 27 s | 6.9 s | 1.9 s |
| Boron | 5 min | 14 s | 3.4 s | 1.0 s |
| TSUPREM-4 default (all dopants) | 15 min | 34 s | 8.0 s | 2.1 s |

| | Phosphorus | Boron | Hard limit | Realistic range |
|---|---|---|---|---|
| `act.tau.0` | $4\times10^{-15}\ \text{s}$ | $2\times10^{-15}\ \text{s}$ | $\ge 0$ (0 = instant activation) | set by $\tau$ below |
| `act.tau.E` | 4.0 eV | 4.0 eV | $> 0$ | 3.6 to 4.7 eV |
| $\tau$ at 1050 °C | 6.9 s | 3.4 s | | 1 to 20 s† |
| `act.thresh` | $10^{20}\ \text{cm}^{-3}$ | $10^{19}\ \text{cm}^{-3}$ | $\le$ solid solubility | P: $2\times10^{19}$ to $3.6\times10^{20}$; B: $9\times10^{18}$ to $1.5\times10^{20}$ |

**Raising `act.tau.0`** leaves less dopant active after a short RTA, increasing source/drain sheet resistance. **Raising `act.thresh`** lowers sheet resistance.

- Published activation energies are 4.1 eV for phosphorus and 4.7 eV for boron [6]; TSUPREM-4 uses 4.2 eV for both.
- The lower bound on `act.thresh` follows TSUPREM-4's rule ($1\times n_i$ for boron, $2\times n_i$ for phosphorus at 1050 °C), and the upper bound is solid solubility at 1050 °C (values above solubility disable the model).
- A single RTA temperature cannot separate `act.tau.0` from `act.tau.E`. Hold `act.tau.E` fixed and tune `act.tau.0` unless you have sheet-resistance measurements at two or more temperatures.
- Note that while `decks/ucbcmos161/process.in` starts with the `modelrc` defaults above, it overrides phosphorus right before the S/D implants (`act.thresh=3.5e18 act.tau.0=3e-14 act.tau.E=4.0`) to fit the 1D N+ SRP profile.

!!! warning "Amorphizing implants bypass `act.tau` via SPER"
    When an implant drives silicon damage above `amorph.thr`, the amorphous layer regrows by solid-phase epitaxial regrowth (SPER) at the start of the next anneal and activates dopant immediately up to `spe.max` ($5\times10^{20}\ \text{cm}^{-3}$ for phosphorus). In `ucbcmos161`, the N+ implant (40 keV, $3\times10^{15}\ \text{cm}^{-2}$) amorphizes the surface while the P+ boron implant does not. Because the amorphization/SPER model was added after the `modelrc` activation defaults above were fitted, a 1D S/D column test with the deck's RTA gives:

    | Sheet resistance (Ω/sq) | N+ | P+ |
    |---|---|---|
    | No kinetics (`act.tau.0=0`) | 28 | 49 |
    | Kinetics, amorphization turned off | **39** | – |
    | Kinetics, as shipped | 33 | **77** |
    | Measured (Table 8) | 40 | 80 |

    The boron P+ fit still holds, whereas the N+ sheet resistance becomes insensitive to `act.tau.0` (raising `act.tau.0` by 10× shifts N+ only to 36 Ω/sq, compared with 61 Ω/sq without amorphization). Varying `spe.max` between $2.5\times10^{20}$ and $10^{21}\ \text{cm}^{-3}$ has no effect; dropping it to $10^{20}\ \text{cm}^{-3}$ recovers 39 Ω/sq, though that lies below typical SPER metastable ceilings (~$5\times10^{20}\ \text{cm}^{-3}$).

## Active Doping in Polysilicon: `act.poly`

```text
phosphorus poly act.poly=1.35e+19
boron      poly act.poly=4e+19
```

In polysilicon gates, a substantial fraction of dopant segregates to grain boundaries where it is electrically inactive. Even heavily implanted gates therefore experience noticeable poly depletion in inversion. `act.poly` ($L$) applies a smooth active cap above $L$ as a function of total concentration $C$:

$$
C_a = \begin{cases} C & C \le L \\[4pt] L\left[1 + 0.1\,\ln\!\left(10\,\dfrac{C}{L} - 9\right)\right] & C > L \end{cases}
$$

At $C = 1.2\times10^{20}\ \text{cm}^{-3}$ in the gate, these card values yield $1.9\times10^{19}\ \text{cm}^{-3}$ active phosphorus and $5.2\times10^{19}\ \text{cm}^{-3}$ active boron. Compare those resulting active levels (not the raw `act.poly` threshold $L$) against gate C–V extractions.

| | Set value | Hard limit | Realistic range |
|---|---|---|---|
| `phosphorus poly act.poly` | $1.35\times10^{19}\ \text{cm}^{-3}$ | $\le$ total doping and solid solubility (0 = off) | $5\times10^{18}$† to $1\times10^{20}\ \text{cm}^{-3}$ |
| `boron poly act.poly` | $4\times10^{19}\ \text{cm}^{-3}$ | same | $5\times10^{18}$† to $1\times10^{20}\ \text{cm}^{-3}$ |

**Raising `act.poly`** reduces poly-gate depletion: inversion capacitance and drive current rise, while $|V_T|$ and gate sheet resistance drop.

- Implanted polysilicon gates typically remain below $10^{20}\ \text{cm}^{-3}$ active [7]. UCB's own C–V fit for this wafer extracted ~$2\times10^{19}\ \text{cm}^{-3}$ for the n+ gate, closely matching the $1.9\times10^{19}\ \text{cm}^{-3}$ active level above.
- Grain-boundary segregation depends strongly on grain size, deposition conditions, and the final RTA; refit `act.poly` whenever you move to a different gate process.

## Not in This Set

- **Phosphorus interface trap:** `decks/ucbcmos161/process.in` also sets `phosphorus silicon trap.max=1.4e14 trap.h.0=0.715 trap.h.E=1.75 trap.r.0=4e-3 trap.r.E=0.37`, which captures active phosphorus at the Si/SiO₂ interface (Oh & Ward 1998 full monolayer capacity is $6.8\times10^{14}\ \text{cm}^{-2}$). See [Process Modeling](process-modeling.md#point-defects-ted-activation-and-interface-trapping).
- **Boron interface trap:** Off by default, because neither `modelrc` nor this deck sets `trap.max` on `boron`.

## Sources

Published parameters come from the papers below. TSUPREM-4 defaults come from Appendix A of the [Taurus TSUPREM-4 User Guide Z-2007.03](https://sites.ecse.rpi.edu/courses/S23/ECSE-6300/supplements/TSuprem4_Manual.pdf), converted to cm and seconds; original SUPREM-IV values come from the legacy `modelrc` and SUPREM-IV.GS manual. Simulated checks on this page come from 1D runs of the shipped binary.

1. M. S. Carroll and J. C. Sturm, [Quantitative measurement of interstitial flux and surface super-saturation during oxidation of silicon](https://www.cambridge.org/core/journals/mrs-online-proceedings-library-archive/article/quantitative-measurement-of-interstitial-flux-and-surface-supersaturation-during-oxidation-of-silicon/8BF54F49DC96A6743A49812F478705E4), MRS Proceedings.
2. R. B. Fair, in *Impurity Doping Processes in Silicon*, ed. F. F. Y. Wang, North-Holland, 1981 (as used by TSUPREM-4).
3. M. Ghezzo and D. M. Brown, "Diffusivity summary of B, Ga, P, As, and Sb in SiO₂," *J. Electrochem. Soc.* 120, 146 (1973) (as used by TSUPREM-4).
4. P. E. Thompson et al., [Phosphorus doping of silicon at substrate temperatures above 600 °C](https://www.nist.gov/publications/phosphorus-doping-silicon-substrate-temperatures-above-600-degc), *Thin Solid Films* (2009).
5. R. B. Fair and J. C. C. Tsai, [Theory and direct measurement of boron segregation in SiO₂ during dry, near dry, and wet O₂ oxidation](https://scholars.duke.edu/publication/687620), *J. Electrochem. Soc.* 125, 2050 (1978).
6. A. Mokhberi et al., [A comparative study of dopant activation in boron, BF₂, arsenic, and phosphorus implanted silicon](https://doi.org/10.1109/TED.2002.1013274), *IEEE Trans. Electron Devices* 49, 1183 (2002).
7. UC Berkeley EE130, Lecture 23, Spring 2003 (poly gate depletion).
