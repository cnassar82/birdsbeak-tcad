# Diffusion and Oxidation Models

SUPREM-IV ships with four standard models for dopant diffusion and seven for thermal oxidation, plus one [experimental model](#experimental-models) of each kind. For a high-level decision guide across **implant, diffusion, and oxidation** models, see [Choosing Process Models](model-selection.md). This chapter documents the governing equations each diffusion and oxidation model solves, when to use each option, and what parameter ranges stay physically realistic. The dopant diffusivities themselves are covered in [Calibration Parameters](calibration-parameters.md).

Select both models on the `method` card, one keyword from each family:

```text
method two.dim viscous
```

A `method` selection remains active until a later `method` card overrides it. If you omit `method`, SUPREM-IV defaults to `method fermi vertical`.

## Choosing a Model

| Step | Use | Why |
|---|---|---|
| Long inert anneal or drive-in | `fermi` | Point defects stay at equilibrium, and it runs fastest |
| Drive-in in O₂ or steam | `two.dim` | Oxidation injects interstitials, accelerating boron and phosphorus |
| Short anneal after an implant | `two.dim` with `plus.n` on the implant | Implant damage drives transient-enhanced diffusion |
| Gate, pad, or screen oxide on a flat surface | `vertical` | Growth is one-dimensional |
| LOCOS, trench liner | `viscous` | Oxide flows around mask corners to form the bird's beak |
| Oxide on polysilicon (gate re-oxidation) | `compress` | Only standard model that oxidizes polysilicon |

As on the calibration page, a **hard limit** marks where the model or the physics breaks down, and a **realistic range** spans published values and simulator defaults. A dagger (†) indicates an engineering estimate.

## Diffusion Models

Dopants move through silicon by pairing with point defects: self-interstitials ($I$) and vacancies ($V$). A dopant's effective diffusivity therefore scales with the local defect supersaturation:

$$
D = D_I\,\frac{C_I}{C_I^*} + D_V\,\frac{C_V}{C_V^*}
$$

Here $D_I$ and $D_V$ are the interstitial- and vacancy-mediated components of the dopant's diffusivity, and $C_I^*$, $C_V^*$ are the thermal-equilibrium defect concentrations. The four standard diffusion models differ only in how they compute $C_I/C_I^*$ and $C_V/C_V^*$.

| Model | Point defects | OED | TED |
|---|---|---|---|
| `fermi` | $C_I = C_I^*$ and $C_V = C_V^*$ everywhere | No | No |
| `two.dim` | Solved with transient PDEs | Yes | Yes, with `plus.n` |
| `steady` | Solved, assuming instantaneous steady state | Yes | No |
| `full.cpl` | Same as `two.dim`, plus defect flux carried by dopant pairs | Yes | Yes, with `plus.n` |

OED stands for oxidation-enhanced diffusion; TED stands for transient-enhanced diffusion after ion implantation. Fermi-level concentration dependence ($n/n_i$ and $p/n_i$) remains active in all four models.

### The Point-Defect Equations

`two.dim` solves one continuity equation per defect species. For interstitials:

$$
\frac{\partial C_I}{\partial t} = \nabla\cdot\left(d_I\, C_I^*\,\nabla\frac{C_I}{C_I^*}\right)
 - k_r\left(C_I C_V - C_I^* C_V^*\right) - R_{trap} + G_{311}
$$

The right-hand terms represent, in order: diffusion, bulk recombination with vacancies, capture by crystal traps, and release from implant-induced `{311}` defects. At an oxidizing interface, oxidation injects interstitials while the interface absorbs excess defects:

$$
d_I\, C_I^*\,\frac{\partial}{\partial n}\frac{C_I}{C_I^*} = \theta N_{Si}\, v - K_I\left(C_I - C_I^*\right),
\qquad
K_I = K_{surf}\left[1 + K_{rat}\left(\frac{v}{v_{max}}\right)^{K_{pow}}\right]
$$

Here $v$ is the local oxidation rate and $v_{max}$ is the rate on bare silicon. The injected fraction $\theta$ is detailed under [Interstitial Injection During Oxidation](calibration-parameters.md#interstitial-injection-during-oxidation-theta).

- `steady` drops the $\partial C_I/\partial t$ time derivative.
- `full.cpl` adds the defect flux carried by diffusing dopant pairs back into the defect equations. SUPREM-IV prints a warning that these coupling parameters were never fully extracted from experiments, so treat `full.cpl` as a research or legacy-compatibility option.

### What Difference It Makes

The following 1D runs compare boron depth at $10^{17}\ \text{cm}^{-3}$ across the four models:

| Model | 30 min at 1000 °C in N₂ | 30 min at 1000 °C in dry O₂ | 10 min at 800 °C, `plus.n=1` |
|---|---|---|---|
| As implanted | 256 nm | 256 nm | 196 nm |
| `fermi` | 319 nm | 319 nm | 196 nm |
| `two.dim` | 319 nm | 384 nm | 725 nm |
| `steady` | 319 nm | Stopped with an error | 196 nm |
| `full.cpl` | 319 nm | 384 nm | 745 nm |

The first two columns implant $10^{13}\ \text{cm}^{-2}$ boron at 50 keV; the third implants $10^{14}\ \text{cm}^{-2}$ at 30 keV, both with `pearson`. Depths are measured from the original silicon surface.

- **Inert anneals:** All four models agree identically, so `fermi` is sufficient and fastest.
- **Oxidizing steps:** `two.dim` captures the OED boost that `fermi` omits.
- **Post-implant anneals:** Only `two.dim` and `full.cpl` produce TED. The 725 nm depth above comes from the oxidation-calibrated default point-defect parameters and is far too deep; use the fitted TED settings below instead.
- **`steady` fragility on bare silicon:** In these 1D runs at 1000 °C, `steady` aborted on bare silicon and with 2 nm of initial oxide, succeeding only at 5 nm or thicker (a small 2D test on bare silicon did converge). Prefer `two.dim`.

### Turning On TED

TED is off by default because `plus.n` defaults to `0`. The UCB CMOS161 and CMOS180 decks enable it explicitly on their implants:

```text
implant boron dose=1e14 energy=30 dualpearson plus.n=1
```

`plus.n` specifies how many excess interstitials each implanted ion leaves behind. When the implant dose is at or above `i311.thr`, those interstitials are stored in `{311}` extended defects and released thermally at the rate:

$$
G_{311} = k_{311}\, C_{311}, \qquad k_{311} = k_0\, e^{-E/kT}
$$

Below `i311.thr`, the excess interstitials start free in the silicon. Two optional models refine this behavior:

- **Reversible `{311}` defects (`interst silicon s311.0=...`):** Allow `{311}` clusters to both emit and recapture interstitials rather than releasing strictly first-order.
- **Boron–interstitial clusters (`boron silicon cl.ac=...`):** Immobilize boron above roughly $n_i$ whenever interstitials are supersaturated, reproducing the electrically inactive, immobile boron peak observed after short anneals.

!!! warning "TED matches measurements only with the fitted settings below"
    SUPREM-IV's default point-defect parameters were calibrated for oxidation, not post-implant TED, and make boron TED several times too deep. Whenever a deck models boron TED, source the fitted parameters after `initialize`:

    ```text
    source <birdsbeak-tcad>/suprem4/data/models/ted_boron.mod
    ```

    This file updates the equilibrium interstitial concentration (`Cstar`), sets a constant surface absorption velocity (`Ksurf`), and enables boron clusters (`cl.ac`).

    These parameters were fitted to four published experiments and tested blind on a fifth dataset by Michel et al. [1]. Boron depth at $10^{17}\ \text{cm}^{-3}$ for 60 keV, $2\times10^{14}\ \text{cm}^{-2}$:

    | Anneal | Measured | Fitted settings | Default settings |
    |---|---|---|---|
    | None | 458 nm | – | – |
    | 35 min at 800 °C | 577 nm | 580 nm | 1188 nm |
    | 15 s at 950 °C | 508 nm | 499 nm | 1136 nm |

    Across all 14 anneals from 800 to 1000 °C, the fitted settings agree within 22 nm (rms). Because the simulated transient decays slightly too early, the shortest anneals run up to 30 nm too deep and the longest 800 °C anneals up to 40 nm too shallow.

    The comparison above starts from the measured as-implanted SIMS profile. If you simulate the implant as well, use `dualpearson` so the channeling tail is included: it predicts a 123 nm shift for the 800 °C anneal against 119 nm measured, whereas single `pearson` omits the tail and overshoots to 213 nm.

    These settings apply to **boron in inert anneals only**. They have not been validated during oxidation or for other dopants, and they weaken OED (cutting 30 min, 1000 °C dry O₂ boron enhancement from 65 nm to 44 nm), which is why they are not built into `modelrc`. Follow `decks/ucbcmos161/process.in`: load them only after the final oxidizing step (from the LDD implant onward, where all remaining anneals run in nitrogen).

### Point-Defect Parameters

| Parameter | Card | Default at 1000 °C | Hard limit | Realistic range |
|---|---|---|---|---|
| Interstitial transport $d_I C_I^*$ | `interst silicon D.0 D.E Cstar.0 Cstar.E` | $3.2\times10^6\ \text{cm}^{-1}\text{s}^{-1}$ | $> 0$ | within 2× of default |
| Interstitial diffusivity $d_I$ | `D.0=1.03e6 D.E=3.22` | $1.8\times10^{-7}\ \text{cm}^2/\text{s}$ | $> 0$ | $3\times10^{-11}$ to $2\times10^{-7}\ \text{cm}^2/\text{s}$ |
| Equilibrium level $C_I^*$ | `Cstar.0=3.11e19 Cstar.E=1.58` | $1.7\times10^{13}\ \text{cm}^{-3}$ | $> 0$ | $2\times10^{13}$ to $1\times10^{17}\ \text{cm}^{-3}$ |
| Surface absorption, no growth | `/oxide Ksurf.0=1.204e-3 Ksurf.E=0.4392` | $2.2\times10^{-5}\ \text{cm/s}$ | $\ge 0$ | $2\times10^{-5}$ to $1\times10^{-2}\ \text{cm/s}$† |
| Increase during growth | `/oxide Krat.0=6.794e8 Krat.E=1.513` | 700× | $\ge 0$ | 1 to 2000×† |
| Trap density | `trap silicon total` | $2\times10^{18}\ \text{cm}^{-3}$ | $\ge 0$ | $10^{16}$ to $2\times10^{18}\ \text{cm}^{-3}$† |
| Extra interstitials per ion | `implant plus.n` | 0 | $\ge 0$ | ~1 for B; 2 to 4 for As |
| Dose where `{311}` defects form | `implant i311.thr` | $5\times10^{12}\ \text{cm}^{-2}$ | $\ge 0$ | ~$5\times10^{12}\ \text{cm}^{-2}$ |
| `{311}` release energy | `interst k311.0=9.6e15 k311.E=3.8` | 3.8 eV | $> 0$ | 3.6 to 4.0 eV |

- **Adjust `D` and `Cstar` as a pair:** Experiments tightly constrain the transport product $d_I C_I^*$, which controls dopant diffusion, but disagree by orders of magnitude on the individual factors, which mainly affect defect spreading speed. Whenever you raise one, lower the other by the same factor.
- **`plus.n`:** Starts near 1 because each substitutional ion displaces one silicon atom; heavier ions generate more excess interstitials. The quoted range comes from the Hobler–Moroz formula in TSUPREM-4 [2].
- **`i311.thr` and `k311`:** Taken from Stolk et al., who observed no `{311}` formation below $5\times10^{12}\ \text{cm}^{-2}$ and measured $3.8 \pm 0.2\ \text{eV}$ for dissolution [3].
- **Trap density:** Depends on wafer purity. Carbon acts as a strong interstitial trap, so low-carbon epitaxial silicon requires a lower trap density than Czochralski wafers.

## Oxidation Models

### How Fast Oxide Grows

`vertical`, `compress`, and `viscous` solve for oxidant diffusion inside the oxide, while the analytical formula models evaluate the same growth law directly. On a flat silicon surface, the growth rate follows the Deal–Grove law plus Massoud's thin-oxide enhancement:

$$
\frac{dx}{dt} = \frac{B}{A + 2x} + C\, e^{-x/L}
$$

- **Linear rate ($B/A$):** Governs thin oxides, where the interfacial reaction at the silicon surface is rate-limiting.
- **Parabolic rate ($B$):** Governs thick oxides, where oxidant diffusion through existing SiO₂ is rate-limiting.
- **Thin-oxide term ($C e^{-x/L}$):** Accelerates the first ~20 nm of growth. Applies to dry O₂ only.

Each nanometer of consumed silicon expands into 2.2 nm of SiO₂, so roughly 45 % of the grown oxide sits below the original silicon surface.

| `<100>` silicon at 1000 °C | $B$ | $B/A$ | Oxide after 60 min |
|---|---|---|---|
| Dry O₂ | $1.7\times10^{-4}\ \mu\text{m}^2/\text{min}$ | $7.5\times10^{-4}\ \mu\text{m}/\text{min}$ | 48 nm |
| Steam | $3.9\times10^{-3}\ \mu\text{m}^2/\text{min}$ | $1.3\times10^{-2}\ \mu\text{m}/\text{min}$ | 358 nm |

SUPREM-IV reproduces this analytical equation within 1.5 % from 900 to 1100 °C in both dry and wet ambients.

!!! note "Wet oxides are thinner since v0.48"
    The default parabolic rate $B$ for steam above 950 °C was refitted to wet oxides measured at RIT at 1000 and 1100 °C (350, 353, 494, and 651 nm), where the legacy constant ran 9 to 17 % too thick. All four now agree within 2.5 %. On blind checks not used in the fit, RIT's 102 nm oxide at 900 °C is 3 % thin and UCB CMOS161's 520 nm field oxide is 8 % thick (down from 25 % before). To reproduce pre-v0.48 wet thicknesses, add this card after `method`:

    ```text
    oxide wet par.l.0=283.333 par.h.0=7.00 par.h.e=0.78
    ```

### Growth-Rate Parameters

Each rate constant takes a prefactor and an activation energy. Suffix `.l` applies below the breakpoint temperature and `.h` applies above it.

| Parameter | Card | Default | Hard limit | Realistic range |
|---|---|---|---|---|
| $B$, dry | `oxide dry orient=111 par.h.0 par.h.e` | 12.87 µm²/min, 1.23 eV | $> 0$ | $1.7$ to $2.8\times10^{-4}\ \mu\text{m}^2/\text{min}$ at 1000 °C; 1.0 to 2.2 eV |
| $B/A$, dry | `oxide dry orient=111 lin.h.0 lin.h.e` | $1.04\times10^5\ \mu\text{m}/\text{min}$, 2.0 eV | $> 0$ | $7$ to $9\times10^{-4}\ \mu\text{m}/\text{min}$† at 1000 °C on `<100>`; 1.5 to 2.8 eV |
| $B$, wet, up to 950 °C | `oxide wet par.l.0 par.l.e` | 172.3 µm²/min, 1.17 eV | $> 0$ | $B$ within 20 %† |
| $B$, wet, above 950 °C | `oxide wet par.h.0 par.h.e` | 58.83 µm²/min, 1.057 eV | $> 0$ | $B$ within 20 %† |
| $B/A$, wet, above 900 °C | `oxide wet orient=111 lin.h.0 lin.h.e` | $2.95\times10^6\ \mu\text{m}/\text{min}$, 2.05 eV | $> 0$ | $B/A$ within 20 %† |
| `<100>` rate relative to `<111>` | `oxide orient=100 ori.fac` | 0.595 | $> 0$ | 0.46 to 0.6 |
| Thin-oxide rate $C$, `<100>` | `oxide dry orient=100 thinox.0 thinox.e` | 2.7 nm/min at 1000 °C | $\ge 0$ | 2 to 4 nm/min† at 1000 °C |
| Thin-oxide length $L$ | `thinox.l` | 6.9 nm (`<100>`) | $> 0$ | 6 to 8 nm |
| Pressure exponent of $B/A$ | `oxide dry l.pdep`, `oxide wet l.pdep` | 0.75 dry, 1.0 wet | $\ge 0$ | 0.7 to 1.0† |

- **Tune prefactors, not activation energies:** A single measured thickness determines one rate at one temperature. Adjust `thinox.0` for oxides below 20 nm and `lin.h.0` for thicker oxides.
- **Activation energies shift across temperature regimes:** Massoud et al. found a break near 950 °C (2.2 eV below and 1.0 eV above for $B$, and 1.8 and 2.8 eV for $B/A$ on `<100>` silicon [4]), whereas the built-in dry defaults use a single energy across the entire range.
- **Thin dry oxides:** Against Massoud's measured `<100>` curves (15 to 600 Å), the built-in dry defaults run too thin (22 % rms error at 800 °C, 16 % at 850 °C, and 5 to 8 % from 900 to 1000 °C). For thin gate oxides, source `suprem4/data/models/oxidation_massoud1985.mod` after `initialize`, which brings the rms error down to roughly 3 % (5 % at 1000 °C). That fit assumes a 15 Å starting oxide.
- **Leave internal constants alone:** Do not alter `henry.coef`, `theta`, or `alpha` on the `oxide` card. They are fixed physical constants or cancel inside the Deal–Grove formulation. (This `oxide` parameter `theta` is the oxygen density in SiO₂, unrelated to interstitial injection `theta.0`.)

Three additional physical effects modify the oxidation rate and are enabled by default:

| Effect | Example from SUPREM-IV |
|---|---|
| **Heavy doping** accelerates $B/A$ (Ho and Plummer [6]), strongest in n+ silicon at lower temperatures | 20 min at 900 °C on $2\times10^{20}\ \text{cm}^{-3}$ phosphorus: 27 nm vs. 9 nm dry; 164 nm vs. 52 nm wet |
| **Oxidant partial pressure**, set via `pressure=` or gas flows (`f.o2`, `f.n2`, etc.) | 10 % O₂ in N₂, 60 min at 1000 °C: 14 nm vs. 48 nm |
| **Chlorine enhancement** in dry O₂, set via `f.hcl=` | 3 % HCl, 60 min at 1000 °C: 62 nm vs. 48 nm |

### How the Oxide Moves

Because newly grown SiO₂ occupies 2.2× the volume of the silicon it consumes, it pushes existing oxide outward. The oxidation models differ in how they compute that mechanical displacement:

| Model | How the oxide moves | Oxidizes poly |
|---|---|---|
| `vertical` | Strictly vertical shift | No |
| `compress` | 2D compressible flow | **Yes** |
| `viscous` | 2D nearly incompressible viscous flow; optional stress coupling | No |
| `erfc`, `erf1`, `erf2`, `erfg` | Closed-form bird's beak formula | No |

The benchmark below compares these models on a LOCOS mask edge: 60 min in steam at 1000 °C with 20 nm pad oxide and 100 nm nitride.

| Model | Field oxide | Oxide 0.1 µm under mask | Oxide 0.2 µm under mask | Run time |
|---|---|---|---|---|
| `vertical` | 368 nm | 223 nm | 124 nm | 7 s |
| `compress` | 369 nm | 236 nm | 132 nm | 6 s |
| `viscous` | 368 nm | 241 nm | 130 nm | 8 s |
| `viscous` with stress | 369 nm | 152 nm | 82 nm | 38 s |
| `erfc` | 369 nm | 66 nm | 33 nm | 5 s |

- **Field oxide thickness is model-independent:** Choose the mechanical model for 2D edge geometry, not open-field thickness.
- **Stress dominates bird's beak length:** Without stress, `vertical`, `compress`, and `viscous` produce similar under-mask thicknesses; turning on stress-dependent kinetics shortens the beak sharply.
- **Formula models ignore nitride masks:** `erfc`, `erf1`, `erf2`, and `erfg` read the mask edge from `oxide mask.edge=` and starting thickness from `oxide initial=`, ignoring any nitride layer in the structure. Use them only for rough estimates.
- **Polysilicon oxidation:** `compress` is the only standard model that oxidizes polysilicon (growing 69 nm in 20 min of steam at 900 °C, while `vertical` and `viscous` leave poly untouched). The experimental [`eta`](#eta-diffuse-interface-oxidation) model also oxidizes polysilicon.

### Stress During Oxidation

At concave corners and underneath nitride masks, expanding oxide builds up compressive stress that retards further growth. With `method viscous`, enable stress-dependent kinetics on the `oxide` card:

```text
oxide stress.dep=t Vc=300 Vr=15 Vd=75 Vt=0
```

Three parameters then couple to local stress, where $\sigma_n$ is the stress normal to the silicon interface (negative in compression), $p$ is the hydrostatic pressure, and $\tau$ is the shear stress:

$$
k_s = k_{s0}\, e^{\sigma_n V_r/kT}, \qquad
D = D_0\, e^{-p V_d/kT}, \qquad
\mu = \mu_0\,\frac{\tau V_c/2kT}{\sinh\left(\tau V_c/2kT\right)}
$$

These govern the silicon interface reaction rate ($k_s$), oxidant diffusivity through oxide ($D$), and non-Newtonian Eyring oxide viscosity ($\mu$). Each activation volume $V$ controls sensitivity to stress.

| Parameter | Default | Hard limit | Realistic range |
|---|---|---|---|
| `Vc`, viscosity | 0 (off) | $\ge 0$ | 170 to 300 Å³ |
| `Vr`, surface reaction | 0 (off) | $\ge 0$ | 12 to 30 Å³ |
| `Vd`, oxidant diffusion | 0 (off) | $\ge 0$ | 6 to 75 Å³ |
| `Vt`, reaction, tangential stress | 0 (off) | $\ge 0$ | 0 |
| `Dlim`, max diffusion speedup in tension | 1.0 | $\ge 1$ | 1.0 to 1.2 |
| Oxide viscosity (`material oxide visc.0 visc.E`) at 1000 °C | $1.8\times10^{14}$ poise wet, $6.4\times10^{16}$ dry | $> 0$ | $10^{14}$ to $10^{15}$† wet, $10^{15}$ to $10^{17}$† dry |

- **Cost vs. fidelity:** Stress coupling is off by default; enabling it made the 60 min LOCOS test roughly five times slower (the table above used `Vr=15 Vd=25`).
- **Calibration strategy:** Hold `Vc` fixed and fit `Vr` and `Vd` to a measured SEM bird's beak. Published `Vr` and `Vd` values vary between TCAD tools because they absorb approximations in each tool's flow solver.
- **Reference defaults:** TSUPREM-4 uses `Vc=300 Vr=15 Vd=75 Vt=0` with `Dlim=1.2` [2].

### Numerical Settings

These `method` options trade accuracy against runtime without altering the underlying physics:

| Setting | Default | Advice |
|---|---|---|
| `grid.oxide` | 0.1 µm | Thickness of each newly grown oxide layer. Set to at most one-quarter of the final oxide; shipped CMOS decks use `0.02` to `0.05` |
| `oxide.rel` | `1e-6` | Relative velocity tolerance of the `viscous` flow solver. Shipped decks relax this to `1e-2` for speed |
| `oxide.gdt` | `0.25` | Maximum time step, expressed as a fraction of the time needed to grow one oxide layer |

## Experimental Models

Two models implement the formulations of C. Hollauer's Ph.D. thesis [7]. Both are off by default, **uncalibrated**, and unused by the shipped example decks. Use them to explore physical mechanisms rather than to predict production device characteristics.

Select them on the `method` card just like the standard models; each works independently of the other:

```text
method five.stream viscous
method two.dim eta
```

### `five.stream`: Dopant–Defect Pairs

The standard models assume dopants and point defects equilibrate instantaneously. `five.stream` tracks dopant–defect pairs as explicit species alongside substitutional dopants, interstitials, and vacancies (five species in silicon: $A$, $AI$, $AV$, $I$, and $V$). It reduces to `two.dim` in the dilute limit and to `full.cpl` under strong, fast pairing. At high concentrations and in short anneals, explicit pair kinetics reproduce phenomena that standard models miss, including phosphorus kink-and-tail diffusion (for example, $5\times10^{15}\ \text{cm}^{-2}$ P at 50 keV annealed 10 min at 900 °C reaches 0.289 µm at $10^{18}\ \text{cm}^{-3}$, compared with 0.192 µm in `two.dim`). It also adds:

- **Dislocation loops (`interst silicon sloop.0=... loop.dmin=... loop.cmin=...`):** Evolve from reversible `{311}` defects in high-damage regions and retain interstitials longer than `{311}` clusters.
- **Clusters and SPER defect clearing:** Adds phosphorus–interstitial clusters (`phosphorus silicon pcl.ac=...`), thermally dissolving boron clusters (`boron silicon cl.tau.0=...`), and clearing of stored interstitials inside silicon regrown by SPER after an amorphizing implant.

With built-in `modelrc` parameters, `five.stream` closely tracks `two.dim` (319, 384, and 701 nm in the [table above](#what-difference-it-makes)). Its dedicated parameter file turns `method five.stream` on when sourced after `initialize`:

```text
source <birdsbeak-tcad>/suprem4/data/models/five_stream.mod
```

With `five_stream.mod` loaded, the 800 °C TED depth drops to 297 nm. Set `plus.n=1` on the implants, and do not switch back to `two.dim` later in the same deck because the sourced parameter cards stay in force.

| Metric compared with measurements | `two.dim` (UCB deck values) | `five.stream` (`five_stream.mod`) |
|---|---|---|
| UCB CMOS161 N+ source/drain profile, error factor (1.00 = exact; fitted) | 1.48 | 1.33 |
| UCB CMOS161 P+ source/drain profile, error factor (blind for B `act.tau.0`) | 1.59 | 1.38 |
| UCB CMOS161 P+ sheet resistance (~80 Ω/sq measured) | 76 Ω/sq | 105 Ω/sq |
| PMOS threshold at 0.4 µm vs. UCB SPICE card (0 V body bias) | +2 mV | −26 mV |
| PMOS drain current at 0.4 µm, 1 to 4 V gate | −4 to +8 % | +4 to +14 % |

NMOS thresholds at 0.4 and 1 µm move 8 to 15 mV closer to the SPICE card, and low-temperature phosphorus TED (Keys 2001, 750 °C) improves from 35–43 nm to 21.7 nm rms. However, the PMOS degrades because `five_stream.mod` uses a 2.98 eV phosphorus diffusivity fitted to Keys' 750 °C anneal, which diffuses the channel implant too fast during the 850–900 °C gate oxidation. For that reason the shipped decks retain `two.dim`. Runtime is also 2× to 5× slower than `two.dim` on the 1D tests above.

### `eta`: Diffuse-Interface Oxidation

Standard oxidation models advance a sharp geometric line between silicon and SiO₂. In `eta`, silicon converts to oxide across a diffuse reaction layer (default width 5 nm) where oxidant diffusion, reaction, and volume expansion solve simultaneously on a finer local mesh, while SUPREM's sharp material interface follows the $\eta = 0.5$ contour. `eta` is 2D only; 1D structures fall back automatically to `vertical`.

Growth kinetics are derived from SUPREM's Deal–Grove $B$ and $B/A$, so flat wet growth matches within 1 %. On the 60 min LOCOS benchmark [above](#how-the-oxide-moves):

| Model | Field oxide | Oxide 0.1 µm under mask | Oxide 0.2 µm under mask | Run time |
|---|---|---|---|---|
| `eta` | 363 nm | 240 nm | 123 nm | 53 s |
| `eta` with stress | 335 nm | 96 nm | 41 nm | 86 s |

- **Polysilicon oxidation and gate lifting:** Grows 68 nm on polysilicon in 20 min of steam at 900 °C (matching `compress` at 69 nm). Unlike `compress`, which only consumes polysilicon, `eta` lifts the lower corner of a polysilicon gate as oxide expands beneath it.
- **Stronger stress retardation:** With stress enabled, `eta` slows growth more strongly than `viscous`, even in the open field (on a 120 min CMOS161 LOCOS cut with stress on, `eta` grows 563 nm vs. 634 nm in `viscous`, while finishing faster: 306 s vs. 554 s). Activation volumes have not been fitted for `eta`. Never set `Vr` or `Vd` without `Vc`. Stress is elastic-only and resets at each `diffuse` card without `continue`.
- **Reaction-layer width (`layer.width`):** Set on the `method` card (default `0.005` µm). Keep `layer.width` below one-quarter of the thinnest oxide separating polysilicon from silicon; SUPREM-IV warns if it is wider.

See `suprem4/doc/hollauer_models_20261227.md` and `suprem4/doc/five_stream_audit_20261227.md` for full validation logs and corrections to sign errors in the published thesis equations.

## Which Models the Example Decks Use

| Deck | `method` |
|---|---|
| `ucbcmos161`, `ucbcmos161_1d`, `ucbcmos161_3d`, `ucbcmos180`, `ucbcmos180_sti` | `two.dim viscous` |
| `rit_advcmos100` | `full.cpl viscous`, with Athena's default coefficients |
| `rit_advcmos2014` | `fermi vertical` |
| `rit_pmos150` | `fermi vertical`, switching to `two.dim vertical` from the boron drive-in onward |
| `rit_subcmos2014` | `fermi vertical`, switching to `viscous` for LOCOS field oxidation |
| `rit_siog_tft` | `fermi` (default `vertical`; no thermal oxidation steps) |
| `rit_finfet10nm`, `polito_finfet5nm`, `polito_nanosheet14nm` | 3D `process3d` flows (no SUPREM-IV `method` card) |

Decks running `method fermi` do not solve point-defect equations, so `theta.0` has no effect in them.

## Sources

The equations come directly from the SUPREM-IV source code, and the simulated benchmarks come from runs of the shipped binary. Unnumbered parameter ranges combine TSUPREM-4 defaults [2] with literature values compiled in `suprem4/doc/advanced_oxidation_models.md`. The $d_I$ and $C_I^*$ ranges compare SUPREM-IV and TSUPREM-4 defaults against [5], extrapolated from 920 to 1000 °C.

1. A. E. Michel et al., "Rapid annealing and the anomalous diffusion of ion implanted boron into silicon," *Appl. Phys. Lett.* 50, 416 (1987).
2. [Taurus TSUPREM-4 User Guide Z-2007.03](https://sites.ecse.rpi.edu/courses/S23/ECSE-6300/supplements/TSuprem4_Manual.pdf), Chapter 3 and Appendix A.
3. P. A. Stolk et al., "Physical mechanisms of transient enhanced dopant diffusion in ion-implanted silicon," *J. Appl. Phys.* 81, 6031 (1997).
4. H. Z. Massoud, J. D. Plummer and E. A. Irene, "Thermal oxidation of silicon in dry oxygen," *J. Electrochem. Soc.* 132, 2685 (1985).
5. S. Matsumoto et al., [Determination of diffusivities of Si self-diffusion and Si self-interstitials using isotopically enriched single- or multi-³⁰Si epitaxial layers](https://www.cambridge.org/core/journals/mrs-online-proceedings-library-archive/article/abs/determination-of-diffusivities-of-si-selfdiffusion-and-si-selfinterstitials-using-isotopically-enriched-singleor-multi30si-epitaxial-layers/004881138ACD51DE12621207B7D2700C), MRS Proceedings.
6. C. P. Ho and J. D. Plummer, "Si/SiO₂ interface oxidation kinetics: a physical model for the influence of high substrate doping levels," *J. Electrochem. Soc.* 126, 1516 and 1523 (1979).
7. C. Hollauer, [Modeling of Thermal Oxidation and Stress Effects](https://www.iue.tuwien.ac.at/phd/hollauer/), Ph.D. thesis, TU Wien (2007).
