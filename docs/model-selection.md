# Choosing Process Models

SUPREM-IV provides multiple physical models for **ion implantation**, **dopant diffusion**, and **thermal oxidation**, spanning fast analytical approximations through full point-defect, pair-diffusion, Monte Carlo, and diffuse-interface solvers. Picking the right combination for each step means balancing physical fidelity, numerical convergence, calibration maturity, and runtime.

This chapter gives you a practical decision guide so you can select the right model for every step of a flow. For governing equations and parameter ranges, see [Diffusion and Oxidation Models](diffusion-oxidation-models.md) and [Calibration Parameters](calibration-parameters.md). For card syntax, see [Process Modeling](process-modeling.md) and the [Command Reference](reference/commands.md).

## Quick Decision Matrix

| Flow or step | Implant | Diffusion | Oxidation | Why |
|---|---|---|---|---|
| **1D calibration column / quick sketch** | `dualpearson` (or `montecarlo` for channeling studies) | `two.dim` | `vertical` | Seconds per run; full OED and TED physics without 2D flow overhead |
| **Standard 2D LOCOS CMOS (0.25–1 µm)** | `dualpearson` (`plus.n` if modeling TED) | `two.dim` | `viscous` (`stress.dep=false`) | Validated on UCB CMOS161 and CMOS180; robust bird's beak convergence |
| **Long inert well drive-in** | `dualpearson` or `pearson` | `fermi` | `vertical` | Point defects stay near equilibrium; `fermi` matches `two.dim` and runs fastest |
| **Short RTA / ultra-shallow junctions (TED)** | `dualpearson` + `plus.n` (or `montecarlo`) | `two.dim` + `ted_boron.mod` (inert steps) | `vertical` | Captures channeling tail and `{311}` / boron-cluster transients |
| **Gate re-oxidation (oxidizing polysilicon)** | None | `two.dim` or `fermi` | `compress` | Only standard model that oxidizes polysilicon (`eta` also does, experimentally) |
| **Low-temperature TFTs (≤ 600 °C)** | `dualpearson` or `montecarlo` (damage on) | `fermi` | `vertical` | Dopants barely diffuse; SPER regrows amorphous silicon and activates S/D implants |
| **Complex shadowing, PAI, or custom crystal angles** | `montecarlo` | `two.dim` | `viscous` / `vertical` | Tracks full 3D cascades, dynamic self-amorphization, and sidewall re-entry |
| **Research: pair diffusion, EOR loops, diffuse oxidation** | `dualpearson` or `montecarlo` | `five.stream` *(exp.)* | `eta` *(exp., 2D only)* | Richer physics for studying mechanisms; slower and not yet calibrated across CMOS |

You can switch diffusion and oxidation models between `diffuse` cards with a new `method` card (for example, `method fermi vertical` for an inert drive-in, then `method two.dim viscous` for LOCOS), and choose the implant model independently on each `implant` card. Keep one caveat in mind: when you `source` a model file such as `five_stream.mod` or `ted_boron.mod`, its coefficient cards remain active for the rest of the deck.

---

## Ion Implantation Models

Select the implant model directly on each `implant` card (`gauss`, `pearson`, `dualpearson`, or `montecarlo`).

| Model | Physics captured | Channeling | 2D shadowing | Speed | Noise / Determinism | Calibration & maturity |
|---|---|---|---|---|---|---|
| `gauss` | 2-moment symmetric Gaussian ($R_p$, $\Delta R_p$) | None | Mask edge only (vertical) | Instant (ms) | Deterministic, smooth | Legacy / rough estimates |
| `pearson` | 4-moment Pearson-IV (skewness + kurtosis) | None (amorphous moments) | Tilt rotation + mask edge | Instant (ms) | Deterministic, smooth | Mature; misses crystal tails |
| `dualpearson` | Two Pearson-IV components (main peak + crystal tail) | Tabulated by ion, energy, dose, tilt, rotation | Tilt rotation + mask/gate shadowing | Instant (ms) | Deterministic, smooth | **Recommended default** for CMOS |
| `montecarlo` | Full 3D Binary Collision Approximation (ZBL + electronic stopping + diamond-cubic Si lattice) | Native crystal lattice, dynamic dose-dependent dechanneling | Exact 2D ray-surface shadowing & sidewall re-entry | Slowest (seconds, scales with `n.ions`) | Statistical tail noise; deterministic for fixed `mc.seed` | Newer; ideal for PAI, tilted shadowing, non-tabulated regimes |

### High-Level Differences and Trade-Offs

- **`gauss` vs. `pearson`:** Real ion implants in silicon are skewed (boron skews toward the surface at high energy; heavy ions skew deeper). `gauss` ignores skewness altogether and is only appropriate for quick sanity checks or hand-entered moments. `pearson` uses four moments (`sup4gs.imp`) and accurately models amorphous layers (oxide, nitride, polysilicon, resist), but in crystalline silicon it omits the channeling tail. Leaving out that tail makes downstream boron TED far too deep (for example, a 213 nm shift vs. 119 nm measured on an 800 °C anneal where `dualpearson` predicts 123 nm).
- **`dualpearson` (the everyday CMOS workhorse):** Superposes an amorphous main peak and a channeled tail fitted to SIMS data (Tasch 1989 for B/BF₂, University of Texas tables for P/As). It runs in milliseconds with noise-free tails, handles tilts (`angle=`) and wafer rotations (`rotation=`), and supports symmetric quad or twin implants (`mult.rot=N`).
  - *Energy limits:* Runs for B (10–500 keV), BF₂ (5–80 keV), P (10–750 keV), and As (10–300 keV). Below 15 keV (for B, BF₂, and P) and above 180 keV (for P and As), table rows are scaled from the nearest measured energy using TRIM ratios. Those extrapolated rows are reliable for the main peak (1–13 % rms) and approximate for the channeled tail. Implants outside the table abort with `ERROR: implant aborted` rather than extrapolating silently; B, P, and As abort below 10 keV because the amorphous table `sup4gs.imp` starts at 10 keV for those ions.
  - *Screen-oxide dechanneling (`dechannel=true` vs. `dechannel=false`):* By default, amorphous layers above silicon scatter part of the beam out of crystal channels using an analytical Lindhard–Meyer estimate. That estimate was never fitted to through-oxide profiles: for 45 keV B through 43 nm oxide it dechannels too aggressively (mean depth 117 nm, shallower than amorphous TRIM at 123 nm; `dechannel=false` gives 133 nm, close to crystal Monte Carlo at 136 nm), whereas for shallow 20 keV As/BF₂ extensions through 25 nm oxide the default matches Athena cross-sections well. Check sensitivity with `dechannel=false` whenever implanting light ions through a thick screen oxide.
- **`montecarlo` (Binary Collision Approximation):** Tracks thousands of 3D ion trajectories (`n.ions`, default `20000`) through the exact 1D or 2D mesh using ZBL screened-Coulomb nuclear scattering and velocity/impact-parameter electronic stopping.
  - *Where it shines:* Arbitrary ion, energy, tilt, and rotation combinations (including `<100>`, `<110>`, and `<111>` substrates); dynamic dose-dependent damage accumulation (`mc.damage=true`) that naturally saturates channeling and models Ge/Si/F pre-amorphization implants (PAI) coupled with SPER regrowth; explicit molecular dissociation of BF₂ into 1 B + 2 F (with fluorine contributing to `DAM`); and exact 2D geometric shadowing and vacuum re-entry around tall gates, spacers, and overhangs. Set `amorphous` to run a TRIM-like amorphous calculation without channeling.
  - *Trade-offs:* Expect seconds to tens of seconds per implant (proportional to `n.ions` and energy, OpenMP-parallelized and deterministic for a fixed `mc.seed`). Low-concentration tails carry Monte Carlo shot noise: keep `mc.split=true` (default trajectory splitting) and raise `n.ions` when tail smoothness governs junction depth or punch-through.
- **Damage, SPER, and TED hooks:** Every implant model conserves dose via control-volume averaging (although elements taller than $2\times$ the straggle smear profiles deep; see [Meshing Strategy](meshing.md)). Analytical models add SRIM-2013 vacancy damage (`sup4gs.dam`); `montecarlo` computes NRT Kinchin–Pease damage directly along each cascade. Set `plus.n` on an implant whenever a subsequent anneal needs transient-enhanced diffusion.

---

## Diffusion Models

Select the diffusion model on the `method` card (`fermi`, `steady`, `two.dim`, `full.cpl`, or `five.stream`). All five include concentration-dependent diffusivity ($n/n_i$, $p/n_i$), interface segregation, activation kinetics, and polysilicon active limits. They differ in how they treat silicon point defects (interstitials $I$ and vacancies $V$) and dopant–defect pairs.

| Model | Point defects solved | OED | TED | Relative speed | Stability & maturity | Best use case |
|---|---|---|---|---|---|---|
| `fermi` | Equilibrium ($C_I = C_I^*$, $C_V = C_V^*$) | No | No | Fastest (1×) | Very robust; mature | Inert anneals, well drives without oxidation, fast scoping |
| `steady` | Steady-state ($\partial C/\partial t = 0$) | Yes | No | Fast | Can fail on bare Si at start of oxidation | Legacy; prefer `two.dim` |
| `two.dim` | Transient $I$ and $V$ PDEs | Yes | Yes (with `plus.n`) | Moderate | Robust; **calibrated default** for CMOS | Oxidizing drive-ins, LOCOS, calibrated CMOS with OED/TED |
| `full.cpl` | Transient $I$, $V$ + dopant-pair defect flux | Yes | Yes (with `plus.n`) | Slower | Upstream parameters never fully extracted | Matching Silvaco Athena defaults (e.g. `rit_advcmos100`) |
| `five.stream` *(experimental)* | Explicit $A$, $AI$, $AV$, $I$, $V$ species + loops & clusters | Yes | Yes (with `plus.n`) | Slowest (2–5× `two.dim`) | Experimental, **uncalibrated**; stiffer in short RTAs | Studying kink-and-tail diffusion, EOR loops, P/B clustering |

### High-Level Differences and Trade-Offs

- **`fermi`:** Assumes interstitials and vacancies stay at thermal equilibrium everywhere. In purely inert anneals without implant damage, `fermi` produces the exact same profile as `two.dim` and `full.cpl` while solving fewer equations per node. Use it whenever neither oxidation nor post-implant TED matters: it is fast and rarely struggles to converge.
- **`steady`:** Drops the time derivative from the point-defect equations, assuming defects settle instantaneously. Because it retains no defect memory, it cannot model TED, and in 1D it can fail to converge at the start of oxidation on bare silicon (below 5 nm initial oxide). With the current multifrontal block-LU solver, `two.dim` replaces `steady` in almost every workflow.
- **`two.dim` (the calibrated CMOS standard):** Solves coupled transient PDEs for interstitials and vacancies, capturing both oxidation-enhanced diffusion (via `theta.0`, `theta.E`) and transient-enhanced diffusion (via `plus.n`, `{311}` defects, and boron clusters). It is the model validated across the UCB CMOS161 and CMOS180 benchmarks.
  - *OED vs. TED trade-off:* Built-in point-defect defaults (`modelrc`) are calibrated for oxidation (`theta.0=5.711`, `theta.E=0.70`), which makes boron TED several times too deep if you simply turn on `plus.n`. For accurate boron TED in inert post-implant anneals, source `suprem4/data/models/ted_boron.mod` (within 22 nm rms across 14 Michel 1987 anneals from 800–1000 °C). Because `ted_boron.mod` weakens OED by roughly 30 %, apply it only after oxidizing steps finish (as `decks/ucbcmos161/process.in` does from the LDD step onward).
- **`full.cpl`:** Feeds the flux of point defects carried by diffusing dopant pairs back into the $I$ and $V$ equations. Although physically closer to pair diffusion than `two.dim`, SUPREM-IV warns that its coupling parameters were never fully extracted from experiments. Use it primarily when reproducing legacy Athena setups (`decks/rit_advcmos100`).
- **`five.stream` *(experimental, uncalibrated)*:** Implements Hollauer's five-stream formulation (TU Wien) with Sentaurus-style defect extensions. Rather than assuming instantaneous pair equilibrium, it solves five explicit species in silicon: substitutional dopant ($A$), dopant–interstitial pairs ($AI$), dopant–vacancy pairs ($AV$), free interstitials ($I$), and free vacancies ($V$).
  - *What it adds beyond `two.dim`:* Reduces to `two.dim` in the dilute limit and to `full.cpl` under strong pairing, while natively capturing high-concentration **phosphorus kink-and-tail diffusion** (for example, $5\times10^{15}\ \text{cm}^{-2}$ P at 900 °C reaches 0.289 µm at $10^{18}\ \text{cm}^{-3}$ vs. 0.192 µm in `two.dim`), reversible `{311}`-to-**EOR dislocation loop** evolution (`sloop`, `loop.dmin`, `loop.cmin`), **phosphorus–interstitial clusters** (`pcl.*`), thermally dissolving **boron–interstitial clusters** (`cl.tau.*`), and post-SPER defect clearing in regrown silicon.
  - *Why it is not the default:* Runs 2–5× slower than `two.dim` and may require shorter time steps across steep clustering transients during short RTAs. Loaded with `suprem4/data/models/five_stream.mod` (`plus.n=1`), it improves UCB CMOS161 N+/P+ SRP profile shapes, low-temperature phosphorus TED (Keys 2001: 21.7 nm rms vs. 35–43 nm for `two.dim`), and NMOS thresholds. However, it shifts the 0.4 µm PMOS threshold by −26 mV (vs. +2 mV for `two.dim`), raises PMOS $I_D$–$V_{DS}$ by +4 to +14 %, and pushes P+ sheet resistance to 105 Ω/sq (measured ~80 Ω/sq). The main culprit is the file's 2.98 eV phosphorus diffusivity (fitted at 750 °C), which spreads the channel implant too fast during the 850–900 °C gate oxidation. Also, once `five_stream.mod` is sourced, do not switch back to `two.dim` later in the same deck because its parameter cards remain active.

---

## Oxidation Models

Select the oxidation model on the `method` card (`erfc`/`erf1`/`erf2`/`erfg`, `vertical`, `compress`, `viscous`, or `eta`). On a flat bare silicon wafer, `vertical`, `compress`, `viscous`, and `eta` follow the same Deal–Grove + Massoud growth kinetics (agreeing within 1–3 % on oxide thickness). Choose among them based on **2D bird's beak shape**, **stress coupling**, **polysilicon oxidation**, and **runtime**.

| Model | Mechanical / interface physics | Bird's beak | Oxidizes poly | Stress dependence | 1D / 2D | Typical LOCOS runtime* | Calibration & maturity |
|---|---|---|---|---|---|---|---|
| `erfc`, `erf1`, `erf2`, `erfg` | Closed-form analytical shape | Formula only (**ignores nitride**) | No | No | 2D | Fastest (~5 s) | Rough sketches only |
| `vertical` | Oxidant diffusion + purely vertical shift | No lateral flow | No | No | 1D & 2D | Fast (~7 s) | **Recommended** for planar oxides & 1D |
| `compress` | Oxidant diffusion + 2D compressible flow | Good (no stress) | **Yes** (consumes poly) | No | 2D (1D → `vertical`) | Fast (~6 s) | **Recommended** for poly re-oxidation |
| `viscous` | Oxidant diffusion + nearly incompressible viscous flow | Accurate; shortens with stress | No | Optional (`stress.dep=t`) | 2D (1D → `vertical`) | ~8 s (no stress) / ~38 s (stress on) | **Recommended default** for LOCOS / STI |
| `eta` *(experimental)* | Diffuse reaction layer (`layer.width`, 5 nm) + stress-coupled flow | Accurate; stronger stress shortening | **Yes** (consumes **and lifts** poly) | Optional (`Vc`, `Vr`, `Vd`) | 2D only (1D → `vertical`) | ~53 s (no stress) / ~86 s (stress on) | Experimental, **uncalibrated** |

*\*Measured on a 60 min, 1000 °C wet LOCOS test with 20 nm pad oxide and 100 nm nitride ([Diffusion and Oxidation Models](diffusion-oxidation-models.md#how-the-oxide-moves)). On a full 120 min CMOS161 LOCOS cut, `viscous` took 96 s (554 s with stress) while `eta` took 183 s (306 s with stress).*

### High-Level Differences and Trade-Offs

- **`erfc` / `erf1` / `erf2` / `erfg`:** Analytical formulas that shape an oxide step from manually specified `oxide mask.edge=` and `oxide initial=` values. They **ignore nitride masks** in your geometry. Never use them for real LOCOS flows.
- **`vertical`:** Solves oxidant diffusion and expands oxide strictly vertically. With no 2D mechanical solve, it is fast and numerically rock-solid, making it the right choice for flat gate oxides, pad oxides, screen oxides, and all `mode one.dim` flows. Avoid it wherever lateral flow around corners matters (LOCOS or trench liners).
- **`compress`:** Solves a 2D compressible elasticity/flow step. Without stress, its LOCOS bird's beak closely matches `viscous` (within ~5 nm on the 60 min test) at comparable speed. Its key advantage is that it is the **only standard model that oxidizes polysilicon**, making it the go-to choice for gate re-oxidation steps (note that it consumes the polysilicon boundary without lifting the lower gate corner upward).
- **`viscous` (the LOCOS standard):** Models growing oxide as a nearly incompressible viscous fluid.
  - *Stress off vs. stress on:* Stress-dependent kinetics (`oxide stress.dep=t Vc=300 Vr=15 Vd=75`) slow oxidation where oxide is compressed under a nitride mask, substantially shortening the bird's beak (oxide 0.2 µm under nitride drops from 130 nm to 82 nm on the 60 min test). Enabling stress makes LOCOS runs roughly 5× slower and can stall the Newton flow solver near sharp nitride corners. Most shipped CMOS decks therefore use `method two.dim viscous oxide.rel=1e-2` with `oxide stress.dep=false` for reliable convergence, fitting `Vr` and `Vd` only when calibrating directly against an SEM bird's beak cross-section.
- **`eta` *(experimental, 2D only, uncalibrated)*:** Implements Hollauer's diffuse-interface oxidation model (TU Wien). Instead of advancing a sharp Si/SiO₂ line directly, silicon converts to oxide across a thin moving layer (`layer.width`, default 5 nm) solved on a finer local band mesh, with SUPREM's sharp boundary tracked at $\eta = 0.5$ and growth rates derived directly from SUPREM's Deal–Grove $B$ and $B/A$ (matching flat growth within 1–3 %).
  - *What it adds beyond `viscous` and `compress`:* Oxidizes **both silicon and polysilicon**, and unlike `compress` it **lifts the polysilicon gate corner** as oxide grows underneath it (27 nm corner lift vs. 20 nm consumption-only in `compress` on a 950 °C poly gate test). It also uses a stress-softened viscosity (`Vc`) with a two-step mechanical solve that avoids the pressure lock-up of naive single-solve diffuse models; on long 120 min stress-coupled LOCOS runs, it actually ran faster than stress-coupled `viscous` (306 s vs. 554 s).
  - *Trade-offs and caveats:* Without stress, `eta` runs 2–7× slower than `viscous` depending on LOCOS duration, and about 4.5× slower than `compress` on poly re-oxidation. With stress enabled (`Vc`, `Vr`, `Vd`), it suppresses growth more strongly than `viscous`, even in the open field (563 nm vs. 634 nm on a 120 min LOCOS), and its activation volumes have not been calibrated against measured wafers. Follow three practical rules:
    1. **Never set `Vr` or `Vd` without `Vc`** (otherwise viscosity stays rigid and open-field growth stalls).
    2. **Keep `layer.width` at or below one-quarter of the thinnest oxide between poly and silicon** (smaller `layer.width` increases runtime).
    3. **2D only:** 1D structures automatically fall back to `vertical`. Stress is elastic-only (no nitride intrinsic or thermal stress) and resets at each `diffuse` card without `continue`.

---

## Practical Rules of Thumb

1. **Start calibrated, then explore.** Build and debug a new flow with `dualpearson` + `two.dim` + `viscous` (`stress.dep=false`) or `vertical`. Once geometry, masks, and contacts are verified, decide whether specific steps require `montecarlo` (PAI or complex shadowing), `compress` (poly re-oxidation), `ted_boron.mod` (inert post-implant RTAs), or experimental `five.stream` / `eta` studies.
2. **Check the mesh before blaming the physics.** A coarse starting grid under a shallow implant, repeated automatic regrids under a gate oxide, or `grid.oxide` set too large can shift junctions and $V_T$ more than changing physical models. Review [Meshing Strategy & Best Practices](meshing.md) and test with a slightly shifted `maskgrid spac=` whenever a threshold looks mesh-sensitive.
3. **Know what changes in 1D (`mode one.dim`).** All four implant models (`gauss`, `pearson`, `dualpearson`, `montecarlo`) and all five diffusion models (`fermi`, `steady`, `two.dim`, `full.cpl`, `five.stream`) run in 1D, while 2D oxidation models (`compress`, `viscous`, `eta`) automatically reduce to `vertical` growth.
4. **Keep experimental models separate from baseline predictions.** `five.stream` and `eta` are useful tools for investigating high-dose clustering, dislocation loops, poly gate lifting, and diffuse-interface stress, but neither is calibrated end-to-end across CMOS transistors yet. Always compare against `two.dim` / `viscous` baselines when interpreting results.
