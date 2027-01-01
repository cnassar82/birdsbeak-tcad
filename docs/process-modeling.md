# Process Modeling (SUPREM-IV)

Bird's Beak TCAD's process wizards generate standard SUPREM-IV input decks. This chapter walks through the deck syntax, supported materials, mesh controls, and physical models behind those cards so you know what each step does and when to adjust its defaults. For the complete card-by-card parameter table, see the [SUPREM-IV Command Reference](reference/commands.md); every card also has a plain-text man page in `suprem4/help/` (accessible interactively with `man <card>`).

## Deck Syntax and Shell Built-ins

SUPREM-IV decks are plain text files executed line by line:

- **Comments and reports:** Comments start with `#`. Report annotations start with `#|` (see [Project Reports](reports.md)).
- **Shell control statements:** `source <file>` includes a model file or sub-deck; `set name value` and `unset name` manage variables; `define` and `undef` define macros; `foreach var (v1 v2 ...) ... end` loops over parameter lists.
- **Inline expressions:** Parameter values accept arithmetic in parentheses, such as `time=(10+5)`.
- **Design of experiments:** `{{name=value}}` marks a DOE factor that the Wafer Fab substitutes before running (see [Design of experiments](wafer-fab.md#design-of-experiments)).
- **Mask decks:** `mask`, `maskgrid`, and `etch ... mask=` turn a single process deck into a mask-driven flow that the Wafer Fab renders for each device in a GDS layout (see [Mask-Driven Decks](mask-decks.md)).

## Materials

| Material | Deck name | Notes |
|---|---|---|
| Silicon | `silicon` | Crystalline substrate or film; `orient=100/110/111` on `initialize` |
| Polysilicon | `poly` | Gate electrodes; dopant activation capped by `act.poly` |
| Silicon dioxide | `oxide` | Thermal (grown) or deposited; also used for glass substrates |
| Silicon nitride | `nitride` | LOCOS oxidation masks and sidewall spacers |
| Oxynitride | `oxynitride` | Barrier and gate dielectric layers |
| Photoresist | `photoresist` | Temporary implant and etch masks; never remeshed into silicon |
| Aluminum | `aluminum` | Metallization |
| Titanium, TiSi₂ | `titanium`, `tisi2` | Self-aligned silicide (see [Silicide](#silicide)) |
| Cobalt, CoSi, CoSi₂ | `cobalt`, `cosi`, `cosi2` | Self-aligned cobalt monosilicide and disilicide (see [Silicide](#silicide)) |
| Nickel, NiSi, NiSi₂ | `nickel`, `nisi`, `nisi2` | Self-aligned nickel monosilicide and disilicide (see [Silicide](#silicide)) |
| Molybdenum | `molybdenum` | Sputtered metal gates (for example, low-temperature TFTs) |

## Initial Structure and Mesh

For practical guidance on grid sizing, node budgets, `regrid` versus `keep.grid`, and how Bird's Beak TCAD's geometry core differs from classic SUPREM-IV.GS, see [Meshing Strategy & Best Practices](meshing.md).

- **Initial grid:** `line x loc=... spac=... tag=...`, `line y ...`, `region <material> xlo=... xhi=... ylo=... yhi=...`, and `boundary exposed|backside ...` define the starting 2D tensor grid. Stack multiple `region` cards to build composite substrates such as a silicon film on glass (`decks/rit_siog_tft`). If no `boundary exposed` card is given, the top line is exposed by default.
- **Geometry core:** Always enabled. Deposition, etching, planarization, thermal oxidation, and silicidation update an exact polygon representation of every material boundary and rebuild or adapt the solver triangulation with **CDT** and **Mmg2d**. One sizing policy handles both sub-micron and wide devices: a global maximum element size derived from the structure dimensions, interface spacing governed by the semiconductor side, and an automatic aspect-ratio guard for thin, wide films.
- **Automatic regrid:** Before each diffusion step, the silicon mesh is refined (never coarsened) wherever dopant gradients exceed the mesh resolution.
- **Explicit `regrid`:** Performs a one-time adaptation of the entire mesh. Key options are `hmax` (largest element, µm; default `0.5`), `decades` (largest dopant change per element, $\log_{10}$; default `0.25`), `hmin` (smallest refinement size, µm; default `0`, meaning local finest), `hgrad` (neighbor size ratio; default `1.3`), `scale` (multiplies current sizes; default `1.0`), and `coarsen` (allowed growth factor in flat silicon; default `0`, off). Typical uses include conditioning the mesh once before device export (`regrid` in `decks/rit_siog_tft`), restoring fine surface rows after field oxidation (`regrid` in `decks/rit_subcmos2014`), or refining after shallow implants (for example, `regrid decades=0.5 hmin=0.005`).
- **Device mesh (`regrid device`):** Generates the device mesh that Genius solves on, preserving the exact geometry while inserting a structured silicon layer under thin gate dielectrics (`surf.first`, by default from the channel doping, 0.2 to 1 nm; `surf.depth`, default `0.025` µm / 25 nm; optional `dpsi` for equilibrium-potential refinement at junctions). The Wafer Fab runs `regrid device` automatically after every process run, so a deck only needs it for manual standalone exports ([Device Simulation](device-simulation.md#the-device-mesh)).
- **`remesh silicon|oxide|all`:** Rebuilds the selected material mesh through the geometry core.
- **Mesh point budget (`method max.points=N` / `max.nodes=N`):** Caps 2D mesh growth during long CMOS flows (default `25000`, also configurable via `SUPREM4_MAX_POINTS`). Coarsening is material-aware and guarded by strict conservation checks on dopant inventory ($\le 10^{-3}$) and silicon area ($\le 0.1\%$). Set `max.points=0` to remove the cap. While photoresist is present, the budget is relaxed so masked implants do not trigger an unwanted silicon remesh.
- **Keeping the line grid (`method keep.grid`):** Preserves the deck's `line` grid in silicon by disabling automatic regridding (the `max.points` budget and explicit `regrid` cards still apply). Use it when every vertical column must share a consistent grid, such as a bipolar emitter or a MOSFET channel after gate oxidation whose threshold voltage would otherwise drift across repeated remeshes (`decks/ucbcmos161`). Both `keep.grid` and `max.points` persist until changed by a later `method` card; `method keep.grid=false` turns it off. See [Keep the grid](meshing.md#keep-the-grid-method-keepgrid).
- **Thin-film layering:** Before every non-oxidizing diffusion, thin dielectric films (such as gate oxides) are subdivided to at least `SUPREM4_THIN_FILM_LAYERS` element layers (default `4`, configurable in **Settings**), vertex-aligned with the silicon interface, preventing numerical dopant leakage across the dielectric.

## Deposition and Etching

- **Conformal deposition (`deposit <material> thick=... divisions=... [space=...]`):** Adds a conformal film through the geometry core. `divisions` sets the number of element layers through the thickness; along the surface, the mesh follows the underlying topography, and `space` caps chord lengths only on rounded corners.
- **Planarized profile deposition (`file=<profile.dat>`):** Deposits up to an explicit top-surface contour rather than a uniform thickness (for example, spin-coated planarized resist in `decks/rit_advcmos2014/resist_top.dat`).
- **In-situ doped deposition:** Add `<impurity> concentration=...` to deposit doped polysilicon or a cold blanket silicon layer (for heated epitaxial growth with concurrent diffusion, use [`epitaxy`](#epitaxy)). Thick films in narrow columns are automatically subdivided so substrate doping does not smear into the deposited film.
- **Full-material strip (`etch <material> all`):** Removes every region of the named material.
- **Anisotropic etch (`etch <material> dry thick=...`):** Etches straight downward from the exposed surface (used for sidewall spacer etch-back).
- **Isotropic etch (`etch <material> isotropic thick=...`):** Performs a wet, omnidirectional etch inward from the exposed surface.
- **Geometric cuts (`left`/`right` and polygon etches):** `etch <material> left|right p1.x=... p1.y=... p2.x=... p2.y=...` and `etch <material> start x=... y=...` / `continue` / `done` cut arbitrary lines and polygons (mask decks generate these automatically).
- **Chemical-mechanical planarization (`etch cmp`):** `etch cmp y=...` removes every material above the plane `y`. `etch <material> cmp [overpolish=...] [selectivity=...]` stops on the top of `<material>`, lowering that plane by `overpolish / selectivity` (`selectivity=0` leaves the stop material untouched).

## Epitaxy

The `epitaxy` card grows blanket single-crystal silicon in 1D and 2D while optionally interleaving growth with thermal diffusion, matching the standard Silvaco Athena and TSUPREM-4 workflow:

```text
epitaxy [silicon] [thick=T] [rate=R] [time=MIN] [temp=C] [t.final=C] [t.rate=R] [max.dtemp=D]
        [boron|phosphorus|arsenic|antimony|gallium=C] [c.boron|c.phosphor|c.arsenic|c.antimony|c.gallium=C]
        [divisions=N] [dy=H] [steps=S] [space=H]
```

Common patterns:

```text
# Bipolar / BiCMOS buried-layer epi (TSUPREM-4 & process3d compatible syntax)
epitaxy silicon thick=2.0 phosphorus=1e16 time=20 temp=1050

# Silvaco Athena style: compute thickness from rate * time, use c.phosphor and dy
epitaxy time=15 temp=1050 rate=0.04 c.phosphor=5e15 dy=0.05

# Ramped epi growth (duration computed from temp -> t.final at t.rate)
epitaxy thick=0.5 temp=950 t.final=1050 t.rate=10 boron=1e15 steps=6

# Cold in-situ doped epi (no thermal diffusion)
epitaxy silicon thick=0.4 boron=2e16 divisions=10
```

- **Interleaved growth and diffusion:** When `time` (or `rate`) and `temp` are supplied, SUPREM-IV splits the growth into `steps` thin slices (default `8`, clamped in 2D so slices stay at least `5 nm` thick, and capped by `divisions` if fewer divisions are requested). Each slice deposits `thick / steps` of single-crystal silicon and runs the active `method` diffusion model for `time / steps` minutes. This captures buried-layer updiffusion into the growing film continuously rather than only after the full thickness is present.
- **Gas-phase surface equilibrium:** During each heated slice with an in-situ `boron`, `phosphorus`, `arsenic`, or `antimony` concentration, the diffusion step holds the growing silicon/gas boundary at `<species> gas.conc=<C>` so the in-situ dopant does not evaporate into an inert ambient while buried-layer species still out-diffuse normally. Undoped and gallium-doped epi use a `nitrogen` ambient.
- **Thickness, rate, and ramps:** Specify `thick` (µm) directly, or compute it from `rate` (µm/min) and `time` (min), or compute `time` from `thick / rate`. Linear temperature ramps follow the same `t.final`, `t.rate`, and `max.dtemp` rules as `diffuse`.
- **Vertical grid resolution:** Set `divisions` explicitly or give a target vertical spacing `dy` (µm). If both are omitted, SUPREM-IV chooses roughly one division per `0.1 µm` (at least `steps` divisions, capped at `32`).
- **Scope (2D vs. 3D):** In 1D and 2D SUPREM-IV, `epitaxy` grows blanket single-crystal silicon only. For selective growth on exposed crystal faces, crystallographic faceting (`r111`, `r110`, `r311`), or `sige`/`sic` alloys with misfit stress, see [3D Devices: Epitaxy](process-3d.md#epitaxy). Plain blanket `epitaxy silicon thick=... SPECIES=... time=... temp=...` cards are accepted identically in 1D, 2D, and 3D decks.

## Ion Implantation

For a side-by-side comparison of accuracy, runtime, and trade-offs across `gauss`, `pearson`, `dualpearson`, and `montecarlo`, see [Choosing Process Models](model-selection.md#ion-implantation-models).

- **Analytical distributions (`gauss`, `pearson`, `dualpearson`):** Run `implant <species> dose=<cm⁻²> energy=<keV> [gauss | pearson | dualpearson]`. Single-Pearson moments live in `suprem4/data/sup4gs.imp` and dual-Pearson channeling tables in `suprem4/data/sup4gs.dual`; high-energy B, P, and As moments (100–750 keV) and phosphorus in nitride come from SRIM-2013. Supported species include `boron`, `bf2`, `phosphorus`, `arsenic`, `antimony`, `fluorine`, and the additional impurities listed in the command reference. Dual-Pearson implants run for B (10–500 keV), BF₂ (5–80 keV), P (10–750 keV), and As (10–300 keV); outside the measured ranges, table rows are scaled with TRIM so the channeled tail is an estimate (`suprem4/doc/dual_pearson.md`). Any implant outside the table stops with `ERROR: implant aborted` (both `pearson` and `dualpearson` share the 10 keV floor of `sup4gs.imp` for B, P, and As).
- **Monte Carlo BCA (`montecarlo`):** Run `implant <species> dose=<cm⁻²> energy=<keV> montecarlo [n.ions=20000] [amorphous] [mc.seed=1] [mc.damage=true] [mc.split=true] [mc.temp=300]`. Tracks 3D ion trajectories through 1D or 2D meshes using ZBL screened-Coulomb nuclear scattering, electronic stopping, a diamond-cubic silicon lattice (`orient=100/110/111`, Debye thermal vibrations at `mc.temp`), exact 2D ray-surface shadowing with vacuum re-entry around gates and spacers, molecular dissociation of `bf2` (1 B + 2 F), and dynamic dose-dependent damage (`mc.damage`) coupled directly to SUPREM's `DAM` / `amorph.thr` / SPER framework. Pass `amorphous` for a TRIM-like amorphous calculation without channeling. Execution is OpenMP-parallelized and deterministic for a fixed `mc.seed`, and trajectory splitting (`mc.split`) reduces shot noise in deep tails. Standard options (`angle`, `rotation`, `mult.rot`, `plus.n`, `i311.thr`, `damage`, `dam.factor`) all work with `montecarlo` (`suprem4/doc/monte_carlo_implant.md`).
- **Screen-oxide dechanneling:** Amorphous layers above crystalline silicon scatter ions out of crystal channels in `dualpearson` (using an analytical Lindhard–Meyer estimate). Set `dechannel=false` on the `implant` card to disable it.
- **Dose conservation and mesh resolution:** Every mesh node receives the exact control-volume average of the implanted profile, conserving dose across arbitrary meshes. Vertical elements still need to be finer than the straggle to avoid smearing shallow profiles deep; SUPREM-IV prints a warning when element height exceeds twice the straggle ([meshing guide](meshing.md#when-to-use-explicit-regrid)).
- **Tilt, rotation, and symmetric multi-rotation:** `angle=<deg>` sets the beam tilt from vertical and `rotation=<deg>` sets the wafer twist. Dual-Pearson channeling tables are indexed by tilt and rotation, and masks and gates shadow tilted beams geometrically. `mult.rot=N` splits the dose evenly across `N` azimuths (`rotation + k·360°/N` for quad or twin implants) while preserving the channeling angles of each sub-implant.
- **Implant damage and amorphization:** Every implant accumulates lattice damage in `DAM` (Kinchin–Pease vacancies from SRIM-2013 in `suprem4/data/sup4gs.dam` for analytical models, or NRT cascade vacancies for `montecarlo`, multiplied by each ion's room-temperature survival and scaled by `dam.factor`, default `1`). Silicon exceeding `material silicon amorph.thr=` (default `1.15e22` cm⁻³) turns amorphous and its dopant becomes electrically inactive. `implant fluorine` deposits damage without adding a dopant species, enabling pre-amorphization implants (PAI).
- **Solid-phase epitaxial regrowth (SPER):** At the start of every anneal, amorphous silicon regrows from the underlying crystalline seed at the Olson–Roth velocity ($v = v_0 e^{-E/kT}$, set by `sper.v0=3.07e8` cm/s and `sper.E=2.68` eV, with lateral regrowth scaled by `sper.lat=0.5`), roughly 1 nm/s at 600 °C. Regrown silicon activates dopant immediately up to `spe.max` (`5e20` cm⁻³ for P, As, and Sb; `3e20` cm⁻³ for B). This captures low-temperature source/drain activation in flows such as glass-substrate TFTs where thermal diffusion is negligible.
- **Excess interstitials for TED:** `plus.n` sets the number of excess interstitials per implanted ion (default `0`), and `i311.thr` sets the dose threshold above which they are stored in `{311}` defects (default `5e12` cm⁻²).

## Diffusion and Temperature Ramps

- **Isothermal steps:** `diffuse time=<min> temp=<°C> <ambient>` runs a constant-temperature step in `nitrogen`, `argon`, `dryo2`, or `weto2`. Append `continue` to chain steps of a single furnace recipe; when temperature changes between chained cards, point defects and trapped interstitials adjust immediately to the new equilibrium while conserving excess interstitials from implants or oxidation.
- **Continuous temperature ramps:** Specify `t.final=<°C>` together with either `time=<min>` or `t.rate=<°C/min>`, plus an optional `max.dtemp=<°C>` (default `5 °C`), on a single `diffuse` card:
  ```text
  diffuse time=20 temp=800 t.final=1000 dryo2
  ```
  Diffusivities and oxide growth are integrated continuously along the linear ramp; point defects and trapped interstitials track equilibrium while implant excesses are conserved. Spike anneals are simply short ramps up and down (see `decks/rit_advcmos100`).
- **Furnace gas flows:** Instead of selecting a fixed ambient keyword, specify gas flow rates with `f.o2=`, `f.h2=`, `f.steam=`, `f.n2=`, `f.ar=`, and `f.hcl=` (in any consistent flow unit). SUPREM-IV computes oxidant partial pressures automatically, including pyrogenic steam ($2\,\text{H}_2 + \text{O}_2 \to 2\,\text{H}_2\text{O}$), and derives the chlorine enhancement from `f.hcl`; `pressure=` then specifies the total furnace pressure.
- **Solid-source predeposition:** `diffuse ... boron gas.conc=7.5e19` pins the exposed silicon surface to a fixed concentration during the step, while `diffuse ... phosphorus solid.sol` pins it to the dopant's solid solubility (modeling planar boron-nitride, phosphorus solid-source, or gas-phase predeposition). Following an inert predeposition with an oxidizing step works just as in a physical furnace.
- **Low-temperature skip:** Inert anneals below `SUPREM4_MIN_DIFFUSION_TEMP` (default `700 °C`, configurable in **Settings**) skip the diffusion PDE solve because dopants are immobile and Arrhenius rates underflow at sinter temperatures. Time still advances, and silicide growth, SPER regrowth, and low-temperature activation still execute (so a 650 °C silicide RTA and a 600 °C SPER activation both work normally). Oxidations and predepositions are never skipped. With `CoSi2` in the structure, inert anneals down to 500 °C are solved because boron and arsenic still diffuse through $\text{CoSi}_2$; a ramp that crosses 700 °C is split at 700 °C so the active silicon doping is preserved during the sub-700 °C portion.
- **Linear solver:** The coupled diffusion system is solved with a custom multifrontal block-LU sparse solver (one dense block per mesh node, AMD fill-reducing ordering, OpenMP assembly), falling back automatically to UMFPACK whenever the block solver does not meet its accuracy tolerance. Concentrations are transferred between remeshed grids in log space.

## Thermal Oxidation

- **Growth kinetics:** Deal–Grove kinetics for dry and wet O₂, extended with the Massoud thin-oxide enhancement in dry O₂, chlorine enhancement (`f.hcl`), heavy-doping Fermi-level enhancement, and crystal-orientation dependence.
- **Mechanical and flow models (set on `method`):**
  - `vertical`: fast 1D-vertical oxide expansion; use for planar gate oxides, pad oxides, and 1D columns.
  - `compress` and `viscous`: 2D mechanical flow models that form the LOCOS bird's beak. On nitride-masked LOCOS steps, leaving `oxide stress.dep=false` keeps the viscous solver robust and fast while still capturing the bird's beak.
  - `erfc` (`erf1`, `erf2`, `erfg`): analytical shape approximations only. Never use them for masked LOCOS because they ignore nitride masks in the geometry.
  - `eta` *(experimental, 2D only)*: diffuse-interface model where silicon converts to oxide across a thin moving reaction layer.
- **Polysilicon oxidation:** Among the standard models, only `method compress` oxidizes polysilicon (experimental `method eta` does as well). With `vertical` or `viscous`, only single-crystal silicon grows oxide during a re-oxidation step.

See [Choosing Process Models](model-selection.md) for a practical comparison of implant, diffusion, and oxidation models, and [Diffusion and Oxidation Models](diffusion-oxidation-models.md) for the underlying equations and parameter ranges.

## Silicide

Depositing a precursor metal (`titanium`, `cobalt`, or `nickel`) and running an inert anneal grows self-aligned silicide (salicide) wherever the metal contacts exposed silicon or polysilicon, consuming silicon and metal stoichiometrically (a 2 nm seed layer is inserted on exposed silicon/poly at metal deposition, and silicide growth executes before the low-temperature diffusion skip so 400–650 °C anneals run normally). Stripping unreacted metal (`etch titanium|cobalt|nickel all`) leaves silicide only over source, drain, and gate:

| Precursor | Silicide phase | Si consumed / nm metal | Silicide formed / nm metal | Kinetics & notes |
|---|---|---:|---:|---|
| `titanium` | `tisi2` | 2.27 nm | 2.43 nm | TSUPREM-4 linear-parabolic model ($D = 2.0\exp(-1.86\,\text{eV}/kT)\,\text{cm}^2/\text{s}$, Hung 1983; `decks/ucbcmos161`, 650 °C 15 s RTA gives 25.5 nm). |
| `cobalt` | `cosi` | 1.82 nm | 2.02 nm | Parabolic ($K_0 = 1.0\,\text{cm}^2/\text{s}$, $E_a = 1.9\,\text{eV}$, Lau 1978). No measured prefactor was found; this value satisfies the published lower limits (full reaction of 25 nm Co in 30 min at 450 °C and 15 nm in 30 s at 550 °C). |
| `cosi` → `cosi2` | `cosi2` | +0.90 nm/nm CoSi (3.64 nm total/nm Co) | 1.74 nm/nm CoSi (3.52 nm total/nm Co) | Starts once cobalt is consumed or stripped and $\text{CoSi}_2$ has nucleated: 60 s at 541 °C, 0.6 s at 600 °C ($E_a = 4.7\,\text{eV}$, Comrie 2013). Then parabolic ($K_0 = 2.0\,\text{cm}^2/\text{s}$, $E_a = 2.30\,\text{eV}$; van Gurp 1975, Appelbaum 1985). The top surface recedes by 0.12 nm/nm Co. |
| `nickel` | `nisi` | 1.83 nm | 2.22 nm | Parabolic ($K_0 = 0.256\,\text{cm}^2/\text{s}$ at $E_a = 1.55\,\text{eV}$, fitted to Demeulemeester 2013). |
| `nisi` → `nisi2` | `nisi2` | +0.824 nm/nm NiSi (3.66 nm total/nm Ni) | 1.635 nm/nm NiSi (3.63 nm total/nm Ni) | On crystalline silicon after nucleation: 60 s at 700 °C, 1 s at 800 °C ($E_a = 3.7\,\text{eV}$, Wong & Chua; override 60 s temperature via `SUPREM4_NISI2_TNUC`). On amorphous silicon (`DAM >= amorph.thr`) from 350 °C (Lien, Nicolet & Lau 1984). Then parabolic ($K_0 = 5\times 10^{-4}\,\text{cm}^2/\text{s}$, $E_a = 1.65\,\text{eV}$). Nickel films $\le 4.8\,\text{nm}$ form $\text{NiSi}_2$ directly from 350 °C with parabolic Ni-diffusion kinetics. |

### Typical salicide recipes

**Titanium salicide** (single-step reaction, as in `decks/ucbcmos161` and `decks/ucbcmos180`; a post-strip anneal is a no-op for growth once Ti is removed):

```text
deposit titanium thick=0.030 divisions=3
diffuse time=0.25 temp=650 nitrogen
etch titanium all
```

**Two-step cobalt salicide** (first anneal at 450–550 °C forms `CoSi`, selective strip removes unreacted `Co`, second anneal at 700–850 °C converts `CoSi` to `CoSi2`):

```text
deposit cobalt thick=0.015 divisions=3
diffuse time=0.5 temp=550 nitrogen
etch cobalt all
diffuse time=0.5 temp=700 nitrogen
```

**Nickel salicide** (low-temperature RTA at 400–500 °C forms low-resistivity `NiSi`, selective strip removes unreacted `Ni`; staying below ~700 °C avoids nucleation of higher-resistivity `NiSi2`):

```text
deposit nickel thick=0.010 divisions=2
diffuse time=0.5 temp=450 nitrogen
etch nickel all
```

### Split anneals, restarts, and dopants

- **Split anneals and `.str` restarts:** All five silicides share the same sub-nm growth carryover and metal-budget bookkeeping, so splitting an anneal into many short steps produces the same thickness (within 6 %). Restarting from a `.str` file preserves the unreacted metal budget even on masked 2D structures, but does not preserve sub-1 nm unmeshed carryover, nucleation incubation progress, or the $\le 4.8\,\text{nm}$ thin-nickel flag. Save checkpoints before the metal deposit or after the final silicide anneal when nucleation timing matters.
- **Dopants in Co and Ni silicides (snowplow push-out):** During growth, the silicide retains $C_{\text{Si}}/\text{Seg.0}$ (`modelrc`) and pushes the remaining dopant into the underlying silicon over an exponential decay length of 7 nm (configurable via `SUPREM4_SILICIDE_PUSH_NM`, `0` disables push-out). Total dopant dose is conserved per reacting semiconductor region, and oxide-isolated polysilicon gates are unaffected. Arsenic push-out at `NiSi` was fitted to SIMS profiles at 400 and 450 °C (Hoummada 2006). In anneals above 700 °C (or above 500 °C with `CoSi2`), dopants diffuse inside the silicide and exchange across the interface; boron diffusivity in `CoSi2` (Gas 1990) and `Si`/`CoSi2` segregation were benchmarked against measured out-diffusion (Berkeley ERL-96-36), while most other Co/Ni dopant entries in `modelrc` are estimates (`CoSi` copies `CoSi2`).
- **Dopants and limits in $\text{TiSi}_2$:** $\text{TiSi}_2$ keeps TSUPREM-4's growth rates (preserving calibrated `ucbcmos161`/`ucbcmos180` decks) and does not push dopants ahead during growth ($\text{Seg.0} \le 1$, dose conserved). In anneals above 700 °C, dopants diffuse inside $\text{TiSi}_2$ (TSUPREM-4 / Gas 1986) and exchange across the silicon interface (`Trn.0=1.667 cm/s`, `Trn.E=2.0 eV`, `Seg.0=0.3` for B, `0.8` for As/Sb, `1.0` for P). Not modeled: the C49→C54 phase transformation (700–850 °C), high-temperature agglomeration above ~850 °C, and slower reaction on heavily boron-doped silicon.
- **Implanting through silicides:** Analytical implant range tables have no entries for silicides; use `implant ... montecarlo` when implanting into or through a silicide layer (for example silicide-as-diffusion-source, SADS).

See [Model Validation](validation.md#10-silicides-and-schottky-contacts) and `suprem4/doc/silicide_literature_validation_20261230.md` for full literature comparisons.

## Point Defects, TED, Activation, and Interface Trapping

- **Diffusion models:** `method fermi` (equilibrium point defects), `method two.dim` / `full.cpl` (transient coupled interstitial and vacancy PDEs with OED and TED), `method steady` (steady-state point defects, no TED), and `method five.stream` *(experimental)*, which solves explicit dopant–defect pairs as independent species. See [Diffusion and Oxidation Models](diffusion-oxidation-models.md#diffusion-models).
- **Reversible `{311}` TED:** Configured on `interstitial` (`s311.0`, `s311.E`, `s311.rc`, or first-order release `k311.0`, `k311.E`) and triggered by `implant plus.n=... i311.thr=...`. For boron TED in inert anneals, source the fitted set in `suprem4/data/models/ted_boron.mod` ([Turning On TED](diffusion-oxidation-models.md#turning-on-ted)).
- **Boron–interstitial clusters (BIC):** Configured on `boron` (`cl.ac`, `cl.fac`, `cl.n`, `cl.mmax`, `cl.sh`, `cl.kex`, plus `cl.tau.0` and `cl.tau.E` in `five.stream`).
- **Activation kinetics:** `act.tau.0`, `act.tau.E`, and `act.thresh` on `boron`, `phosphorus`, `arsenic`, and `antimony` relax high-concentration active doping toward solid solubility during short RTAs.
- **Polysilicon active limit:** `act.poly` caps electrically active concentration in polysilicon to model grain-boundary segregation, reproducing gate depletion in C–V curves.
- **Interface trapping:** `trap.max` and the Oh–Ward kinetic parameters (`trap.h.*`, `trap.r.*`, `trap.cmax.*`) on `phosphorus` capture dose at the Si/SiO₂ interface. Setting `trap.max` on `boron` enables the corresponding three-phase boron interface trap model, whose trapped charge (`BTRP`) is exported to Genius as a spatially varying interface charge.

## Calibrated Model Defaults

- **Built-in `modelrc` defaults (`suprem4/data/modelrc`):** Loaded automatically at startup. These include the conserved intrinsic boron diffusivity (`boron silicon Dix.0=0.347 Dip.0=0.41 Dix.E=3.46 Dip.E=3.46`), the Fair–Tsai high-concentration phosphorus vacancy split (`Dvm.0=4.44 Dvm.E=4.00`, `Dvmm.0=44.2 Dvmm.E=4.37`, `Dim.0=Dimm.0=0`), the Ghezzo–Brown / TSUPREM-4 phosphorus diffusivity in SiO₂ (`phosphorus oxide Dix.0=7.23 Dix.E=4.44`), phosphorus surface evaporation (`phosphorus silicon /gas Trn.0=0.60 Trn.E=1.99`), Fair–Tsai wet/near-dry boron segregation (`Seg.0=89.7 Seg.E=0.64`), oxidation interstitial injection (`theta.0=5.711 theta.E=0.70`), the RIT-fitted wet parabolic oxidation rate (`oxide wet par.l.0=172.3 par.h.0=58.83 par.h.e=1.057`), activation kinetics (`act.tau.0=4e-15` P, `2e-15` B, `act.tau.E=4.0`, `act.thresh=1e20` P, `1e19` B), polysilicon active limits (`act.poly=1.35e19` P, `4e19` B), and the SRIM damage and SPER parameters listed above.
- **Legacy snapshot `calibrated_2026.mod`:** Still selectable in the **Starting structure** wizard (`Model set: Calibrated 2026 (CMOS161)`) for backwards compatibility with older decks. Because `modelrc` already carries the phosphorus vacancy split, activation kinetics, and poly active limits, sourcing `calibrated_2026.mod` mainly switches on `method two.dim` and rolls boron segregation and OED back to the earlier December 3, 2026 values (`Seg.0=875 Seg.E=0.91`, `theta.0=0.35 theta.E=0.5481`). For new decks, rely on the built-in `modelrc` defaults (`SUPREM-IV defaults` in the wizard), set `method two.dim` explicitly, and override only the process-specific parameters you need (such as `act.poly`, `trap.max`, or TED cards; see `decks/ucbcmos161/process.in`).

[Calibration Parameters](calibration-parameters.md) documents each calibrated card in detail, including its equation and realistic parameter range. [Model Validation](validation.md) summarizes how the calibration performs against literature and measured wafers.

## Outputs

- `structure outfile=<name>.str` writes a structure checkpoint that feeds the Viewer, 1D/2D measurements, report figures, and Genius device export.
- `select`, `print.1d`, `plot.1d`, and `plot.2d` inspect or tabulate solution fields along cuts directly from inside a deck.
