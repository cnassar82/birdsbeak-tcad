# Meshing Strategy & Best Practices

If you come from classic Stanford SUPREM-IV.GS or commercial TSUPREM-4, meshing in Bird's Beak TCAD behaves differently. You no longer need to over-mesh a starting wafer to keep moving boundaries from tangling, nor pack 1 nm rows into the surface at step 1 just to get accurate MOSFET currents at the end. This chapter explains how Bird's Beak TCAD manages the process and device meshes, which parameters you still need to set in your deck, and proven starting values for 1D, 2D, 2.5D, and 3D flows.

---

## How Bird's Beak TCAD Differs from Classic SUPREM-IV

In classic SUPREM-IV.GS, you had to hand-craft the starting grid to anticipate every oxidation, etch, deposition, and junction, because the initial triangulation deformed directly and could tangle or invert. You also had to place nanometer-scale vertical spacing at the channel surface from the start if you planned to hand the mesh to a device simulator.

Bird's Beak TCAD changes four parts of that workflow:

1. **Exact boundary geometry core (`CDT` + `Mmg2d`).** Every deposition, etch, CMP planarization, oxidation, and silicidation updates exact material polygons and rebuilds or adapts a conforming mesh automatically. You do not need to over-mesh the starting grid just to survive LOCOS or spacer etchback.
2. **Automatic remeshing.** In 2D flows, SUPREM-IV automatically converts the initial `line` grid into a graded mesh after `initialize`, runs a material-aware regrid before non-oxidizing diffusions when thin-film barrier layering inserts more than 50 splits, and runs a refine-only doping-driven regrid after every diffusion of 30 minutes or more (never coarsening junctions).
3. **Automatic thin-film layering.** Before non-oxidizing diffusions, thin dielectric barriers such as gate oxide are automatically refined to at least `SUPREM4_THIN_FILM_LAYERS` (default `4`) vertex-aligned layers so dopants cannot leak numerically across a thin gate oxide.
4. **Separate device mesh (`regrid device`).** Before Genius runs, Wafer Fab automatically builds a separate device copy (`study-device-mesh.str`) with a structured first silicon row of **1 nm or less** under thin gate dielectrics. You do not need a 1 nm surface Y-grid at the start of your process deck just to get accurate MOSFET currents.

---

## Starting Grid Best Practices

### Vertical (Y) grid

Start fine enough to resolve implants and shallow junctions, then grade smoothly into the substrate. Keep the substrate deep enough to hold the wells and depletion regions (`10 µm` is standard for bulk CMOS):

```text
line y loc=0   spac=0.01  tag=top
line y loc=0.1 spac=0.025
line y loc=0.4 spac=0.08
line y loc=1.5 spac=0.25
line y loc=10  spac=1.5   tag=bottom
```

- **Surface (`y = 0`):** `0.01–0.015 µm` works well for most CMOS flows (`0.002–0.005 µm` for ultra-shallow 100 nm junctions; `0.015–0.02 µm` for deeper STI trenches or older micron-scale flows).
- **Channel / S/D region (`0.1–0.4 µm`):** `0.025–0.08 µm`.
- **Well / substrate (`1–10 µm`):** Coarsen to `0.25–2.0 µm` so you do not spend nodes in flat bulk silicon.

### Lateral (X) grid in mask decks

In a mask deck, keep `maskgrid` coarse and let `edge.spac` and `halo` place fine lines only where geometry or doping actually changes:

```text
mask name=NWELL   gds=1/0
mask name=PWELL   gds=2/0
mask name=ACTIVE  gds=3/0 edge.spac=0.05
mask name=POLY    gds=4/0 edge.spac=0.02 halo=0.35 halo.spac=0.02
mask name=NLDD    gds=5/0
mask name=PLDD    gds=6/0
maskgrid spac=0.1
```

- **Keep `maskgrid` coarse:** `0.1–0.5 µm` for 0.35–2 µm CMOS (`0.05 µm` for 100 nm CMOS, `2.5 µm` for 20 µm metal-gate PMOS).
- **Refine `POLY` edges and halo:** Put your finest `edge.spac` (`0.005–0.04 µm`) on `POLY`, and use `halo=` together with `halo.spac=` to extend a fine band across the channel and LDD/extension junctions without refining the rest of the wafer.
- **Refine `ACTIVE` edges:** Use `edge.spac=0.04–0.05 µm` for 2D LOCOS bird's beak. For Z–Y width cuts or 3D windows where the bird's beak is the focus, tighten it to `edge.spac=0.025 halo=0.35 halo.spac=0.035`.
- **Leave broad masks coarse:** Well, select, and contact masks rarely need tight `edge.spac`; leave it off or use `0.04–0.1 µm`.

---

## Controlling Mesh Size & Solver Speed

### Set a node budget (`method max.points=N`)

Long 2D CMOS flows with multiple oxidations and implants steadily accumulate points if left uncapped. Set `method max.points=` (also accepted as `max.nodes=`) near the top of a 2D deck:

```text
method two.dim viscous oxide.rel=1e-2 grid.oxide=0.02 max.points=6000
```

- **Typical values:** `6000–10000` for 2D CMOS flows (`9000–10000` for 100 nm CMOS or deep STI trenches; `20000–25000` when `keep.grid` is active or on wide 140–170 µm cuts). If `max.points` is omitted (and `SUPREM4_MAX_POINTS` is unset), the pre-diffusion budget defaults to `25000` points, while geometry updates fall back to `10000`.
- **Safety checks:** When the pre-diffusion budget triggers (more than 10% above `max.points`), SUPREM-IV coarsens flat regions with material-aware sizing. During geometry-core updates, the budget remesher accepts a coarsened mesh only when dopant inventory stays conserved within `1e-3` and silicon area within `0.1%`.
- **Temporary mask protection:** While photoresist or sacrificial titanium is on the wafer, the geometry-update cap is relaxed from `1.5×` to `2.5×` the budget so masked implants and salicide strips do not trigger an unwanted global remesh of the silicon.
- **Too low a limit costs accuracy:** If the run log prints `[point-budget]` at nearly every `diffuse` card, raise `max.points` (see [Keep the grid](#keep-the-grid-method-keepgrid)).
- Set `max.points=0` to disable the cap.

### Oxide spacing and viscous LOCOS convergence

- **`grid.oxide=`** sets the target element spacing inside growing oxides (`0.02–0.04 µm` for CMOS, `0.03 µm` for deep STI trenches, `0.05 µm` for wide bipolar). Too small a value inflates node count inside thick field oxides; too large a value under-resolves the bird's beak.
- **Viscous LOCOS:** Use `method ... viscous oxide.rel=1e-2` (relaxed viscous-flow Newton tolerance). If stress-dependent viscosity stalls near sharp nitride corners, add `oxide stress.dep=false`. It preserves the bird's beak shape while converging reliably.
- **Never use `method erfc` for masked LOCOS:** SUPREM-IV's analytical `erfc` model ignores nitride masks.

---

## Explicit `regrid` vs. `method keep.grid`

### When to use explicit `regrid`

Automatic remeshing handles most steps without manual intervention. There are three situations where placing an explicit `regrid` card in the deck pays off:

1. **Before a shallow implant into a wafer with widely spaced `line x` cards.** The automatic regrid after `initialize` turns a coarse tensor grid into near-equilateral triangles whose height under the surface matches the lateral spacing, regardless of what `line y` requested. Every mesh point takes the volume average of the implanted profile, so the total dose in each layer is exact on any mesh, but a profile thinner than an element is smeared across that element and ends up too deep. SUPREM-IV warns whenever silicon elements are more than twice as tall as the implant straggle. Refine before the implant:
   ```text
   regrid
   ```
   Depth at $10^{17}\,\text{cm}^{-3}$ after $10^{14}\,\text{cm}^{-2}$ implants (`pearson`), in nm:

   | Implant | Correct (fine rows, `keep.grid`) | Default, X lines 0.25 µm apart | Default, 0.05 µm | 0.25 µm with `regrid` first |
   | --- | --- | --- | --- | --- |
   | As 40 keV, bare silicon | 80 | **163** | 85 | 89 |
   | B 10 keV, bare silicon | 92 | **167** | 101 | 104 |
   | BF₂ 10 keV through 20 nm oxide | 14 | **82** | 23 | 17 |
   | B 100 keV, 1e13 cm⁻², bare silicon | 456 | 467 | 451 | – |

   Leave `hmax` off on a full wafer. `hmax` caps element size across the entire wafer, so `hmax=0.05` grew the UCB 0.16 µm and Sub-CMOS meshes to 38,000–60,000 points where a plain `regrid` uses 7,000–10,000. Once the mesh exceeds `method max.points`, SUPREM-IV coarsens the surface too and the shallow implant gets worse. If the straggle warning persists after `regrid` (for example, a deep implant into a very wide wafer), raise `max.points` and lower `hmax` gradually. Without the warning, do not add a precautionary `regrid`: for B 100 keV at $10^{14}\,\text{cm}^{-2}$ it worsened the junction depth (557 nm instead of 490 nm).

   A separate warning, `implant retained … of the requested dose`, means ions exited the simulation domain through the bottom of a thin substrate or the open sidewall of a tall gate or mask.

2. **After a thick field oxide when `method keep.grid` is on, or right after a shallow LDD/extension implant when `keep.grid` is off.** A thick LOCOS oxidation consumes fine surface rows; a single `regrid` right after the field oxide restores vertical resolution before the threshold implants (`decks/rit_subcmos2014`). If you run without `keep.grid` and follow a shallow LDD implant directly with a short RTA (shorter than the 30-minute threshold for automatic post-diffusion regrid), an explicit card such as:
   ```text
   regrid decades=0.5 hmin=0.005
   ```
   captures steep lateral and vertical junction gradients immediately. (Flows that switch on `method keep.grid` after the gate oxide, such as `decks/ucbcmos161` and `decks/ucbcmos180`, skip this extra `regrid` and rely on `POLY`'s `edge.spac` and `halo` instead.)
3. **At the end of a non-mask or thin-film flow.** A final `regrid` (as in `decks/rit_siog_tft`) produces well-conditioned triangles before device export.

### Keep the grid: `method keep.grid`

SUPREM-IV rebuilds the entire mesh automatically at three points in a 2D flow. `method keep.grid` switches all three off:

1. after `initialize`, when the `line` grid is converted into a graded mesh;
2. before a non-oxidizing diffusion, when thin-film barrier layering inserts more than 50 splits across films such as the gate oxide;
3. after every diffusion of 30 minutes or more, when the mesh is refined where doping changes steeply.

Every full rebuild interpolates doping onto new points, introducing a small copy error. `keep.grid` eliminates that interpolation drift, at the cost of disabling automatic refinement. It changes no physical models.

The following operations still modify the mesh while `keep.grid` is active:

- **`max.points`:** A mesh more than 10% above the budget is still rebuilt before the next diffusion, so set `max.points` high enough.
- **Explicit `regrid` cards:** Always execute on demand.
- **Oxidation, `deposit`, `etch`, and thin-film layering:** Add, move, and remove points locally.

**Switching on and off mid-flow.** `keep.grid` persists across subsequent `method` cards until you explicitly change it:

```text
# on
method keep.grid
# off again
method keep.grid=false
```

(`^keep.grid`, the legacy TSUPREM-4 boolean negation syntax, is rejected because `^` is parsed as exponentiation.) Turning `keep.grid` off does not immediately rebuild the mesh; the next automatic rebuild happens at one of the three triggers above. To force an immediate rebuild in either state, issue `regrid`.

#### Best practice

- **Most decks:** Leave `keep.grid` off and give `max.points` enough headroom.
- **A MOSFET whose threshold voltage or channel doping shifts when you nudge the grid:** Turn `keep.grid` on, raise `max.points`, and test against a perturbed grid using one of two patterns:
    - **From the first `method` card, with one `regrid` after the field oxide** (`decks/rit_subcmos2014`). Use this when a thick LOCOS field oxide grows before the channel implants.
    - **Right after the gate oxidation** (`decks/ucbcmos161`, `decks/ucbcmos180`), when the wells already agree across grids.
- **A wide uniform device that needs the same vertical grid in every column (such as a bipolar emitter):** Turn `keep.grid` on **before `initialize`**.

From the first card on, as in `decks/rit_subcmos2014`:

```text
method fermi vertical grid.oxide=0.04 max.points=25000 keep.grid
initialize boron conc=1e15 orient=100
# ... wells, field oxide ...
structure outfile=locos.str
regrid
# ... threshold implants, gate oxide ...
```

Why that single `regrid` matters: thermal oxidation consumes 0.44 µm of silicon for every 1 µm of oxide grown, taking the fine surface rows with it. With `keep.grid` active, nothing restores those rows, so the threshold implants and gate oxide would land on rows 25 nm or taller and the growing oxide would absorb too much boron. Conversely, without `keep.grid`, the automatic rebuild after `initialize` replaces the deck's 10 nm rows with 30–40 nm triangles, and a long oxidation then leaves too much phosphorus in the n-well.

After the gate oxidation, as in `decks/ucbcmos161`:

```text
diffuse time=40 temp=850 dryo2
method max.points=20000 keep.grid
```

Follow these rules when tuning `keep.grid` and `max.points`:

- **Check the log for repeated rebuilds first.** Open the process node log and search for `[point-budget]` and `auto regrid (thin film)`. If they appear at almost every `diffuse` step, your budget is too tight for the wafer and the channel doping is drifting slightly on every rebuild.
- **Raise `max.points` at the same time.** Raising the budget alone simply lets the mesh grow to the new ceiling. Check later `method` cards too: a smaller `max.points` or `max.nodes` further down in the deck brings the rebuilds back.
- **Refine before enabling `keep.grid`.** Make sure the mesh is already fine where junctions will form by setting `edge.spac` and `halo` on the gate mask. After any later shallow implant that needs extra resolution, add an explicit `regrid`.
- **Do not toggle `keep.grid` off just for a short oxidation.** Diffusions shorter than 30 minutes do not trigger an automatic post-diffusion rebuild anyway.
- **Do not sprinkle extra `regrid` cards as insurance.** Each rebuild interpolates the doping again. One `regrid` after a thick field oxide, before the channel implants, is justified; extra ones add copy noise.
- **Avoid setting `max.points` just below the post-layering node count.** Before a non-oxidizing anneal, SUPREM-IV splits thin gate oxides into at least four layers; on the Sub-CMOS wafers that raised the count from 10,000 to 28,000 points. Triggering a budget rebuild immediately afterward can produce very flat triangles, and one test wafer stalled there ("diffusion retry budget exhausted"). Read the point count in the run log and leave margin above it.
- **Verify with a perturbed lateral grid.** Re-run the wafer with a slightly shifted `maskgrid spac=` (for example `0.47` instead of `0.5`) and compare threshold voltages. If $V_T$ moves by more than about 20 mV, the mesh is still influencing the answer.

Sub-CMOS linear threshold spread across three lateral grids (`maskgrid spac=0.47`, `0.5`, and `0.53`):

| Setting | NMOS, 1 / 2 µm | PMOS, 1 / 2 µm | Run time, four devices |
| --- | --- | --- | --- |
| Automatic rebuilds, `max.points=10000` | 7 / 6 mV | 86 / 62 mV | 74–114 min |
| **`keep.grid` from the first card, `regrid` after the field oxide, `max.points=25000`** | 4 / 2 mV | 33 / 20 mV | 130–164 min |
| `keep.grid` from the first card, 10 nm rows down to 0.5 µm, no `regrid` | 3 / 4 mV | 43 / 126 mV | 143–194 min |

The PMOS is far more sensitive because its buried-channel threshold implant is a thin boron layer where $10^{11}\,\text{cm}^{-2}$ shifts $V_T$ by at least 70 mV. Notice that the third row was the best choice in a 1D column study and the worst on the full 2D wafer, so always validate grid settings on the full wafer.

Measured with v0.4 on the boron under the Sub-CMOS PMOS gate through the anneal after the poly implant, comparing two different meshes:

| Setting | Rebuilds | Difference between the two meshes |
| --- | --- | --- |
| `max.points=10000` | 17 | 2.7 % |
| `max.points=25000` | 12 | 0.9 % |
| `max.points=60000 keep.grid` | 0 | 0.8 %, of which 0.7 % was there before the anneal |

!!! warning "Oxides grown later stay coarse under `keep.grid`"
    With `keep.grid` enabled, a newly grown oxide can remain one element thick, making dopant uptake into the oxide mesh-dependent. On a flat test wafer (boron $2.6\times 10^{12}\,\text{cm}^{-2}$, followed by 20 min dry O₂ and 20 min N₂ at 1000 °C), the silicon retained 0.4% more boron than without `keep.grid` and 0.3% less than with four times finer rows. Adding a `regrid` afterward layered the oxide but shifted the silicon boron by 0.4% from the interpolation copy alone. Over wide columns or longer oxidations, the error can be larger.

---

## Steep Topography, Resist, and Etch Tricks

- **Planarized resist over poly and spacers:** Conformal `deposit photoresist thick=... divisions=...` works cleanly on flat or gently stepped wafers, but over tall polysilicon gates with steep sidewall spacers it can fold or pinch. Use `deposit photoresist file=resist_top.dat divisions=8` with a flat top-surface profile to model spin-coated resist cleanly (`decks/rit_subcmos2014`, `decks/rit_advcmos2014`).
- **Keep resist thicker than dry etch depth:** If you approximate a wet BOE etch with `etch oxide dry thick=1.5`, make sure the photoresist is thicker than the etch depth (for example, `1.8 µm` instead of `1.3 µm`) so the etch does not punch through the mask.
- **Clearing tall metal topography:** On tall final metallization steps, `etch aluminum mask=METAL1 invert top=-6` extends the etch box well above the highest aluminum feature so no stray slivers survive (`decks/rit_subcmos2014`).

---

## The Device Mesh Handoff (`regrid device`)

Genius does **not** solve on the process mesh. After the last process step, Wafer Fab automatically runs `regrid device`, writing `study-device-mesh.str` while keeping the raw process result `study-device.str` untouched:

- Boundaries and material interfaces keep their shape within `0.3 nm`, with their vertices re-spaced to `8 nm` (wider where the process mesh is wider), so the channel receives a consistent surface discretization regardless of how the process steps left it.
- Dopant profiles are transferred with inventory conserved.
- Thin gate dielectrics are layered.
- Silicon under thin gate dielectrics receives a structured layer of right-angled cells: a first row of 0.2 to 1 nm (`surf.first`, see below; 0.25 nm for a device with `quantum=`), growing by `1.3×` per row down to `surf.depth = 0.025` (25 nm; automatically extended to at least $2\times t_{\mathrm{ox}}$, capped at 250 nm, for thicker gate oxides). The structured layer extends 25 nm past the gate edges, and a polysilicon gate receives the same rows on its side of the dielectric. Optional `dpsi=` (V, default `0`) also refines junctions by the equilibrium potential step per element.
- A gate is recognized as silicon, polysilicon, or metal/silicide (aluminum, molybdenum, titanium, cobalt, nickel, `TiSi2`, `CoSi`, `CoSi2`, `NiSi`, or `NiSi2`, covering FUSI gates) facing silicon across at most `0.1 µm` of oxide or oxynitride. For a gate on a thicker dielectric, raise **Device mesh: thickest gate oxide (µm)** in **Settings** (`SUPREM4_DEVICE_GATE_OXIDE_MAX_UM`). If the run log prints `device surface layer: 0 points`, no qualifying gate was detected.

This handoff directly governs electrical repeatability. On raw process meshes (typically 2–6 nm first rows with obtuse triangles in the channel), linear transconductance can vary by more than 2× across grids. On the structured device mesh, that spread drops to roughly 2%, and the calibrated `IALM` surface-scattering parameters assume these rows.

### The first row follows the channel doping

An inversion layer is about $kT/(q\,E_s)$ thick at the threshold, $E_s$ being the field of the depletion charge at the silicon surface. `regrid device` takes this thickness as the first row, between 0.2 and 1 nm, and prints it in the run log (`device surface layer: 478 points, first row 0.217 nm (channel field 1.2 MV/cm)`):

| Channel doping (cm⁻³) | First row |
|---|---|
| up to about $2\times10^{17}$ | 1 nm |
| $10^{18}$ | 0.48 nm |
| $4.4\times10^{18}$ | 0.22 nm |
| above about $5\times10^{18}$ | 0.2 nm |

The doping is that of the process result, integrated down to the depletion depth, as the median along the gate. Set `surf.first=` (µm, at least 0.0001) on your own `regrid device` card to choose the row yourself. Up to v0.6.0 the row was always 1 nm. That held the whole inversion layer of a 100 nm NMOS, whose drive current came out 14 to 22 % too high.

You only need to write `regrid device` explicitly in a deck when exporting a structure directly from the command line.

### Contact Meshing for Silicides and Schottky Barriers

- **Heavily doped Schottky contacts ($N \ge 10^{19}\,\text{cm}^{-3}$):** Target vertical rows of **1–2 nm** in silicon immediately below the contact so the narrow tunneling depletion width is resolved. Genius bounds the boundary control-volume space-charge depth to the local depletion/Debye width and measures contact area strictly on the contact interface (excluding silicide sidewalls), which keeps contact resistivity within ~12 % between 0.5 and 1 nm rows and within ~4× out to 40 nm rows.
- **Lateral spacing under growing silicides:** Keep horizontal column spacing under a silicided source/drain or diode contact at **$\le 20\,\text{nm}$**. Over wide columns (for example `0.25 µm`), SUPREM-IV's silicide geometry pass can leave a coarse first silicon row (over 100 nm thick) below the reacted interface.
- **Ultra-fine contact rows ($<0.5\,\text{nm}$) at $\ge 10^{20}\,\text{cm}^{-3}$:** Floating-point rounding can keep Newton residuals near $10^{-13}$ (`DIVERGED_MAX_IT`) after the current has already converged; add `toler.relax=1e6` to the `METHOD` card in `genius/<device>.inp`.

---

## 2.5D & 3D Meshing Guidelines *(Experimental)*

- **2.5D extrusion (`layout/devices.json` `"extrude"` / **2.5D mesh…**):**
  - **Crop outer field oxide:** Set `crop_x` (for example `[1.5, 8.65]` in `decks/ucbcmos161` and `decks/ucbcmos161_3d`) to trim wide outer field-oxide margins so the 3D prism mesh concentrates on the active and contact regions.
  - **Z–Y width cuts:** Put a finer `ACTIVE` edge spacing and halo (`edge.spac=0.025 halo=0.35 halo.spac=0.035`) on the deck so the width cuts resolve the LOCOS bird's beak. Z planes are placed automatically: fine where the silicon surface drops (`dy_step`, default `0.02 µm`) and coarse in the flat channel center (up to `dz_max`, default `0.5 µm`).
- **Full 3D windows (`process3d` / **3D mesh…**):**
  - **Keep the window tight:** Every extra micron of window area multiplies the 3D column count and Genius memory footprint.
  - **Pick the right element mode (`"elements"`):** Use `"elements": "hybrid"` on wide planar 3D MOSFETs (`decks/ucbcmos161`, `decks/ucbcmos161_3d`); it re-triangulates the X–Z plane adaptively to material edges, surface height, and doping instead of carrying every fine mask line across the whole window, cutting prism count sharply. Compact FinFET and nanosheet windows (`decks/rit_finfet10nm`, `decks/polito_nanosheet14nm`) stay on the default `"elements": "prism"` with `follow: false` for exact vertical walls.
  - **Iterate coarse, validate fine:** Use **3D mesh…** in the **Electrical** view to crop the window or coarsen spacing while debugging, then tighten for final runs (which can take several hours and several GB of RAM on wide planar windows).

---

## Quick Reference: Starting Settings by Device Type

| Flow Type | `maskgrid` | Key `edge.spac` / `halo` | Surface Y `spac` | `grid.oxide` | `max.points` | Notes |
|---|---|---|---|---|---|---|
| **1D column** (`point`) | n/a | n/a | `0.005–0.01 µm` | `0.02 µm` | default | Very fast (seconds) |
| **2D CMOS (0.35–1.0 µm)** | `0.1–0.5 µm` | `ACTIVE 0.05`, `POLY 0.02` (`halo 0.35`) | `0.01 µm` | `0.02–0.04 µm` | `6000–25000` | Switch on `keep.grid` after gate oxide (`ucbcmos161`), or from start with one `regrid` after LOCOS (`rit_subcmos2014`) |
| **2D 100 nm CMOS** | `0.05 µm` | `POLY 0.005` (`halo 0.3, halo.spac 0.01`) | `0.002–0.005 µm` | `0.02 µm` | `9000` | Consider `mult.rot=4` on symmetric tilted self-aligned implants |
| **2D STI CMOS** | `0.1 µm` | `ACTIVE 0.05`, `POLY 0.02` | `0.015 µm` | `0.03 µm` | `10000` | `oxide stress.dep=false`, `etch nitride cmp` |
| **Wide Bipolar NPN** | `2.0 µm` | `BASE/EMITTER 0.25` | `0.02 µm` (to 2.5 µm) | `0.05 µm` | `26000` | Add `method keep.grid` before `initialize` for a uniform emitter |
| **2.5D / 3D planar MOSFET** *(exp.)* | `0.1 µm` | `ACTIVE 0.025` (`halo 0.35, halo.spac 0.035`) | `0.01 µm` | `0.02 µm` | `6000` | Set `crop_x` (2.5D) or `"elements": "hybrid"` (wide 3D) |
