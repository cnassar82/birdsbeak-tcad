# 3D Devices (process3d)

!!! warning "Experimental"
    3D process and device simulation is newer and less validated than the 2D flow. Always check a new 3D device against measured data or a 2D cut before trusting its electrical numbers.

Use `process3d` when no single 2D cross-section can represent your structure: a FinFET, a gate-all-around nanosheet, or the corner of an isolation edge. For a planar transistor, a 2D cut is much faster and more thoroughly validated, and a [2.5D device](wafer-fab.md#25d-wafers-experimental) already captures most narrow-width effects.

A 3D device runs the **same `process.in` mask deck** as 1D and 2D devices. What selects the 3D engine is its entry in `layout/devices.json`: a rectangular `window` on the GDS cell instead of a `cut`. You can draw the window interactively in **Devices…** ([Wafer Fab](wafer-fab.md#3d-wafers-experimental)).

This chapter covers how `process3d` represents 3D geometry, the 3D-only process cards (`epitaxy`, sideways `undercut` etch, and `stress`), a worked gate-all-around nanosheet flow, 3D device meshing for Genius, and practical debugging tips.

## Your first 3D device

1. Open **Examples…** and pick **RIT 10 nm node FinFET (3D)** (`rit_finfet10nm`), a complete working 3D flow.
2. Click **Run wafers**. 3D jobs run one at a time by default (controlled by **3D jobs, all decks** in the DOE panel).
3. Click any 3D node and choose **Show the structure** to inspect the wafer at that checkpoint. Cut planes work as in any 3D view.
4. Once the final process cell finishes, Wafer Fab meshes the structure for Genius and starts the electrical tests automatically.

When building your own 3D flow, start with a tight window and a coarse column grid. Verify the 3D geometry first, then refine for electrical accuracy.

## How the wafer is described

`process3d` divides the GDS window into a 2D grid of vertical columns (viewed from above). Each column stores a stack of material layers with exact floating-point thicknesses, so a 1 nm gate oxide remains exactly 1 nm thick regardless of vertical grid spacing. Lateral shapes across the wafer are resolved only as finely as the column grid, so **vertical walls, fins, and spacers need fine columns, whereas flat blanket films do not**. Empty space created under an overhang (such as a released nanosheet channel) is represented as a layer called `gas`.

| Setting | What it controls |
|---|---|
| `maskgrid spac=0.0025` | Maximum column width (µm) in open regions |
| `mask … edge.spac=0.0005` | Column width (µm) placed at that mask's edges |
| `mask … film=0.022` | Extra column lines at the outer face of a sidewall film (requires `edge.spac=`). Pass comma-separated thicknesses (inner film first) for a gate stack or a spacer that later acts as a hard mask |
| `maskgrid … symmetric=xz` | Mirrors the column grid about the window center (`x`, `z`, or `xz`), placing a line on the symmetry plane so you can simulate half a device (`half_z`). Mask edges must be mirror-symmetric (and `left.spac` must equal `right.spac` for `x`) |
| `line y loc= spac=` | Sets the wafer depth range and background vertical cell spacing |

2D-only cards such as `method`, `regrid`, `print.1d`, and `plot.2d` are ignored in 3D. Any other process card that `process3d` cannot simulate is skipped and reported in the run log, so always read the log once when bringing up a new deck.

## Cards for 3D devices only

In Wafer Fab, the **+** menu of any cell offers these cards under **Epitaxy / Stress / Sideways etch (3D devices)**. Analytic junctions use the [`doping` card](mask-decks.md#mask-card-reference).

### Epitaxy

```text
epitaxy silicon|sige|sic thick=T [ge=X] [c=X] [SPECIES=C] [r111=R] [r110=R] [r311=R] [channel=110|100] [nonselective|nopoly] [poly.rate=R] [time=MIN temp=C [steps=N]]
```

Grows crystalline silicon, SiGe, or Si:C on every exposed crystal surface, including vertical sidewalls and the undersides of overhangs. Blanket `epitaxy silicon ...` cards (without faceting or alloys) also run natively in 1D and 2D SUPREM-IV ([Process Modeling: Epitaxy](process-modeling.md#epitaxy)), while selective growth, crystallographic facets, and `sige`/`sic` alloys are 3D-only.

```text
epitaxy sige thick=0.008 ge=0.3                              # one layer of a Si/SiGe stack
epitaxy silicon thick=0.018 phosphorus=2e21 r111=0.75        # faceted source/drain, doped in situ
epitaxy silicon thick=2 phosphorus=1e16 time=20 temp=1050    # blanket film with concurrent anneal
```

- **`thick`** (µm): Growth thickness on a flat `(100)` surface.
- **`ge`, `c`**: Alloy mole fractions (`0` to `1`). `sige` requires `ge > 0`, `sic` requires `c > 0`, and `silicon` takes neither.
- **`SPECIES=`**: In-situ dopant concentration in cm⁻³ (`boron`, `phosphorus`, `arsenic`, or `antimony`, such as `boron=2e20`).
- **`r111`, `r110`, `r311`**: Facet growth rates relative to `(100)` on a `(100)` wafer (`channel=` sets the crystal direction of the window X axis, default `110`). For example, `r111=0.4` produces the diamond profile on a fin. If no facet rates are given, growth is conformal; if `r111` or `r311` is set without `r110`, `r110` defaults to `1`.
- **`nonselective`, `nopoly`, `poly.rate`**: By default, crystal grows on exposed crystal and `poly` also grows on exposed `poly`. Add `nopoly` to suppress growth on exposed `poly`, or `nonselective` to grow `poly` on all exposed non-crystal solids (dielectrics, poly, metals) at relative rate `poly.rate` (default `1.0`).
- **`time` (min), `temp` (°C), `steps`**: Anneals the wafer while the film grows (`time` and `temp` must be given together; `steps` splits the growth/anneal cycle into 1–8 increments, default `4`), letting buried layers diffuse up into the epi.

There is no reactor transport model: pattern loading effects and temperature-dependent growth rates are not simulated. SiGe and Si:C diffuse, segregate, and oxidize using silicon kinetics, and Ge does not interdiffuse.

### Sideways etch

```text
etch MATERIAL isotropic thick=T undercut
```

Starts from **every** exposed face of `MATERIAL` that touches ambient gas: sideways into a superlattice stack, underneath a hard mask, and inside buried gaps. Only `MATERIAL` is removed; layers above it remain suspended over a `gas` cavity.

```text
etch sige isotropic thick=0.005 undercut    # recess SiGe for inner spacers
etch sige isotropic thick=0.013 undercut    # release 22 nm wide sheets (> half width)
```

How 3D etch modes compare:

| Card | What it removes |
|---|---|
| `etch M dry thick=T [mask=NAME]` | Straight down from exposed top surfaces, up to depth `T` (optionally limited to `mask=NAME`) |
| `etch M mask=NAME` | The entire exposed top run of `M` inside the mask openings |
| `etch M all` | Every top run of `M` exposed from above (buried layers are kept with a log warning) |
| `etch M isotropic thick=T [mask=NAME]` | From the top surface only; follows surface steps, but does not reach under overhangs |
| `etch M isotropic thick=T undercut` | From every exposed face of `M`, sideways and inside cavities |
| `etch M cmp` / `etch cmp y=Y` | Planarizes everything above the top of `M` (with optional `overpolish=` / `selectivity=`) or above plane `y=Y` |

`undercut` cannot be combined with `mask=`. Pattern a resist or hard mask first, just as in a physical process.

### Stress

```text
stress [MATERIAL=PA] [relax=R] [channel=110|100] [spac=S]
```

Brings the wafer to linear elastic mechanical equilibrium on its current geometry (valid on `(100)` wafers). Each `stress` card incorporates the lattice misfit of any SiGe or Si:C grown since the previous `stress` card, plus any biaxial intrinsic film stress you specify, and solves for the 3D stress tensor everywhere.

```text
stress channel=110                # after source/drain epitaxy
stress                            # again once the dummy gate is removed
stress nitride=1e9 channel=110    # nitride liner with 1 GPa tensile stress
```

- **Where to place it:** Put one `stress` card right after source/drain epitaxy and a second after removing the dummy gate. Material etched away between two cards releases its load, transferring additional stress into the channel.
- **`MATERIAL=`**: Intrinsic biaxial film stress in Pa (tension positive) applied to layers of that material deposited since the last `stress` card.
- **`relax`**: Fraction of alloy lattice misfit lost to dislocations (`0` to `1`, default `0`), applied to alloys newly added on that card. `process3d` does not predict dislocation relaxation; supply a measured value (for example, from XRD).
- **`channel`**: Crystal direction of the window's X axis (`110` default, or `100`). Must stay consistent across all `stress` cards in a run.
- **`spac`** (µm): Vertical grid spacing of the structured elasticity mesh.

The Viewer displays the six tensor components as `Stress xx[GPa]`, `Stress yy[GPa]`, `Stress zz[GPa]`, `Stress yz[GPa]`, `Stress xz[GPa]`, and `Stress xy[GPa]`. Stress transfers automatically into Genius with the device mesh, where it shifts band edges and modifies carrier mobility ([Device Simulation](device-simulation.md#stress)).

The solver is purely linear elastic (no plasticity, thermal mismatch, or dislocation generation). Thick high-Ge films relax in hardware, so **without `relax`, treat simulated channel stress as an upper bound**. In a FinFET benchmark with a pure Ge source/drain, simulated channel stress came out roughly four times higher than a published reference simulation; the cause of that discrepancy is not yet settled.

## Worked example: a gate-all-around nanosheet

![A nanosheet transistor after four process steps, cut along the channel and across the gate](images/process3d-nanosheet.png)

The shipped `decks/polito_nanosheet14nm` example builds three 7 nm thick, 22 nm wide silicon nanosheets separated by 8 nm sacrificial SiGe layers. Here are the key steps that distinguish it from a FinFET:

**1. Grow the Si/SiGe superlattice** (repeat this pair three times), then pattern the fin stack with `dry` etches:

```text
epitaxy sige thick=0.008 ge=0.3
epitaxy silicon thick=0.007 boron=1e15
```

**2. Recess the source/drain and form inner spacers.** After `dry` etches cut through the stack beside the dummy gate:

```text
etch sige isotropic thick=0.005 undercut
deposit nitride thick=0.02
etch nitride all
```

The nitride deposition must **completely fill** the 5 nm SiGe recess before `etch nitride all` clears the open sidewalls. A thinner film would leave residual nitride on the exposed ends of the silicon sheets, insulating them from the source/drain epitaxy.

**3. Regrow the source/drain** selectively from the sheet ends:

```text
epitaxy silicon thick=0.018 phosphorus=2e21 r111=0.75
```

**4. Strip the dummy gate and release the sheets:**

```text
etch poly all
etch oxide mask=GATE
etch sige isotropic thick=0.013 undercut
```

**5. Deposit the replacement metal gate.** Conformal `deposit` coats every surface reachable by ambient gas, including the undersides of suspended sheets:

```text
deposit oxide thick=0.001
deposit hfo2 thick=0.001
deposit tungsten thick=0.05
```

Use `deposit oxide` here rather than an oxidizing `diffuse`: thermal oxidation in `process3d` does not run inside buried gaps.

## The device mesh

After `process3d` finishes, `process3d.device` builds the 3D Genius mesh according to the device's `"mesh3d"` object in `layout/devices.json`. You can edit most of these settings interactively via **3D mesh…** in Wafer Fab's **Electrical** view; `half_z` and `top_cap` are set directly in `layout/devices.json` under `"mesh3d"` (and are preserved whenever you save the **3D mesh…** dialog).

Recommended starting settings for thin fins and nanosheets (as used in `rit_finfet10nm` and `polito_nanosheet14nm`):

| Setting | Starting value | In **3D mesh…**? | Why |
|---|---|---|---|
| `follow` | `false` (`no` in dialog) | Yes | Uses flat Y levels so vertical fin/sheet walls and gate films stay exact (default `true` follows sloped planar/LOCOS silicon surfaces) |
| `active_mask` | `FIN` or `MANDREL` | Yes | Names the mask drawn over active silicon (default `ACTIVE`) so the mesher locates the channel |
| `h_surface` | `0.0005–0.0007` µm | Yes | Vertical spacing at silicon surfaces and gate dielectrics (default `0.001` µm) |
| `h_field` | `0.0025–0.003` µm | Yes | Largest vertical spacing above the surface and down to `field_depth` (default `0.02` µm) |
| `field_depth` | Fin or stack height (+ ~0.02 µm) | Yes | Keeps fine `h_field` spacing down to the lowest sheet or fin base |
| `depth` | `0.12–0.25` µm | Yes | Silicon depth kept below the **highest active silicon surface** (default `2.5` µm). Must include any raised source/drain and the full stack so the bottom body contact cannot short to the drain |
| `half_z` | `true` | `devices.json` only | Cuts node count in half by meshing the lower half of Z. Requires a mirror-symmetric device and `maskgrid symmetric=` |
| `top_cap` | `0.005–0.008` µm | `devices.json` only | Trims the gate metal that far above the active silicon surface so unused top metal does not add nodes |

Additional `mesh3d` options useful on wider planar 3D MOSFETs (`decks/ucbcmos161_3d`):

- **`elements`**: `"prism"` (default, exact box-split prisms; best for compact fins and nanosheets) or `"hybrid"` (adaptively re-triangulates the X–Z plane to material edges, surface height, and doping; cuts node count sharply on wide planar MOSFET windows).
- **`h_bulk`** (default `0.2` µm), **`ratio`** (default `1.25`), and **`crop_x` / `crop_z`** (`[low, high]` in window coordinates) control bulk coarsening and window cropping.

If the mesher raises `half_z: the structure is not mirror symmetric`, look for a one-sided tilted implant (missing opposing rotation or `mult.rot`) or a missing `maskgrid symmetric=`. For sub-10 nm fins and nanosheets, also enable density-gradient quantization with `quantum=on` (n-channel) or `quantum=holes` (p-channel) on the [`physics` card](device-simulation.md#physical-models).

## Time and memory

Measured on a single core of a desktop workstation:

| Job | Size | Time | Memory |
|---|---|---|---|
| Nanosheet process, whole flow | 40 × 44 columns | 1–1.7 min | 0.5 GB |
| FinFET, two $I_D$–$V_G$ curves with quantum correction | 46,000 nodes (half device) | 40 min | 0.9 GB |

Genius memory scales directly with 3D node count. Before raising **3D jobs, all decks** above `1`, verify that multiple concurrent Genius solves fit comfortably in your system RAM.

## Checklist when a result looks wrong

- **One side of the device has lower doping:** A tilted implant was shadowed by resist or the gate. Implant symmetrically from both sides (`rotation=0` and `rotation=180`, or `mult.rot=4`).
- **The source/drain does not connect to a sheet or fin:** Inspect the structure immediately after the recess step for an unetched dielectric liner left on the sheet ends.
- **A layer refused to etch:** Check the run log for `buried <material> is kept (it is not exposed)`. `etch … all` only clears material exposed from above; use `undercut` for buried layers.
- **Large drain current that the gate cannot turn off:** Compare `I(source)` against `I(body)` in the output file. If drain current is sinking into `body`, increase `depth` so the bottom body contact clears the drain junction.
- **On-current is unexpectedly low:** Check the doping under the spacers. Without a post-epitaxy anneal or extension overlap, an undoped gap may sit between the channel and source/drain.
- **Poor subthreshold swing:** Inspect the doping just beneath the fin or lowest sheet, where the gate has the weakest electrostatic control.

For full implementation details on the column stack, front-tracking epitaxy, elasticity solver, and hybrid meshing, see `suprem4/doc/process3d_design.md`.
