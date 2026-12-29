# Mask-Driven Process Decks

Traditional 2D process simulation meant maintaining separate hand-coded decks for NMOS, PMOS, every gate length, and every test structure. With Bird's Beak TCAD's **mask-driven deck** workflow, you write the fabrication sequence once in `process.in` and derive every device (1D points, 2D cuts, and experimental 2.5D/3D devices) directly from a GDSII layout. This chapter explains how mask cards, automatic resist elision, `layout/devices.json`, and GDS contact labels fit together.

## How It Works

1. **Draw or import a GDSII layout.** Use Wafer Fab's [layout editor](wafer-fab.md#layout-editor) (or your own GDSII tool) to create cells for each device (such as `NMOS`, `PMOS`, `NMOS_L040`, `GATE_CAP`, `NSD_MON`), with text labels (`source`, `drain`, `gate`, `body`) placed on the contact or gate layers.
2. **Define devices in `layout/devices.json`.** Edit the file directly or interactively via **Devices…** in Wafer Fab. Each entry names its GDS `cell`, its geometry (`point` for 1D, `cut` for 2D, `join` for 2.5D, or `window` for 3D), its `type` (`nmos`, `pmos`, `npn`, `pnp`, `diode`, `cap`, or `generic`), optional dimensions (`gate_length_um`, `width_um`), and an optional `genius` file name when devices share a `genius/<file>.inp` template (for example, `nmos.inp` and `pmos.inp` for dual-poly CMOS).
3. **Write one `process.in` with mask cards instead of hardcoded X coordinates:**
   ```text
   mask name=NWELL  gds=1/0 edge.spac=0.1
   mask name=ACTIVE gds=2/0 edge.spac=0.05
   mask name=POLY   gds=4/0 edge.spac=0.01 halo=0.35 halo.spac=0.02
   mask name=NSD    gds=5/0 edge.spac=0.05
   mask name=CONT   gds=7/0 edge.spac=0.05
   maskgrid spac=0.1
   ```
4. **Reference logical mask names on litho and etch steps:**
   ```text
   deposit photoresist thick=1.5 divisions=6
   etch photoresist mask=NWELL
   implant phosphorus dose=3e13 energy=170
   etch photoresist all
   ...
   etch poly mask=POLY invert
   ```

When Wafer Fab runs a 1D or 2D device, `maskdeck.py` slices the cell's polygons along the cut and translates `mask`, `maskgrid`, and `etch ... mask=` into plain SUPREM-IV `line x` and `etch` cards. When it runs a 3D `window`, `process3d` reads the exact same `process.in` and operates on the 2D mask polygons inside the window.

## Mask Card Reference

- **`mask name=NAME gds=LAYER/DATATYPE [edge.spac=...] [halo=...] [halo.spac=...] [film=T1,T2] [grow=G] [shrink=S] [shift=X] [shift.left=L] [shift.right=R]`**
  Maps a logical mask name to a GDS `layer/datatype` pair.
  - `edge.spac` places an X mesh line at each of the layer's edges in the cut (or X and Z column lines in 3D). Layers without `edge.spac` add no mesh lines.
  - `halo` (requires `edge.spac` and `halo.spac`) adds lines `halo` µm outside each drawn shape and at its center at spacing `halo.spac`, keeping a fine band across the channel and LDD/extension junctions around a gate.
  - `film=0.0005,0.0019` (requires `edge.spac`, thicknesses in µm, inner film first) adds lines at the outer face of each conformal film deposited on a sidewall, so a thin gate stack on a fin keeps its exact thickness on `process3d`'s column grid.
  - `grow` / `shrink` (µm per side) and `shift` / `shift.left` / `shift.right` (µm, combined as `shift + shift.right - shift.left`, positive to the right) transform the drawn shapes before meshing and etching. Use them for mask bias, overlay misalignment, or DOE factors such as `grow={{gate_grow=0}}`.

- **`maskgrid spac=S [left.spac=S] [right.spac=S] [symmetric=x|z|xz]`**
  Generates the initial X `line` cards (`tag=left` through `tag=right`) aligned to every mask edge along the selected cut, with coarse anchor lines up to `spac` in wide gaps.
  - `left.spac` / `right.spac` (default `spac`) set the spacing at the cut ends, which matters when a cut starts or ends inside a drawn shape (such as the symmetry plane of a mirrored half-cell).
  - `symmetric=x|z|xz` (used by 3D windows; ignored in 2D cuts) mirrors the column grid about the window center and places a grid line on the symmetry plane, which is required when meshing half a device (`half_z`).

- **`etch MATERIAL mask=NAME [invert] [grow=G] [shrink=S] [shift=X] [shift.left=L] [shift.right=R] [bias=B] [top=Y] [bottom=Y]`**
  Removes `MATERIAL` where `NAME` is drawn (or where it is *not* drawn when `invert` is specified).
  - `grow`, `shrink`, `shift`, `shift.left`, and `shift.right` transform the drawn shapes before `invert`.
  - `bias` (µm) moves each opening edge outward *after* `invert` (negative values shrink openings).
  - In 2D cuts, an opening that reaches a cut end renders as `etch left` / `etch right`, a full-width opening renders as `etch all`, and an interior opening renders as a polygon etch from `top` (default `-5` µm) to `bottom` (default `1` µm).
  - The Process Wizard's **Etch (Mask)** dialog exposes `grow`, `shrink`, `shift`, `shift.left`, `shift.right`, `bias`, `top`, and `bottom` (including `{{factor=default}}` DOE syntax).

- **`doping SPECIES conc=C|dose=D [peak=P] sigma=S [lateral=L] [y=Y] [mask=NAME [invert] [grow=G] [shrink=S] [shift=X] [shift.left=L] [shift.right=R] [bias=B] [edge.conc=C]]`** *(3D windows only)*
  Adds an analytic Gaussian doping profile to the semiconductors (`silicon` and `poly`) for ideal junctions without implant tables.
  - `SPECIES` is `phosphorus`, `arsenic`, `antimony`, or `boron`; supply either peak `conc` (cm⁻³) or `dose` (cm⁻²).
  - `peak` (default `0` µm) and `sigma` (µm, required) define the depth profile measured below `y` (default: the highest silicon/poly surface).
  - Outside a `mask=` opening, concentration decays laterally as $\exp(-(s/\text{lateral})^2)$. Setting `edge.conc=1e19` (with `lateral > 0`) pins that concentration to the opening edge, and `grow=` then shifts the contour directly to control gate overlap or underlap.

- **`epitaxy`, `stress`, `etch … isotropic thick=… undercut`** *(3D windows only)*
  Selective crystal growth, mechanical stress equilibrium, and sideways etching under overhangs: see [3D Devices](process-3d.md#cards-for-3d-devices-only).

## Automatic Resist and Blocked-Implant Elision

When Wafer Fab renders `process.in` for a 1D or 2D device, it checks every four-part resist-masked implant block (a `deposit photoresist`, followed by `etch photoresist mask=NAME [invert]`, one or more `implant` cards and comments only, and `etch photoresist all`):

- **Mask completely closed over the cut** (for example, the N-well implant mask over an NMOS cell): the resist deposit, resist etch, blocked implants, and resist strip are elided completely.
- **Mask completely open over the cut** (for example, an open well window spanning the entire cell): the resist deposit, resist etch, and resist strip are elided, leaving only the implants.
- **Mask partially open over the cut:** the exact polygon (or `left` / `right`) etch cards are emitted for each opening interval.

If a resist block contains any non-implant card (such as an oxide etch or diffusion), elision is skipped for that block so the full litho sequence executes unchanged.

## Devices File

`layout/devices.json` declares the GDS file, default device selection, and per-device geometries:

```json
{
  "gds": "rit_advcmos2014.gds",
  "default_devices": ["nmos", "pmos"],
  "devices": {
    "nmos": {
      "cell": "NMOS",
      "cut": [[0, 0], [9.5, 0]],
      "type": "nmos",
      "gate_length_um": 0.5,
      "genius": "nmos.inp"
    }
  }
}
```

Key fields:

- **Top level:** `gds` (path to the GDSII file, relative to `layout/devices.json`), optional `layers` map, and `default_devices` (which devices are checked when the project opens; defaults to the first device if omitted).
- **Per-device geometry:** `cell` (GDS cell name), optional per-device `gds` override, and one geometry key: `point: [x, y]` (1D column), `cut: [[x0, y0], [x1, y1]]` (2D cross-section, with optional `origin` X offset), `join: {"base": ..., "cuts": [...]}` (2.5D extrusion, with optional `extrude` settings), or `window: [[x0, y0], [x1, y1]]` (3D volume, with optional `mesh3d` settings).
- **Per-device metadata and Genius link:** `type` (`nmos`, `pmos`, `npn`, `pnp`, `diode`, `cap`, or `generic`), optional `description`, numeric dimensions for report trend plots (`gate_length_um`, `width_um`, or custom keys for `@trend`), and `genius` (the `.inp` filename inside `genius/` when it differs from `genius/<device>.inp`).

## GDS Labels as Device Contacts

Text labels in the GDSII cell name the polygon interval on their layer that contains them. A device's Genius file places each electrode on the conductor under the matching label (for example, `CONTACT Type=OhmicContact ID=drain`), so one `genius/nmos.inp` file serves every gate length and layout variant automatically. See [Device Genius Files](device-simulation.md#device-genius-files) and [Electrodes](device-simulation.md#electrodes).

## Examples

Every shipped example in `decks/` is a mask deck consisting of `decks/<flow>/process.in`, `layout/<flow>.gds`, and `layout/devices.json`. Each example also keeps its layout generator script (`layout/make_layout.py`) alongside the GDS so the assumed mask geometry is documented and easy to modify. To start your own flow, click **New project…** in Wafer Fab to import an existing GDS file or generate a starter transistor layout.
