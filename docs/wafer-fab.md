# Wafer Fab (`tcad-fab`)

**Bird's Beak TCAD Wafer Fab** (`tcad-fab`) is the browser workspace for Bird's Beak TCAD. It pairs a process deck on the left (broken into recipe cells) with its design-of-experiments wafer flow on the right, row for row. From one interface you can create projects, edit decks with process wizards, draw or adjust GDS layouts, configure 1D, 2D, and experimental 2.5D/3D devices, run SUPREM-IV and Genius jobs in parallel across multiple CPU cores, inspect structures in a docked 2D/3D Viewer, and generate self-contained HTML reports.

Start **Bird's Beak TCAD Wafer Fab** from your application menu, or launch `tcad-fab` from a shell (optionally passing a process deck):

```sh
~/birdsbeak/bin/tcad-fab ~/tcad_projects/my_cmos/process.in
```

From a source checkout, run `python3 suprem_viewer/webapp/server.py --fab [DECK]` using a Python environment that has `gdstk` installed.

Wafer Fab runs on the same local server, access token, and theme as the standalone Structure Viewer. In the top bar, **Open…** opens any `.in` deck by path, **↗** opens the Viewer in a new browser tab, **? Docs** opens this manual, and the deck dropdown lists the `.in` files found in your projects folder (`~/tcad_projects` by default).

## Projects and devices

**Examples…** lists the shipped reference flows, grouped into **Supported** (maintained and benchmarked against measured data) and **Unsupported** (experimental or reference flows). The first time you open an example, **Copy and open** copies it into your projects folder so you work on your own editable copy. On later visits, **Open my copy** reopens your copy, and **New copy** makes a fresh copy beside it (`rit_advcmos2014_2`, and so on), which is useful after upgrading to a newer release. Most examples open with no saved DOE experiment (only `rit_advcmos100` ships a `process.fab.json` that assigns different re-oxidation variants to NMOS and PMOS); each example enables its default device set, and you can toggle additional devices under **Devices (mask sets)** in the DOE panel. Both `ucbcmos161` and `ucbcmos161_3d` include examples of all four device dimensions: 1D columns, 2D cuts, 2.5D extruded/joined devices *(experimental, off by default)*, and 3D windows *(experimental, off by default; see [3D wafers (experimental)](#3d-wafers-experimental) and [2.5D wafers (experimental)](#25d-wafers-experimental))*.

**New project…** creates a project folder in your projects directory (or any folder you choose) containing `process.in`, `layout/`, and `genius/`. You pick one starting point for the layout:

- **New layout:** generates a starter NMOS transistor and opens it in the [layout editor](#layout-editor), along with a short runnable process deck. It defines three devices with ready-to-run electrical tests: the 2D transistor (`nmos`), a 1D gate capacitor (`gate_cap`), and a 1D drain junction (`drain_diode`). To turn the project into a fast 1D calibration deck, switch `nmos` off under **Devices (mask sets)**.
- **My GDS file:** copies your GDS file into `layout/` and initializes `process.in` with a `mask name=… gds=…` card for every layer drawn in the layout, a `maskgrid` card for the X mesh, and an example masked implant. **Layer file** accepts a KLayout `.lyp` file that names the layers; leave it empty to auto-detect a `.lyp` file with the same stem beside the GDS file.

A mask deck simulates one case per **device**, combining a GDS cell with one of four geometry types:

- **1D point:** a vertical column at `(x, y)` simulated by SUPREM-IV, where each mask is either completely open or completely closed at that point.
- **2D cut:** a straight line through the cell simulated by SUPREM-IV on the cross-section beneath the line.
- **2.5D *(experimental)*:** a 2D channel cut extruded into a 3D device mesh, optionally shaped across the width by orthogonal 2D width cuts (see [2.5D wafers (experimental)](#25d-wafers-experimental)).
- **3D window *(experimental)*:** a rectangular region of the cell simulated in full 3D by `process3d` (see [3D wafers (experimental)](#3d-wafers-experimental)).

Click **Devices…** in the DOE panel to edit `layout/devices.json` (this dialog opens automatically after creating a project from your own GDS file):

- Choose an existing device on the left or click **Add device**, then set **Device name**, **Device type** (which sets electrical test polarity and starter templates), **Simulated as** (`1D point`, `2D cut`, `2.5D`, or `3D window`), **GDS cell**, and the coordinates.
- The layout preview draws the cell on the deck's mask layers: click to place a 1D point, drag to draw a 2D cut (snapped horizontal or vertical; hold Shift for any angle), or drag a rectangle for a 3D window. **Deck X at cut start (µm)** shifts a 2D cut into the deck's X coordinate system. For a 2.5D device, pick the **Base cut** and optionally tick **Width cuts** (leave empty for uniform extrusion, or drag across the base cut on the drawing to create a new orthogonal width cut).
- As you edit, the readout below the drawing updates live: present/absent masks and labels for a 1D point; mask intervals (in deck X) and intersected labels for a 2D cut; window dimensions, shapes, and labels for a 3D window; and matched X ranges (or uniform span) for a 2.5D device.
- Click **Apply** (or **Add**) to update the device list, then **Save devices file** to write `layout/devices.json`. Saving is refused if the file changed on disk since the dialog opened, or while the deck's wafers are running.
- If a mask deck has no `layout/devices.json` yet, **Devices…** prompts you to pick an existing GDS file (writing `layout/devices.json` beside the deck pointing to that GDS) or click **Draw a new layout…** to start an empty GDS file in `layout/`.

### Layout editor

Click **Layout…** in the DOE panel (or **Edit layout…** inside **Devices…**) to open the built-in GDS layout editor. Cells and layers appear on the left, the drawing canvas in the center, and exact geometry properties on the right. Device cuts, 1D points, and 3D windows are overlaid in red.

![Layout editor with the gate of the UCB CMOS161 NMOS selected](images/layout-editor.png)

*The 0.4 µm NMOS of UCB CMOS161 with its gate selected. The masks that cover the whole cell are hidden.*

- **Tools:** Select (`V`), Rectangle (`R`), Polygon (`P`), Label (`T`), and Ruler (`M`). New shapes go on the highlighted active layer; uncheck a layer's box to hide it. Everything you draw or drag snaps to the **Grid** (`0.0001` to `1` µm), while numbers typed in the right-hand panel are exact to the GDS database unit.
- **Selecting and reshaping:** click a shape to select it (click again to cycle to shapes beneath it; Shift+click toggles selection). Drag the selection to move it, drag an edge or corner of a single polygon to stretch it, or drag on empty canvas to box-select. Double-click a polygon edge to insert a new vertex.
- **Exact dimensions:** edit coordinates in the right-hand panel. For rectangles, **Width X (µm)** and **Height Y (µm)** resize symmetrically around the rectangle's center, so changing a gate length takes a single edit.
- **Labels:** GDS text labels name device contacts. A label is recognized only when it sits inside a shape on the same layer that the device cut crosses; the property panel flags labels with no underlying shape.
- **Cells:** use **+ Cell**, **Duplicate**, and **Delete** to manage cells. Duplicating a cell is the fastest way to create a second gate length; add a device pointing to it in **Devices…** to simulate it. Renaming a cell automatically updates `devices.json`. Cells referenced by a device or instanced inside another cell cannot be deleted.
- **+ Layer:** adds a new mask layer. Saving the layout writes the corresponding `mask name=… gds=…` card into `process.in`. To add mesh refinement at mask edges, set `edge.spac` via **Edit mask layers…** inside **Devices…**.
- **Saving and undo:** **Save layout** (`Ctrl+S`) writes the GDS file atomically after a read-back verification check. Saving is refused while wafers are running or if the file changed on disk since you opened it. Before the first save of a session, the original file is backed up as `<name>.gds.bak`. Undo (`Ctrl+Z`, up to 500 steps) and Redo (`Ctrl+Y` or `Ctrl+Shift+Z`) work back to the last save. If the GDS file lives outside the project folder, Wafer Fab asks for confirmation first so you do not inadvertently alter a shared layout.

Paths and cell instances render with dashed outlines. You can move, copy, and delete them, convert a path with **Make it a polygon**, or open an instanced cell by double-clicking it (or clicking **Open the cell**). New paths, boolean operations, and layouts exceeding 200,000 polygon vertices require KLayout. After saving a layout, only wafers whose rendered masks changed are re-simulated; 3D wafers re-run after any change to the GDS file.

!!! note "Example layout generator scripts"
    Shipped examples include a `layout/make_layout.py` script that regenerates the example's original GDS and `devices.json`. Running that script overwrites any edits you made in the layout editor.

## Cells

The process deck `.in` file is the single source of truth; existing decks open without modification:

- By default, a cell ends after each checkpoint (`structure outfile=NAME.str`) and any `#|` report notes that follow it. A `#| @step NAME.str title="..."` directive supplies the cell's title.
- Wafer Fab avoids splitting at checkpoints where a run cannot safely restart: inside loops, inside etch polygons, or immediately before a `diffuse … continue`. A trailing block containing only `quit` is folded into the last cell.
- To define cell boundaries explicitly, start each cell with `#%% cell id=NAME title="..."`. Any lines before the first marker form the setup cell.
- A cell can carry multiple alternative implementations (variants) for the same process step, such as dry versus wet oxidation:

```
#%% cell id=reox title="Poly re-oxidation"
#%% variant name=dry
diffuse time=20 temp=900 dryo2
#%% variant name=wet
#%> diffuse time=15 temp=900 weto2
```

Whichever variant is not prefixed with `#%> ` runs during a plain SUPREM-IV execution. Because every fab directive is a comment, the deck remains directly runnable by `maskdeck.py render` and `suprem4`.

## Editing the deck

Hover over a cell card to reveal its editing toolbar: **✎** edits the cards inline, **+** inserts a step below it, **⑂** adds a variant, **↑ ↓** reorder it, **⊘** disables or re-enables it, and **✕** deletes it. **+ Add step** at the bottom appends a step to the recipe. All edits update the wafer flow immediately in memory; nothing touches disk until you click **Save deck** (`Ctrl+S`).

- **Cell editor:** displays the cell's lines with original file line numbers. Press `Ctrl+Enter` (**Apply**) to commit edits into the in-memory deck, or `Esc` (**Cancel**) to discard them. Edit the **Title** field to rename the cell.
- **Deck file view:** click **Deck file** in the Process recipe header to edit the entire file in one editor for cross-cell changes; click **Cells** to return to the card view.
- **Autocomplete and search:** both editors autocomplete SUPREM-IV commands and parameters from your active build (`Ctrl+Space`) and support search (`Ctrl+F`).
- **Process wizards:** click **Wizard ▾** inside an editor to insert cards at the cursor, or use **+** / **+ Add step** to create a new cell (or append to the cell above via **Append to cell N**). Available wizards cover `Deposit a film`, `Ion implant`, `Anneal (inert ambient)`, `Oxidation`, `Etch` (including GDS mask etches populated from the deck's `mask` cards), `Adaptive regrid`, `Save checkpoint`, `Mask / Grid`, `Epitaxy / Stress / Sideways etch (3D devices)`, `Extract measurement`, `Report item`, `Model or coefficient cards`, `Starting structure`, and `Empty cell`. Every wizard validates inputs as you type and previews the exact cards it will write.
- **Automatic cell markers:** editing or deleting cells in an unmarked deck keeps it unmarked. Inserting, moving, renaming, disabling, or adding variants writes `#%% cell` markers before every cell so boundaries stay stable; Wafer Fab asks once before inserting them.
- **Disabling cells:** **⊘** prefixes every line of the cell with one level of `#%> `, so re-enabling it restores the exact original lines (including any inactive variants).
- **Conflict protection:** **Save deck** checks that the file on disk has not changed since it was loaded. If an external editor modified it, Wafer Fab warns you without losing your edits: copy what you need from **Deck file**, then click reload (**⟳**).
- **Running requires saving:** wafers execute the saved file on disk. Clicking **▶ Run wafers** with unsaved edits prompts you to save first. You cannot save the deck while its wafers are running.

## Design of experiments

The deck declares what *can* vary via `{{name=default}}` factor placeholders and `#%% variant` blocks. The **DOE** panel chooses what *does* vary in the active experiment:

- **Devices (mask sets):** toggle which devices from `layout/devices.json` participate in the DOE (click **Devices…** to edit them). 1D, 2.5D, and 3D devices are tagged `(1D)`, `(2.5D)`, and `(3D)`.
- **Factors:** enter factor levels separated by commas or spaces (leave blank to keep the deck's default). Click **⋯** beside a factor to expand a range generator (`from`, `to`, number of `levels`, and optional `log` decade spacing: `1e13` to `1e15` with 3 log levels produces `1e13, 1e14, 1e15`).
- **Cell variants:** toggle which variants to run for each multi-variant cell. Use **Bypass a cell in some wafers…** to add an *as written* versus *skip* split on any cell.
- **Pruned wafers:** select a node in the wafer flow and click **Prune these wafers** in the Node panel to exclude those combinations from the full factorial matrix. This is also how you assign device-specific process splits: `rit_advcmos100` prunes combinations so NMOS and PMOS run different `reox` anneal variants.

Clicking any split badge on a recipe card (such as `dose ×3`) jumps straight to that parameter in the DOE panel.

**Making values vary.** Inside the cell editor or **Deck file** view, place the cursor on (or highlight) a number and click **{{ }} Factor** to convert it into `{{name=value}}` and register it under **Factors**. Click **⑂** on a recipe card to create a variant starting from a copy of the cell's active lines: the original lines become the first variant (`base` by default), the new variant is written commented out with `#%> `, and the DOE compares both. Click a variant chip on a card to edit it, delete it, or promote it to the default for plain runs (**Use in plain runs**). Deleting the second-to-last variant converts the cell back into a plain cell.

Every surviving combination of devices, factor levels, and cell variants becomes one wafer. **Save design** writes the experiment beside the deck as `<deck>.fab.json` (for example `process.fab.json`) without modifying the deck file.

## The wafer flow

Each node in the wafer flow represents a group of wafers that are identical up to that cell, so that cell is simulated once for the whole group. The tree is derived from the rendered decks themselves rather than from where a choice is declared: wafers share a node at row *k* as long as every structure-modifying step up through row *k* renders identically (comments and output-only cards like `print.1d` or `structure outfile=` are ignored).

This produces several useful behaviors:

- A DOE choice splits the tree at the first cell where it actually changes a process card, and the split badge appears on that card.
- Devices in a mask deck share upstream nodes for as long as their cuts produce the same mesh and steps. In `rit_advcmos2014`, NMOS and PMOS share the first five cells before splitting at the well implants.
- A factor that has no effect on a branch does not split it. Sweeping a `PWELL`-masked implant splits only the NMOS branch, because the implant is dropped on the PMOS cut.
- Editing a cell invalidates that row and everything below it. An edit that alters earlier rendering (such as moving a mask edge that shifts `maskgrid`) splits or invalidates starting from the first row.

Wafers are numbered depth-first across the tree so each node spans a contiguous range such as `4–6`. A dashed outline indicates a pass-through node with no active process step (for instance, a bypassed cell).

Drag the canvas or use Shift+wheel (or horizontal trackpad scroll) to pan the wafer flow. Use Ctrl+wheel or the **−** / **+** buttons to zoom, and **⤢** to fit all wafers to the pane width.

## Running wafers

**▶ Run wafers** executes every wafer in the active DOE design (whether saved or not) against the deck saved on disk. Hover over any recipe card for targeted runs:

- **▶** runs that cell for every wafer, along with any unfinished upstream cells.
- **⇥** runs up to and including that cell.
- **⤓** re-runs that cell and every cell below it even if already cached, reusing upstream nodes.
- **Run to this node** (in the Node panel) runs only the wafers belonging to the selected node, up through its row.

**■ Stop** halts active runs. Any nodes that already completed remain cached; interrupted nodes return to pending.

**Shared work and restarts.** A straight chain of cells with no split runs as a single uninterrupted SUPREM-IV invocation. Only where wafers diverge does a downstream branch restart from its parent node's saved structure file (`structure infile=`). Because SUPREM-IV structure files do not store solver or model settings, each restart automatically replays all upstream `method`, `option`, and model cards. Test flows match uninterrupted runs exactly, including splits immediately before oxidation; note that a restart followed by oxidation can differ slightly (around $3\times 10^{-4}$ relative in solution values on the starter deck) because some internal oxidation state is not serialized to `.str` files. Wafers cannot split between a diffusion and a `diffuse … continue`.

**Caching and reuse.** Completed nodes live under `<project>/runs/fab/`: `nodes/` stores each node's checkpoint and metadata, while `segments/` holds the segment working directories, logs, and output files. A node's cache key hashes all rendered process steps up through that cell, the SUPREM-IV binary and data files, the SUPREM-IV options in **Settings**, and any input files read by the deck. Editing a downstream cell therefore reuses every upstream node automatically. Comments (including `#|` report notes) do not alter cache keys.

**Changed since it ran.** When you edit a cell, an input file, SUPREM-IV settings, or the simulator build, previously completed downstream nodes are marked with an amber ring and dashed border, and the status bar counts them (for example, `2 changed since they ran`). Clicking a changed node lets you inspect the previous checkpoint via **Show the result from before the change**. Running again computes the updated result while keeping the earlier result in the cache, so undoing an edit restores the old result without re-running. Adding a new factor level creates *new* pending nodes rather than marking existing ones changed. Unsaved edits preview which nodes *would* be invalidated before you save.

**Clean up…** (in the top bar) inspects disk usage for every project in your projects folder and removes unneeded data:

- **Delete stale runs:** deletes cached results that no longer match any current deck in the project (after edits to decks, layouts, Genius files, settings, or binaries), along with leftovers from stopped or repeated runs. Results for devices or factor levels that are merely toggled off in the DOE are preserved. After upgrading Bird's Beak TCAD, all prior results may become stale; the confirmation prompt warns you if all results will be removed. Once deleted, undoing an edit can no longer recover those results without re-running.
- **Delete all runs:** deletes the entire `runs/fab/` directory for the project while keeping all decks, designs, layouts, and Genius files.
- **Delete project…:** permanently deletes the entire project folder after displaying its path, file count, and size, and requiring you to type the project's exact name. Deleted examples can always be re-copied from **Examples…** (without your local changes).

Cleanup actions are blocked while wafers in that project are running; stop them first. If a deck contains a parse error, stale results cannot be distinguished safely from current ones and **Delete stale runs** is disabled.

**Node statuses and parallel execution.** Status dots inside wafer-flow nodes use six states: grey (pending), amber (queued), pulsing blue (running), green (finished), red (failed), and an amber ring (changed since it ran). Wafer Fab runs independent SUPREM-IV segments and Genius tests concurrently across multiple CPU cores.

Configure concurrency under **Runs in parallel** in the DOE panel (a summary line below the inputs reports the total concurrent runs and core count):

- **Workers** (default `2`, saved in `<deck>.fab.json`): maximum concurrent programs for this deck (SUPREM-IV runs and Genius tests combined). Set to `1` for strictly sequential execution.
- **Genius cores** (default `1`, saved globally; overridden by `TCAD_GENIUS_CORES`): MPI processes per Genius run.
- **CPU cores, all decks** (default: all logical CPU cores on your machine, saved globally): shared core budget across all active decks. Each SUPREM-IV run uses 1 core; each Genius test uses **Genius cores**. Jobs waiting for cores display as *queued*.
- **3D jobs, all decks** (mask decks only, default `1`, saved globally): maximum concurrent `process3d` runs and 2.5D/3D Genius tests, preventing memory exhaustion since each 3D job can consume several cores and gigabytes of RAM.

Changes to the two global limits (**CPU cores, all decks** and **3D jobs, all decks**) take effect immediately even for runs already in progress; **Workers** applies starting with the next run. If a segment fails, its unfinished nodes turn red and the Node panel shows the tail of its log, while nodes completed before the failure stay green.

**Inspecting results in the docked Viewer.** Click any finished node to open the Node panel:

- **Show the structure** opens the node's checkpoint in the docked Viewer below the recipe alongside any already-open structures (click **↗** beside it to open a full Viewer tab instead).
- For 1D and 2D process nodes, **1D Profile / SRP** opens a vertical depth profile aligned to the silicon surface for quick comparison with measured SRP/SIMS CSVs.
- For electrical `.vtu` files, the Viewer supports scalable **current** and **E-field** vector overlays and **depletion edges**.
- The Node panel also lists every file produced by that run (including deck `structure outfile=` checkpoints and curve tables): click a file to open it in the dock, or Ctrl+click to open it in a dedicated Viewer tab.
- In the top bar, **▤ Viewer** toggles the dock. Drag the dock's top border to resize it, click **⚙** inside the dock header to toggle the Viewer's inspector panel, and click **↗** to pop the current dock view out into its own tab.

**Running multiple decks.** Runs are owned by the local server, not the browser tab: you can switch decks or close the browser tab and wafers keep running in the background. Active decks show a `●` prefix in the deck selector, and the **⟳ N running** pill in the top bar lists all active decks with **Open** and **■ Stop** buttons, plus quick controls for **CPU cores for all decks** and **Genius CPU cores (MPI per run)**. When a background deck finishes, a toast notification appears.

## Electrical tests

Whenever a device in a mask deck has a Genius test file (`genius/<device>.inp`, or the file named by `"genius"` in `layout/devices.json`), or an unmasked deck has `genius/device.inp` (or `genius/<deck stem>.inp`), Wafer Fab appends an **⚡ Electrical tests** row below the last process cell with one node per wafer. Running an electrical node performs two stages:

1. A short SUPREM-IV handoff run restarts from the wafer's final process checkpoint, replays upstream setup/model cards, and runs `regrid device` to build the device mesh for Genius.
2. Contacts are placed from the cut's GDS labels and the file's `CONTACT` cards, the mesh is exported, and each `test` card runs as an independent Genius job (transfer, output, BVDSS, C–V, AC / RF, diode, Gummel, IC–VCE, voltage pulse, inverter, particle strike, light, or custom DC solve). All tests share the deck's **Workers** and global CPU core limits.

Electrical nodes are cached just like process cells. Their cache key combines the wafer's last process node, the rendered Genius file (after `{{factor}}` substitution), the 3D/2.5D mesh settings if applicable, and the Genius build identity. Editing a `test` card therefore re-runs only the electrical row.

Selecting a finished electrical node displays extracted scalar metrics per test (`VT`, `Idlin`, `Idsat`, `Ioff`, `gm max`, `SS`, `DIBL`, `BVDSS`, C–V, diode, or BJT parameters) with action buttons: **Curves** (or **C–V**), **n, p vs VG** and **n, p(y) vs VG** (for C–V carrier exports), **View .vtu** (with **↗** for a full tab), and **Show the structure** (opens the device mesh). Click **▶** on the **⚡ Electrical tests** card to run electrical tests (and any unrun upstream process steps), or **⤓** to force-rerun all electrical tests. Devices without a Genius file run the process only.

**Disabling electrical tests:** toggle **Electrical tests** off in the DOE panel's **Design** section (saved as `"electrical": false` in `<deck>.fab.json`) to omit the electrical row during process tuning. Wafers stop after the last process cell, missing Genius files do not block runs, and the Results table omits electrical columns. The banner at the bottom of the recipe reminds you that tests are off and provides **Edit tests** and **Turn on** buttons. Cached electrical results reappear immediately when you turn tests back on.

### Setting up the tests: the Electrical view

Click **Electrical** in the Process recipe header (or **✎ Edit tests** / **Set up tests…** on the electrical row) to manage Genius files for every device:

- **Device table:** lists each device from `layout/devices.json` (or the single device of an unmasked deck), its type and dimension tag, its Genius file (`genius/<name>.inp`, `none: process only`, or `missing: genius/…` if `devices.json` references a nonexistent file, which blocks runs), its live syntax check status, and the GDS labels crossed by its cut.
- **Create test file…:** generates a starter `.inp` file tailored to the chosen template (`MOS CAP`, `P-N Diode`, `NPN BJT`, `PNP BJT`, `NMOS`, `PMOS`, or `Generic`) with appropriate `physics` defaults (for MOSFETs: `IALM` mobility, $Q_f = 10^{10}\,\text{cm}^{-2}$, van Dort on), `CONTACT` cards mapped to the cut's GDS labels (`body` on `Label=backside` unless the cut has a `body` label; gate work function 4.17 eV for NMOS, 5.29 eV for PMOS; `Label=top`/`backside`/`internal` for 1D structures), and standard `test` cards. You can also share an existing `.inp` file from another device. Any file not named `<device>.inp` is recorded under `"genius"` in `layout/devices.json`.
- **Editor and card forms:** each Genius file opens in its own tab and is validated continuously as you type.
  - **+ Add test…** opens a guided form for transfer, output, BVDSS, C–V, AC / RF, diode I–V, Gummel, IC–VCE, voltage pulse, inverter with a load resistor, particle strike, light (2D devices), or generic solve (`Equilibrium` / `DC sweep`), automatically setting bias polarities for p-type devices and pre-filling electrode names from the file's `CONTACT` cards.
  - **+ Contact…** inserts an `OhmicContact`, `GateContact`, or `SchottkyContact` card (with `WorkFunction=` and optional `Material=`) using a cut label, `top`, `backside`, or `internal`.
  - **Physics…** edits the `physics` card (including mobility, interface charge/traps, `poly_depletion`, `vandort`, `quantum`, `silicide_resistive`, one switch for each leakage mechanism under **Leakage and generation**, and Schottky tunneling options `schottky_tunneling`, `schottky_mn`, and `schottky_mp`).
  - Any numeric field accepts `{{name=value}}` to expose an electrical parameter as a DOE factor.
  - **Save** (`Ctrl+S`) writes the file with the same conflict and running-wafer guards as the process deck.

Saving a Genius file updates only the cache keys of electrical nodes that use it, so process steps are never re-run.

## 3D wafers (experimental)

!!! warning "Experimental"
    Full 3D process and device simulation (`process3d` and 3D Genius tests) is **experimental**. Expect long run times, high memory usage, and evolving meshing and physics behavior compared with mature 2D SUPREM-IV flows.

A device defined as a **3D window** executes the same process deck (cells, factors, variants, and `mask` cards) in 3D using `process3d`. In the DOE panel it carries a **(3D)** tag, and its wafer-flow nodes appear with a dashed border and a **3D** badge:

- **Per-cell caching:** each 3D node saves `<cell>.vtu` (opened in the Viewer's WebGL2 3D mode via **Show the structure**) and `<cell>.p3d.npz` (the exact 3D state). Its cache key includes the `process3d` sources, window coordinates, and GDS file, so moving a 3D window re-runs only the 3D nodes.
- **Exact restarts:** downstream branches restart from their parent's saved 3D state (`structure infile=`) and match uninterrupted 3D runs identically.
- **3D electrical tests:** the same `physics`, `CONTACT`, and `test` cards apply. The electrical step builds a 3D device mesh (`process3d.device`), placing contacts from GDS labels inside the window (a label on `CONTACT` selects its contact opening; a label on another mask such as `POLY` selects that conductor; `body` contacts the silicon bottom). Click **3D mesh…** on the device's row in the **Electrical** view to configure element type (`prism` or `hybrid`), silicon depth, vertical spacing and growth ratio, X/Z crop bounds, and drawn width (`width_um`); settings are stored under `"mesh3d"` and `"width_um"` in `layout/devices.json`.
- **Width normalization:** a 3D Genius solve computes total device current. When `width_um` is set, the Results table divides currents and conductances by `width_um` so 3D and 2D devices compare directly per µm, and `contact_res` (in $\Omega\cdot\mu\text{m}$) is converted into $\Omega$ per contact. If `width_um` is omitted, per-µm current and $g_m$ columns are left blank in the Results table.

**Compute cost:** a 3D process run takes minutes on a small window and hours on a full transistor with fine active-edge spacing. A 3D Genius run can use several gigabytes of memory and take from under an hour (cropped, coarser vertical grid) to several hours for an $I_D$–$V_G$ sweep. For this reason, **3D jobs, all decks** defaults to `1`. Keep 3D windows as compact as possible and enable only the 3D devices you need. In `ucbcmos161_3d`, the full 3D window `nmos_2x2_3d` is off by default; `rit_finfet10nm` is small enough to run in 3D by default.

**Fins and metal gates:** vertical fin walls require flat height levels rather than surface-conforming grids. In **3D mesh…**, set **Levels follow the surface** to `no`, name your fin mask in **Active silicon mask**, and set **Spacing at the silicon surface (µm)** to roughly `0.0005` (0.5 nm). Setting `"half_z": true` in `devices.json` simulates half of a symmetric fin while the Results table automatically doubles currents before normalizing so full-device per-µm numbers are reported. A tungsten gate becomes a metal electrode using the `WorkFunction=` from its `CONTACT` card.

For 3D-only process cards, a worked nanosheet example, and detailed mesh tuning, see [3D Devices](process-3d.md).

## 2.5D wafers (experimental)

!!! warning "Experimental"
    2.5D extrusion and joined-cut 3D device simulation are **experimental**. Verify generated 3D meshes, contact placement, and width normalization carefully against reference 2D or measured data.

A **2.5D device** extrudes a 2D channel cut into a 3D device mesh (either uniformly or shaped across the width by orthogonal 2D width cuts) and runs Genius tests on that 3D mesh. Because it requires only one to three 2D SUPREM-IV runs plus an extrusion step, it runs in minutes instead of hours while capturing narrow-width effects such as LOCOS bird's beak encroachment under the gate edge, channel-stop doping, and polysilicon overhang onto field oxide.

- **Base cut:** the 2D cut along the channel (source, gate, drain). Its device mesh is extruded across Z, and its GDS labels define the device's contacts.
- **Width cuts (optional):** leave unchecked for uniform extrusion across half of `width_um`. Otherwise, add orthogonal 2D cuts running from the channel center (`Z = 0`) past the active edge (typically one through the gate and one through source/drain). Where each width cut applies, it modifies the extruded base cut relative to its own profile at the crossing point: oxide is carved into silicon wherever the width cut's silicon surface drops (ignoring nanometer-scale differences between the two 2D process runs), and doping scales or blends across Z to capture S/D falloff and field implants. The channel center (`Z = 0`) remains identical to the 2D base cut.

**Placement and Z-meshing:**

- **Symmetry and span:** `Z = 0` is the mirror-symmetric channel center on the base cut, the active edge sits at `width_um / 2` (unless overridden by **Active edge at Z**), and the 3D mesh extends to the end of the shortest width cut.
- **Automatic cut matching:** along the base cut, each width cut applies wherever the layout masks across Z best match that width cut's own masks: a gate width cut covers the poly span, an S/D width cut covers the source and drain regions out to the active edge, and unmatched field-oxide regions extrude unchanged.
- **Z-plane clustering:** Z planes cluster automatically where the width cuts' silicon surface drops (bird's beak tips, STI edges) and stay coarse in the flat channel center and under thick field oxide, with a plane placed where S/D contacts terminate across Z.
- **Overrides:** the **Devices…** dialog previews the matched X ranges. Click **2.5D mesh…** in the **Electrical** view to override cut X ranges, Z spacing (`dy_step`, `dz_max`), oxide carving (`recess`, `carve`), doping blend mode (`scale`, `max`, `add`, `replace`), X crop, and silicon depth (saved under `"extrude"` in `layout/devices.json`).

**How it runs in Wafer Fab:**

- **Wafers and assembly:** a 2.5D wafer shares process nodes with its base cut, while its width cuts run as dotted-outline input wafers (with no tests of their own). Below the process cells, the **⊕ 2.5D assembly** row runs `regrid device` on each cut, exports them, and extrudes the joined 3D mesh (**Show the structure** opens it in the 3D Viewer).
- **Caching:** moving a width cut re-runs assembly and electrical tests; the width cut's 2D process re-runs only if it crosses different masks.
- **Electrical tests and normalization:** Genius tests run on the joined 3D mesh under the **3D jobs, all decks** limit. The Genius file works just like 2D, except the gate contact must sit on polysilicon (`physics poly_depletion=on`). Because the half-width mesh models `width_um / 2`, the Results table divides currents by `width_um / 2` to report per-µm values.

The shipped `ucbcmos161_3d` example includes a 2.5D device (`nmos_2x2_25d`, off by default; enable it under **Devices (mask sets)**). Its high-gate-bias current is plausible (about three-quarters of the 2D transistor per drawn width), while its threshold sits 0.16 V too low due to coarse meshing across the bird's beak (see [Known limitations](troubleshooting.md)).

## Results table

Click **Results** in the Process recipe header to view a summary table with one row per wafer:

- **Wafer & DOE:** wafer number, status, device (mask set), factor levels, and cell variants.
- **Deck checks:** every `#| @check` and scalar `#| @measure` directive in the deck that applies to the wafer's device (oxide thickness, sheet resistance, junction depth, doping, or transfer metrics with scale factors and units), matching the scorecard values in HTML reports.
- **Electrical:** standard extracted metrics from Genius tests, shown whenever a wafer produces them: MOSFET (`VT`, `VT lin`, `Idlin`, `Idsat`, `Ioff`, `gm max`, `SS`, `DIBL`, `BVDSS`), C–V (`C max`, `C min`, `V mg`, `V inv`, and `C min (AC)` with `freq=`), AC / RF (`fT`, `fmax`, `gm (AC)`, `Cgg`, `Cgd`), diode (`Vf`, `n`, `If max`, `Ir`, `Vbr`), BJT (`β max`, `NF`, `NE`, `VA`), temperature (`T max`, `ΔT`, `dVT/dT`, `Ea`), voltage pulse (`Q gate`, `t on`, `t off`, `Q rr`, `t rr`), inverter (`VM`, `Gain`, `NML`, `NMH`, `tpHL`, `tpLH`), particle strike (`I peak`, `Q collected`, `Q created`), and light (`Responsivity`, `QE`). Currents and conductances are normalized per µm of width.

Wafer files are resolved across the wafer's cached node folders, last cell first. A dash marks a check that does not apply to that wafer's device, and an ellipsis (`…`) marks a value not yet measured (hover over it to see why, such as an unrun cell). Use **+ Extract** to append a new `#| @check` or `#| @measure` column via the Extract wizard, **⟳ Refresh** to re-read results (the table refreshes automatically when a run completes), **📄 HTML Report** to build the project report, and **Download CSV** to export the table.

## HTML reports

Click **📄 Report** in the top bar (or **📄 HTML Report** in the **Results** view) to build a self-contained HTML engineering report saved to `runs/fab/report.html` and opened in a new browser tab. Partial runs are supported: finished checkpoints render their figures and values while unrun cells appear as clean placeholders. Use **+ Add step → Report item** to insert `#| @structure`, `#| @profile`, `#| @point`, `#| @value`, `#| @image`, `#| @factor`, and `#|` Markdown notes without typing syntax by hand; project-wide directives such as `#| @step`, `#| @layout`, `#| @models`, `#| @curve`, and `#| @trend` are written directly in the deck. See [Project Reports](reports.md) for the full directive reference.

## Comparing wafers

To compare multiple wafers side by side or along a shared 1D cut:

1. Ctrl+click (or Shift+click) two or more nodes in the wafer flow to pick them (picked nodes get an orange outline), or select a node and click **Pick this node** in the Node panel's **Compare wafers** section.
2. Click **Show N structures** (or **Show all N structures** for every node on the selected row) to open their 2D structures side by side in the docked Viewer with colour-coded headers.
3. Click **Compare N (1D cut)** (or **Compare all N (1D cut)**) to open the first picked structure in the dock with a vertical cut through its center and overlay the same line cut through every other picked structure in distinct colours.

Unfinished wafers are skipped automatically. Each compared wafer is labelled by its wafer number and the DOE choices that distinguish it from the others, for example `W4 (dose=2e13, anneal=skip)`.

Dragging the cut line or moving the position slider updates every compared structure simultaneously. Enable **depth from the silicon surface** to align profiles across wafers with different top film thicknesses, and click **Save CSV** to export one block of rows per structure. The same comparison works standalone in the Structure Viewer via **Compare structures → Add structure…** inside any profile pane.

## Settings

Click **Settings…** in the DOE panel's **Design** section to configure global SUPREM-IV options and run limits shared by every run on this server, and to inspect the active paths for SUPREM-IV, Genius, and your projects folder. See [Settings & Advanced Options](reference/settings.md).

The local server continues running active wafer jobs even after you close the Wafer Fab browser tab; stopping the server terminates active runs.
