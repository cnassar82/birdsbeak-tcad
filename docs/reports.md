# Project Reports

Bird's Beak TCAD embeds engineering documentation directly inside the process deck itself. Any line beginning with `#|` is parsed as Markdown (headings, paragraphs, tables, lists, fenced code blocks, and inline images), and any `#|` line starting with `@` is a report directive that renders a figure, cross-section, curve plot, or scorecard table from your simulation outputs. Because notes live beside the process steps they document, the deck acts as a self-contained lab notebook.

In Wafer Fab, **+ Add step → Report item** provides guided forms for common directives (`@structure`, `@profile`, `@point`, `@value`, `@image`, `@factor`, and `#|` Markdown notes with optional `@slide`), while **+ Add step → Extract measurement** writes `@measure` and `@check` directives. Project-wide directives (`@step`, `@layout`, `@models`, `@curve`, `@trend`, `@pdfpage`, and `@compare`) are typed directly into the deck.

Click **📄 Report** in the top bar (or **📄 HTML Report** in the **Results** view) to compile the deck's `#|` notes against all finished devices in your design. Wafer Fab writes a single self-contained HTML file to `runs/fab/report.html` and opens it in a new browser tab. Because all PNG figures are embedded as base64 data URIs and the template enforces an offline Content-Security-Policy, the HTML file opens offline, prints cleanly, and includes a **Slides** view (navigate with Left/Right arrow keys; every `# Heading` or `#| @slide` starts a new slide). Use Unicode symbols (`µm`, `cm⁻³`, `Ω/sq`, `V_T`) in `#|` text rather than TeX `$…$` math, since the offline report template does not load MathJax or KaTeX.

!!! tip "Iterating on reports without re-running"
    **📄 Report** reads `#|` notes from your deck as it currently stands and pulls data from already-cached nodes. You can refine prose, adjust figure bounds, or add comparisons after a run finishes without invalidating any process or electrical cache keys. Unfinished cells and devices appear as clean placeholders.

## Report Directives

File paths in directives are relative to the case folder (or the deck folder for authored assets such as reference JSONs, CSV overlays, and local images). Common options accepted across directives include `title="Caption text"` and `device=NAME` (or `device=a,b` on multi-device directives). When a multi-device directive includes devices that have not finished yet, it draws the finished devices and notes the missing ones beneath the figure; it emits a warning placeholder only if none of the listed devices have finished results.

| Directive | What it renders & key options |
|---|---|
| `@step FILE.str [device=a,b] [depth=2.0] [window=x0,x1,y0,y1] [xmin=…] [smooth=1\|0]` | Process-step cross-section: dielectric/metal films in flat colours, silicon and poly shaded by signed net chemical doping (so as-implanted profiles show before annealing), with black material boundaries. Multiple devices stack on one shared doping scale; `depth=` sets silicon depth in µm (default `2.0`). Wide, shallow views automatically apply vertical exaggeration (`width / height / 4.5 >= 1.5`) and append `· depth ×N` to the caption. |
| `@structure FILE [field=Material] [scale=linear\|log] [mesh=1] [smooth=1\|0] [window=…] [xmin=…]` | 2D map of a single field from a `.str` or `.vtu` file. `field=NetDoping` shows chemical doping (signed-log when `scale=log`); `field=NetActive` shows electrically active doping only. Set `smooth=0` for flat per-triangle shading. |
| `@compare A.str B.str` | Two `.str` checkpoints plotted side by side with shared axes and material colours. |
| `@profile FILE X0 Y0 X1 Y1 [field=NetDoping] [start=silicon\|top] [device=a,b] [ref=REF#id] [csv=] [scale=log\|linear] [abs=1\|0] [samples=] [ymin=] [ymax=] [xlabel=] [ylabel=]` | 1D line cut across a `.str` or `.vtu` structure. Set `start=silicon` (depth below the silicon surface at `X0`) or `start=top` (depth below the top of the stack, e.g., silicide) to align against SRP/SIMS reference curves. In project mode (`start=`, `ref=`, or multiple `device=`), defaults are `scale=log`, `abs=1`, and `samples=400` (`abs=0` keeps sign); single-case mode defaults to `scale=linear` and `samples=200`. |
| `@point FILE X Y [field=NetDoping]` | Single-row table reporting material, scalar field value, and status at `(X, Y)` µm. |
| `@value FILE key.path [unit=]` | Single metric card reading a scalar key path (for example `result.VT_V`) from a `.json` file. |
| `@measure FILE RECIPE_JSON [unit=]` | Evaluates a saved measurement recipe from `measurements.py` (table or doping cutline figure). Scalar `@measure` lines also populate columns in Wafer Fab's **Results** table. |
| `@factor NAME [unit=]` | Metric card displaying the value of a DOE factor for the active case. |
| `@curve PREFIX [device=a,b] [ref=…] [scale=log\|linear] [abs=y\|xy\|none] [width=1] [role=linear\|high] [vbs=0,1] [ymin=] [ymax=] [xlabel=] [ylabel=]` | Electrical test curves from `<PREFIX>.measurement.json` (`transfer`, `output`, `bvdss`, `cv`, `diode`, `gummel`, `icvce`), optionally scaled by drawn `width` (µm) and filtered by `role=` or `vbs=` (`|VBS|` values). Defaults to `scale=log` and `width=1`; drain currents plot as `|ID|` on both linear and log scales so NMOS, PMOS, and measured curves compare cleanly (`abs=none` preserves signs). |
| `@trend PREFIX.KEY [device=a,b,c] [x=gate_length_um] [vbs=0,1,…] [ref=…] [scale=linear\|log] [xlabel=] [ylabel=]` | Plots one extracted scalar metric per device against a numeric `devices.json` metadata key (such as `VT_lin_V` versus `gate_length_um`). Passing `vbs=` draws one series per `|VBS|` from a transfer test's linear curves. |
| `@check LABEL FILE RECIPE_JSON [device=] [nominal=\|ref=] [unit=] [factor=1] [tol=0.1,0.25]` | Scorecard row graded against `nominal=` or a scalar `ref=REF#id`. Consecutive `@check` lines merge into a single table with columns `Quantity`, `Device`, `This work`, `Reference`, `Deviation`, `Assessment`, and `Source`. `factor=` scales the extracted value before comparison (e.g. `factor=1000` for µm to nm); `tol=agree,close` sets relative thresholds (default `0.1,0.25`, i.e., within 10% = `agrees`, within 25% = `close`, above 25% = `differs`). |
| `@pdfpage PDF PAGE [crop=x0,y0,x1,y1]` | Renders a page (or fractional crop `[0, 1]` from top-left) of a PDF under `process_flows/`, with citation. Requires `pdftoppm` (`poppler-utils`). |
| `@layout [device=a,b]` | Draws the GDS cells for the listed devices with their 2D cut lines, 1D points, 3D windows, or 2.5D base and width cuts. |
| `@models` | Tables summarizing the process model cards in the deck (`method`, dopant/defect/oxide/material/trap cards) and each device's Genius `physics` and `CONTACT` cards. |
| `@image FILE` | Embeds a local PNG or JPEG image (< 15 MB) relative to the deck or case folder. Standard Markdown image syntax `![caption](path.png)` also works inline. |
| `@slide` | Forces a page break in **Slides** view (top-level `# Heading` lines also start a new slide automatically). |

## Reference Data and Provenance

Directives that accept `ref=` take one or more items from JSON files relative to the deck folder, using `ref=reference/<flow>.json#id1,id2` (separate items from different files with semicolons: `ref=a.json#id1;b.json#id2`). Each item declares a `provenance` field that controls its marker and line style, and every figure prints a bulleted source citation list beneath the caption:

| Provenance key | Legend label | Plot style |
|---|---|---|
| `measured` | Measured | Filled circles (`o`), no connecting line |
| `rit_simulation` | RIT simulation | Open squares (`s`), dashed line |
| `ucb_simulation` | UCB simulation | Open triangles (`^`), dashed line |
| `simulation` | Reference simulation | Open squares (`s`), dashed line |
| `target` | Target | Dotted line (`:`); horizontal line for scalar targets |
| `hand_calc` | Hand calculation | Crosses (`x`), no connecting line |

## Example Deck Pattern

The shipped flows (such as `decks/ucbcmos161/process.in`) follow a consistent notebook structure: an overview and `@layout` at the top, `@models` for calibration traceability, one `@step` section after each checkpoint, and a final `# Results` section combining `@check`, `@profile`, `@curve`, and `@trend`:

```
#| # My 0.35 µm CMOS Flow
#| @layout device=nmos_l04,pmos_l04
#| @models

structure outfile=gate_oxide.str
#| ### Gate oxidation (8 nm target)
#| @step gate_oxide.str device=nmos_l04,pmos_l04 depth=1 title="8 nm gate oxide"

#| # Results
#| @check "Gate oxide" gate_oxide.str '{"kind":"Film thickness","settings":["4.25","SiO2"]}' device=nmos_l04 nominal=0.008 unit=µm
#| @curve transfer device=nmos_l04 scale=log abs=y width=2.29 ref=reference/ucbcmos161.json#nmos_idvg_measured_vd0.05 title="NMOS ID–VG"
```
