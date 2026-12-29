# Structure Viewer

The **Structure Viewer** is the interactive 2D, 3D, and electrical plotting workbench for Bird's Beak TCAD. Open it directly inside Wafer Fab by selecting a finished node and clicking **Show the structure**, or launch a dedicated browser tab with **↗** in the top bar.

The Viewer reads SUPREM-IV `.str` (and `.s4` / `.sol`) files, Genius 2D and 3D `.vtu` structures, `process3d` 3D `.vtu` volumes, Medici/Genius `.tif` and `.tif3d` files, Genius `.dat` sweep tables, `*.measurement.json` test summaries, and plain `.csv` / `.tsv` / `.txt` data files.

## 2D Structures & Fields

Opening a 2D structure renders the device cross-section with a GPU-accelerated canvas and an inspector panel on the right (toggle with **⚙**):

- **Fields:** inspect **Material**, **Net doping**, **Net active doping**, individual chemical and active dopants, electrostatic potential (`potential[V]`), electric field, electron and hole densities, and current density.
- **Chemical vs. active doping:** SUPREM-IV `.str` files expose two net doping fields: **Net doping** (`NetDoping`) sums all chemical dopant so as-implanted profiles appear immediately before annealing, whereas **Net active doping** (`NetActive`) counts only the electrically active fraction. `Donor` and `Acceptor` report total chemical dopant; Genius `.vtu` files report their solved active doping as Net doping.
- **Signed-log doping map:** with **`log₁₀`** enabled and **`|abs|`** off, signed net doping fields render on a Sentaurus-style signed-log colour map (acceptors in blue, donors in yellow to red, junction region $|N| < 10^{12}\,\text{cm}^{-3}$ compressed to green, and metals in grey). Toggle **`|abs|`** to plot unsigned magnitude on a standard colour map (`viridis`, `turbo`, `plasma`, `inferno`, `coolwarm`, or `gray`).
- **Overlays:** toggle the metallurgical **junction** ($N_\text{net} = 0$ in silicon), **depletion edges** (available on Genius `.vtu` files carrying carrier densities; drawn as a white dashed contour where majority carriers drop below half the net doping), the triangle **mesh**, and up to 40 **Contours**. Increase **Y stretch** to magnify thin surface layers such as gate oxides and shallow channels.
- **Vector overlays (Genius `.vtu`):** on solved electrical structures, open the **Vectors** section to enable **current** (amber) and **E-field** (cyan) arrows. When electron, hole, and total current vectors are all present, pick which one to display with the **Current** dropdown. Adjust **Arrow size** and **Length** scaling (`Log (5 decades)`, `Linear`, or `Uniform (direction)`); arrows resample automatically as you pan and zoom.

## 1D Line Cuts, Wafer Comparison & SRP Overlays

The Viewer links 2D cross-sections directly to 1D profile plots and measured spreading-resistance (SRP) or SIMS data:

- **1D line cuts:** use the **1D cut** section (choose vertical or horizontal, drag the **Position** slider, and click **Open 1D cut** or **Layer thicknesses**) or pick the cut tools (`│` vertical, `─` horizontal, `╱` arbitrary line) to plot any combination of fields along a line. With **open cuts follow** enabled, dragging the slider updates open profile and layer-thickness panes in real time. Export any profile with **Save PNG** or **Save CSV**.
- **Comparing structures:** inside a profile pane's **Compare structures** section, click **Add structure…** to cut additional 2D structure files along the same line in distinct colours. Enable **depth from the silicon surface** to align cuts across wafers with different top film thicknesses. From Wafer Fab, Ctrl+clicking nodes and choosing **Compare N (1D cut)** or **Compare all N (1D cut)** opens this comparison automatically (see [Comparing wafers](wafer-fab.md#comparing-wafers)).
- **1D Profile / SRP:** on any finished 1D or 2D process node in Wafer Fab, click **1D Profile / SRP** to open a vertical depth profile pre-aligned to the silicon surface. Inside the **SRP / Reference profile** section (or via **+ SRP / Ref…** and **Compare SRP…** in the strip above the plot):
  - Pick a project reference profile from **Project SRP** or load any CSV/TSV/TXT file with **Add SRP / CSV…** (first column depth, remaining columns concentration series; `nm`, `Å`, and `cm` headers are converted to `µm` automatically).
  - Toggle **equilibrium carriers (1D Poisson / SRP)** to overlay the zero-bias majority carrier profile $|n - p|$ including carrier spilling, which matches what spreading-resistance profiling actually measures.
  - Adjust **x shift (µm)** to align surface offsets; when an overlay is loaded, the inspector prints the log-decade RMS error, mean simulation-to-SRP ratio, and peak comparison.

## 3D & 2.5D Structures (WebGL2)

Opening a 3D `process3d` or 2.5D extruded `.vtu` (or `.tif3d`) structure switches the Viewer into interactive WebGL2 3D mode:

- **Navigation & view presets:** drag to orbit, right-drag (or Shift+drag) to pan, scroll to zoom, and click any face to read exact coordinates, material, and field value in the status bar. Use **View** presets (`Iso`, `Front x-y`, `Side z-y`, `Top x-z`, `Back`), **orthographic** projection, **mirror z = 0** (to visualize the full symmetric device from a half-width 2.5D or `half_z` 3D mesh), **mesh edges**, and **Y stretch**.
- **Fields & regions:** colour the volume by materials, net doping, stress components (`Stress xx[GPa]`, `Stress yy[GPa]`, `Stress zz[GPa]`, `Stress xy[GPa]`, `Stress yz[GPa]`, `Stress xz[GPa]`), or Genius electrical fields. Adjust per-region visibility and opacity, or click **Fade insulators** / **Hide insulators** to see inside the semiconductor core.
- **Clip box (look inside):** drag the `x`, `y`, and `z` range sliders (or click **Half in z** / **Quarter**) to slice open the 3D volume with exact filled cross-section caps.
- **2D cut & Iso-surfaces:** use **2D cut** to choose a plane (`x`, `y`, or `z` constant), position it with the slider, and click **Open 2D cut** to spawn a linked 2D pane with full 2D profiling, contour, and thickness tools. Under **Iso-surfaces**, toggle or add translucent 3D shells such as **+ Junction** ($N_\text{net} = 0$), **+ |N| = 1e17**, or any custom field level.

## Electrical Curves

Open a Genius `.dat` sweep table, a complete test (`*.measurement.json`), or a plain CSV/TSV file to plot and analyze electrical characteristics:

- **Bias-named curves:** curves opened from a finished electrical node in Wafer Fab are labelled by their bias conditions (for example, `output · VGS = -1 V` or `transfer · VDS = 0.05 V, VBS = -2 V`) rather than raw filenames.
- **Curve-tracer breakdown (`bvdss.dat`):** for curve-tracer breakdown sweeps, the Viewer defaults to plotting and extracting against the device's own terminal voltage `P(...)` instead of the applied supply voltage `Vapp(...)`, which includes the drop across the tracer's load resistor. All other sweeps default to `Vapp(...)`.
- **Width scaling, overlays, and extraction:** set **Width (µm)** to scale 2D per-µm Genius currents to a drawn transistor width (pre-filled automatically from `width_um` in `devices.json` when available). Under **Compare**, click **Add result…** to overlay additional simulated tests as lines, or **Add measured CSV…** to overlay measured reference data as markers. Use **Extract** to compute constant-current `VT` (along with `VT lin`, `gm max`, and `SS`) or `BVDSS` directly on the plotted curves, and export with **Save PNG** or **Save CSV**.
