# Structure Viewer

Click a finished node in the Wafer Fab and choose **Show the structure**, or open a file directly in a dedicated Viewer tab (**↗**). The Viewer reads SUPREM-IV `.str` files, Genius `.vtu` and `.dat` files, `process3d` 3D `.vtu` structures, and Medici/Genius TIF / TIF3D files.

## 2D Structures & Fields

- **Fields:** materials, net doping, individual dopants, electrostatic potential, electric field, electron/hole densities, and current density.
- **Total vs. active doping:** A SUPREM-IV `.str` carries two net doping fields: **Net doping** (`NetDoping`) counts all chemical dopant so implants show immediately before annealing, while **Net active doping** (`NetActive`) counts only the electrically active fraction. Donor and Acceptor count total dopant; Genius `.vtu` files show their solved active doping as Net doping. On a log scale, either net doping field renders as a signed-log map (acceptors blue, donors yellow to red, $|N| < 10^{12}\,\text{cm}^{-3}$ green at the junction; metals grey); toggle **abs** to view magnitude instead.
- **Overlays:** Toggle the metallurgical **junction**, **depletion edges** (on Genius `.vtu` files carrying carrier densities, drawn where majority carriers drop below half the net doping), the **mesh**, and iso-contours. **Y stretch** enlarges the vertical axis for thin surface structures.
- **Vector overlays (Genius `.vtu`):** Enable **current** (amber) and **E-field** (cyan) arrows on solved electrical structures, with adjustable **Arrow size** and **Length** scaling (`Log (5 decades)`, `Linear`, or `Uniform`).

## 1D Line Cuts, Wafer Comparison & SRP Overlays

- **Line cuts:** Draw a cut line across any 2D structure to inspect a 1D profile and export it as CSV or an image. **Depth from the silicon surface** aligns cuts across wafers with different top film thicknesses.
- **Comparing structures:** In a profile's **Compare structures** section, click **Add structure…** to plot the same line cut through additional 2D files in distinct colours. In the Wafer Fab, Ctrl+clicking nodes and clicking **Compare** (or **Compare all at this cell**) opens this view automatically ([Comparing wafers](wafer-fab.md#comparing-wafers)).
- **1D Profile / SRP:** On a finished node in Wafer Fab, **1D Profile / SRP** plots vertical doping profiles—and equilibrium carrier concentrations—directly against measured spreading-resistance (SRP) or SIMS CSV files (first column depth, remaining columns series, with an **x shift** control to align surface offsets).

## 3D & 2.5D Structures (WebGL2)

Opening a 3D `process3d` or 2.5D extruded `.vtu` structure switches the Viewer into interactive GPU WebGL2 3D mode:

- Orbit, pan, and zoom through the 3D volume coloured by materials, net doping, stress components (`Stress xx[GPa]`, etc.), or Genius electrical fields.
- Use the **cutaway sliders** to slice along X, Y, or Z and inspect interior channels, buried layers, and junctions, or extract 2D cross-section slices.

## Electrical Curves

Open a Genius `.dat` sweep table, a whole test (`*.measurement.json`), or a plain CSV/TSV file:

- **Bias-named curves:** Curves opened from a finished electrical node are labelled by their bias conditions (e.g., `output · VGS = -1 V`, `transfer · VDS = 0.05 V, VBS = -2 V`) rather than raw filenames.
- **Curve-tracer breakdown (`bvdss.dat`):** Breakdown files default to plotting and extracting against the device's own terminal voltage `P(...)` instead of the applied voltage `Vapp(...)` (which includes the tracer's load resistor). Other sweeps use `Vapp(...)`.
- **Width scaling & overlays:** Set **Device width** to scale 2D per-µm currents to a drawn transistor width, and click **Add result…** or **Add measured CSV…** to overlay additional simulated tests (lines) or measured reference CSVs (markers).
