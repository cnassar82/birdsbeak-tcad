# Getting Started

This walkthrough guides you through your first session in **Bird's Beak TCAD Wafer Fab** (`tcad-fab`). By the end, you will have created and simulated a starter NMOS transistor, replaced its deposited field oxide with a grown LOCOS bird's beak, and run a measured CMOS benchmark flow.

## 1. Launch Wafer Fab

Start **Bird's Beak TCAD Wafer Fab** from your application menu, run `~/birdsbeak/bin/tcad-fab` in a terminal, or start the Docker container (`docker compose up` or one of the OS launchers under `packaging/`). When using Docker directly, open the `http://localhost:8765/fab.html#t=...` URL printed in the terminal.

## 2. Make and Run a First Transistor

1. Click **New project…**, enter a project name (letters, digits, `_`, `-`, or `.`), leave **New layout** selected, and click **Create**. The built-in [layout editor](wafer-fab.md#layout-editor) opens automatically showing a starter NMOS transistor and its red device cuts. Close it for now (**Close**).
2. Wafer Fab generates a short, fast NMOS process and three devices, all enabled under **Devices (mask sets)** in the right-hand DOE panel:
   - `nmos`: the transistor itself, simulated along a 2D cut from source to drain.
   - `gate_cap (1D)`: the gate capacitor, a 1D vertical column through the middle of the gate.
   - `drain_diode (1D)`: the drain junction, a 1D vertical column through the drain.
3. Click **▶ Run wafers**. The two 1D columns finish in a minute or two; the 2D transistor and its Genius electrical sweeps take a few minutes more.
4. Click any finished node in the wafer tree to open its **Node** details on the right:
   - Click **Show the structure** to open the cross-section in the docked **Viewer**. From there, use the **1D cut** panel (**Open 1D cut**) or the **`│`** vertical cut tool to plot a vertical doping profile.
   - Click **1D Profile / SRP** on the node panel to open a vertical depth profile directly.
   - Switch to the **Results** tab in the top-left view switcher to inspect extracted threshold voltage, $C$–$V$ metrics, and diode currents across wafers.
5. Modify a parameter and run again to see incremental caching in action:
   - **Sweep a process factor:** Under **Factors** in the DOE panel, replace `1e12` for `vt_dose` with `5e11, 1e12, 2e12` and click **▶ Run wafers**. Wafer Fab reuses the shared steps above the threshold implant and branches into three wafers below it.
   - **Edit the mask layout:** Click **Layout…**, select the polysilicon gate rectangle, type a new **Width X (µm)** value, click **Save layout**, then **Close**, and run again.

!!! note "Starter flow vs. calibrated flow"
    The starter NMOS deck uses `method fermi vertical` and a 4,000-point mesh cap so your first run finishes quickly. Treat it as a sandbox to modify, not a calibrated foundry process.

## 3. Grow a LOCOS Field Oxide

The starter project deposits and etches a planar field oxide. Replace that step with thermal LOCOS oxidation to observe the classic bird's beak taper under a nitride mask:

1. In the **Cells** view, click **`✎`** on the cell **Field oxide, open over ACTIVE**, replace its two lines (`deposit oxide ...` and `etch oxide ...`) with a pad oxide, a nitride mask over the active area, a wet oxidation, and the strip:
   ```text
   diffuse time=30 temp=950 dryo2
   deposit nitride thick=0.15 divisions=4
   etch nitride mask=ACTIVE invert
   diffuse time=30 temp=1000 weto2
   etch nitride all
   etch oxide dry thick=0.04
   ```
   Click **Apply**, then click **Save deck** (or press `Ctrl+S`). You can also generate the same cards from forms inside the cell editor using **Wizard ▾** (**Oxidation**, **Deposit a film**, and **Etch**).
2. Switch `gate_cap (1D)` and `drain_diode (1D)` off under **Devices (mask sets)** so only the 2D `nmos` cut runs, then click **▶ Run wafers**.
3. Click the finished **Field oxide, open over ACTIVE** node in the wafer tree and click **Show the structure**. You will see thick oxide in the field region tapering smoothly beneath the edge of the active area where the nitride sat.

!!! note "Switching to viscous oxidation for production LOCOS"
    Even with the starter deck's `method fermi vertical`, 2D oxidant diffusion through the pad oxide creates a tapered bird's beak. For calibrated LOCOS geometries where lateral oxide flow matters, switch to `method two.dim viscous` (see [Choosing Process Models](model-selection.md)).

## 4. Open and Run an Example CMOS Flow

Next, run one of the shipped measured benchmarks:

1. Click **Examples…** and click **Copy and open** next to **UCB CMOS161 (0.35 µm CMOS baseline, 2005)** (`ucbcmos161`), or choose **RIT metal-gate PMOS (PMOS 150)** (`rit_pmos150`) for a faster single-transistor flow. Wafer Fab copies the project into your projects folder and opens `process.in` with its default devices selected.
2. Click **Devices…** in the DOE panel to inspect the GDS cells, cut lines, and mask openings along each cut. **UCB CMOS161** enables nine default devices (NMOS and PMOS at 0.4, 1.0, and 2.0 µm gate lengths, plus three 1D calibration columns). For a quick first run, switch off the longer gate lengths and 1D columns under **Devices (mask sets)** so only `nmos_l04` and `pmos_l04` are active.
3. Under **Runs in parallel** in the DOE panel, set **Workers** to match your CPU core count and click **▶ Run wafers**. Wafer Fab executes shared process steps once, branches wherever masks diverge, and runs each device's Genius electrical tests in parallel.
4. Click any finished node and click **Show the structure** to inspect its cross-section in the docked Viewer, open **Results** to check extracted parameters ($V_t$, $S$, $I_{\text{on}}$), or click **📄 Report** to build a self-contained HTML engineering report comparing simulation against measured wafer data.

## 5. Next Steps

- [Wafer Fab (`tcad-fab`) Guide](wafer-fab.md): layout editor, cell editor, DOE split trees, parallel workers, docked Viewer, and experimental 2.5D/3D flows.
- [GUI Walkthrough (UCB161 NMOS)](ucb161-gui-walkthrough.md): step-by-step tutorial building a 0.4 µm NMOS from scratch in Wafer Fab.
- [Choosing Process Models](model-selection.md), [Process Modeling](process-modeling.md), [Meshing Strategy & Best Practices](meshing.md), and [Device Simulation](device-simulation.md): model trade-offs for implant, diffusion, and oxidation, mesh sizing rules, and Genius setup cards.
- [Mask-Driven Process Decks](mask-decks.md): drive every device in a GDS layout from one `process.in` file.
- [Command Reference](reference/commands.md): complete reference for every SUPREM-IV card and parameter.
