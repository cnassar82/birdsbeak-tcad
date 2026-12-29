# Getting Started

This walkthrough takes you through your first session in **Bird's Beak TCAD Wafer Fab** (`tcad-fab`): making and running a first transistor, growing a LOCOS field oxide, and running a full CMOS example project.

## 1. Launch Wafer Fab

Start **Bird's Beak TCAD Wafer Fab** from your application menu, run `~/birdsbeak/bin/tcad-fab`, or start the Docker container (`docker compose up` or `packaging/windows/run-docker.bat`) and open the `http://localhost:8765/fab.html#t=...` URL in your browser.

## 2. Make and Run a First Transistor

1. Click **New project…**, enter a name, leave **New layout** selected and click **Create**. The [layout editor](wafer-fab.md#layout-editor) opens with an NMOS transistor. Close it for now.
2. The project has a short NMOS process and three devices, all switched on under **Devices** in the DOE panel:
   - `nmos`: the transistor, a 2D cut from source to drain.
   - `gate_cap`: the gate capacitor, a 1D point in the middle of the gate.
   - `drain_diode`: the drain junction, a 1D point in the drain.
3. Click **▶ Run wafers**. The two 1D devices take a minute or two; the transistor takes a few minutes more with its electrical tests.
4. Click a finished node in the wafer tree to inspect the structure in the docked **Viewer**. Use **Cut / Line** for a vertical doping profile, and open **Results** for the threshold voltage, the C–V values and the diode current.
5. Change something and run again: type `5e11, 1e12, 2e12` for `vt_dose` under **Factors** to run three threshold implants, or click **Layout…**, select the gate and type a new **Width X**.

The process is a starting point that runs quickly, not a calibrated one.

## 3. Grow a LOCOS Field Oxide

The starter project deposits its field oxide. Grow it instead, and look at the bird's beak:

1. Open the cell **Field oxide, open over ACTIVE** and replace its two lines with a pad oxide, a nitride that stays over the active area, a wet oxidation and the strip:
   ```text
   diffuse time=30 temp=950 dryo2
   deposit nitride thick=0.15 divisions=4
   etch nitride mask=ACTIVE invert
   diffuse time=30 temp=1000 weto2
   etch nitride all
   etch oxide dry thick=0.04
   ```
   **Wizards** writes the same cards from a form: **Oxidize**, **Deposit** and **Etch**.
2. Switch `gate_cap` and `drain_diode` off under **Devices**, and click **▶ Run wafers**.
3. Click the node of this cell in the wafer tree: the oxide is thick outside the active area and tapers off under the edge of the nitride.

## 4. Open and Run an Example CMOS Flow

1. Click **Examples…** and open **UCB CMOS 161** (or **RIT PMOS150** for a faster single-transistor flow). `process.in` opens with its default devices ready to run.
2. Click **Devices…** in the DOE panel to inspect the GDS cells, cut lines, and mask openings along each cut. For a quick first look at **UCB CMOS 161**, you can switch off the longer gate lengths under **Devices** and run just `nmos_l04` and `pmos_l04`.
3. Set **Workers** to match your CPU cores and click **▶ Run wafers**. Wafer Fab runs the shared process steps once, branches where masks differ, and then runs each device's Genius electrical tests in parallel.
4. Click any finished node to inspect its cross-section in the Viewer, open **Results** to check extracted parameters ($V_t$, $S$, $I_{\text{on}}$), or click **📄 Report** to generate a self-contained HTML engineering report comparing simulation against measured wafer data.

## 5. Next Steps

- [Wafer Fab (`tcad-fab`) Guide](wafer-fab.md): layout editor, cell editor, DOE split trees, parallel workers, Viewer, and experimental 2.5D/3D flows.
- [GUI Walkthrough (UCB161 NMOS)](ucb161-gui-walkthrough.md): a full step-by-step tutorial building a 0.4 µm NMOS from scratch in Wafer Fab.
- [Choosing Process Models](model-selection.md), [Process Modeling](process-modeling.md), [Meshing Strategy & Best Practices](meshing.md), and [Device Simulation](device-simulation.md): model trade-offs for implant/diffusion/oxidation, how to size meshes, and the cards behind them.
- [Mask-Driven Process Decks](mask-decks.md): run one deck for every device in a GDS layout.
- [Command Reference](reference/commands.md): every SUPREM-IV card and parameter.
