# GUI Walkthrough: Building UCB CMOS161 (NMOS $L = 0.4\,\mu\text{m}$) from Scratch

This tutorial walks through building UC Berkeley's **UCB CMOS161** 0.35 µm twin-well LOCOS CMOS process flow for the **$L = 0.4\,\mu\text{m}$ NMOS** transistor (`NMOS_L04`) from scratch inside **Bird's Beak TCAD Wafer Fab (`tcad-fab`)**. You will use the built-in dialogs and process wizards throughout, without leaving the GUI to hand-edit files.

All process and electrical parameters match the shipped reference deck (`decks/ucbcmos161/process.in` and `decks/ucbcmos161/genius/nmos_l04.inp`). From the assembled recipe onward, the screenshots show that shipped project with only `nmos_l04` enabled.

---

## Step 1: Create a New Mask-Driven Project

Launch `tcad-fab` and click **New project…** in the top toolbar:

1. Enter a **Project name** (for example, `ucb161_nmos_l04`).
2. Keep or change the **Create in** folder.
3. Select **My GDS file**, click **Browse…** beside **GDS file**, and choose `decks/ucbcmos161/layout/ucbcmos161.gds`. Leave **Layer file** blank so Wafer Fab automatically picks up `ucbcmos161.lyp` beside it.
4. Click **Create**.

![New project dialog with UCB161 GDS layout](images/ucb161-gui/01-new-project-dialog.png)

Wafer Fab sets up the project structure automatically:

- Copies `ucbcmos161.gds` and `ucbcmos161.lyp` into `<project>/layout/`.
- Creates `layout/devices.json` referencing `ucbcmos161.gds`.
- Generates `process.in` pre-populated with all 10 named `mask` cards read from the GDS and `.lyp` layers (`NWELL`, `PWELL`, `ACTIVE`, `POLY`, `NLDD`, `PLDD`, `NSELECT`, `PSELECT`, `CONTACT`, `PFIELD`), along with a starter `maskgrid`, Y-grid, substrate `initialize`, and example step.
- Opens the **Device layouts** dialog so you can define your first device cut.

---

## Step 2: Define the `NMOS_L04` Cross-Section Cut

In the **Device layouts** dialog:

1. Set **Device name** to `nmos_l04`.
2. Set **Device type** to `NMOS` (this configures electrical test polarities and starter Genius templates).
3. Keep **Simulated as** set to `2D cut (a line)`.
4. Select **GDS cell** → `NMOS_L04`.
5. Enter the channel cross-section coordinates:
   - **Cut start X (µm) / Cut start Y (µm):** `0`, `0`
   - **Cut end X (µm) / Cut end Y (µm):** `8.55`, `0`
   - **Deck X at cut start (µm):** `0`
6. Set **Gate length (µm)** to `0.4`, **Width (µm)** to `2.5`, and **Description** to `NMOS, W/L = 2.5/0.4 um (UCB161)`.
7. Click **Add** (or **Apply**). The layout preview draws the GDS cell with the red dashed cut line and lists every mask opening and contact label intersected along the cut (`PWELL 0–8.55`, `ACTIVE 1.5–7.05`, `POLY 4.05–4.45`, `NLDD 0–8.55`, `NSELECT 0–8.55`, `CONTACT 2.15–3.35, 5.15–6.35`, `PFIELD 0–1.5, 7.05–8.55`, plus GDS labels `drain`, `gate`, and `source`).
8. Click **Save devices file**, then **Close**.

![Device layouts dialog configured for NMOS_L04](images/ucb161-gui/02-device-layouts-nmos-l04.png)

---

## Step 3: Configure Models, Grid, and Substrate Setup

In the **Cells** view, click **+ Add step** and choose **Model or coefficient cards** to configure SUPREM-IV's 2D viscous oxidation solver (`method two.dim viscous oxide.rel=1e-2 grid.oxide=0.02 max.points=6000`).

![Model or coefficient cards wizard](images/ucb161-gui/03-wizard-model-cards.png)

To match the calibrated UCB CMOS161 setup, Cell 1 also configures the mesh and calibrated diffusion/segregation cards:

- **Mask / Grid wizard** (`+ Add step → Mask / Grid`): set `edge.spac=0.05` on `ACTIVE` and `edge.spac=0.02`, `grow=0.015` on `POLY` (printing a 0.43 µm gate from a drawn 0.40 µm mask) for fine X-mesh resolution at the LOCOS bird's beak and poly gate edges, `maskgrid spac=0.1`, and the 5-segment Y-grid (`0.0` at `0.01 µm` spacing down to `10.0 µm` at `1.5 µm` spacing).
- **Model or coefficient cards wizard:** use the **Interface** selector (`/oxide`, `/gas`) for segregation and transport parameters (such as `boron silicon /oxide Seg.0=89.7 Seg.E=0.64 Trn.0=1.66e-7 Trn.E=0.0`), oxidation interstitial injection (`interst silicon /oxide theta.0=5.711 theta.E=0.70`), poly activation limits (`act.poly`), and interface phosphorus trapping (`trap.max`). Because these calibrated constants work together, copy the full model block from Cell 1 of `decks/ucbcmos161/process.in` when reproducing the benchmark.
- Click **Append to cell 1** in any wizard footer to keep setup cards grouped inside Cell 1.

---

## Step 4: Build the Process Flow with the Process Wizards

Use **+ Add step** in the **Process recipe** column to add each process step with its dedicated wizard. Every wizard previews the exact SUPREM-IV cards live at the bottom before inserting them.

### 4.1 Thermal Oxidation (`Oxidation` wizard)

Use the **Oxidation** wizard for pad oxidation (`1000 °C`, `21 min`, `dryo2`), LOCOS field oxidation (`1000 °C`, `120 min`, `weto2`), sacrificial and screen oxides, and **gate oxidation** (`850 °C`, `40 min`, `dryo2`, followed by a ramp and `900 °C`, `30 min`, `nitrogen continue` anneal).

![Oxidation wizard configured for UCB161 gate oxide](images/ucb161-gui/04-wizard-oxidation.png)

### 4.2 Film Deposition (`Deposit a film` wizard)

Use **Deposit a film** for pad nitride (`nitride`, `0.18 µm`, `4` divisions), photoresist masking layers (`photoresist`, `0.9 µm`, `4` divisions), the **polysilicon gate** (`poly`, `0.25 µm`, `10` divisions), TEOS spacer oxide (`oxide`, `0.232 µm`, matching the finished sidewall width, `8` divisions), and Ti salicide (`titanium`, `0.03 µm`, `3` divisions).

![Deposit wizard configured for polysilicon gate](images/ucb161-gui/05-wizard-deposit.png)

### 4.3 Lithography & Etch (`Etch` wizard)

The **Etch** wizard covers all four etch modes used in UCB CMOS161:

- **Mask (GDS layer):** pick the material and a mask layer from the dropdown populated from your `mask` cards. Set **Invert mask** to `On` when preserving material *inside* the mask (such as `ACTIVE` nitride and the `POLY` gate).
- **Remove all:** strips entire films such as photoresist, nitride, and unreacted titanium (`etch photoresist all`, `etch nitride all`, `etch titanium all`).
- **Isotropic (wet) depth:** wet HF/BHF strips for sacrificial, pad, and drive-in oxides (`thick = 0.03`, `0.25`, `0.023 µm`).
- **Directional depth:** anisotropic dry etches for oxide spacer etchback (`thick = 0.232 µm`) and pre-silicide clean (`thick = 0.010 µm`).

![Etch wizard configured for inverted POLY mask etch](images/ucb161-gui/06-wizard-etch.png)

### 4.4 Ion Implantation (`Ion implant` wizard)

Use **Ion implant** for twin wells (P `1e13 @ 150 keV`, B `5e12 @ 60 keV`), field channel-stop (B `2e13 @ 80 keV`), $V_T$ adjust (BF$_2$ `4e12 @ 50 keV`, P `2e12 @ 30 keV`), LDD (dual-rotation `0°`/`180°` As `5e13 @ 30 keV`), and **N+ source/drain** (`phosphorus`, `3e15 cm⁻²`, `40 keV`, `dualpearson`, `7°` tilt, `30°` rotation).

To capture transient enhanced diffusion (TED), the shipped deck appends interstitial damage factors directly to the implant cards: `plus.n=1` on the well, field, threshold, and LDD implants, `plus.n=0.065` on N+ S/D, and `plus.n=0` on P+ S/D. The p-well and BF$_2$ threshold implants also include `dechannel=false`. Because the implant wizard does not expose those advanced flags, type them at the end of the generated card in the cell editor, and include the point-defect and boron-cluster cards at the start of the LDD cell.

![Implant wizard configured for N+ source/drain phosphorus implant](images/ucb161-gui/07-wizard-implant.png)

### 4.5 Grouping Cards, Adaptive Regrid, and Checkpoints

- **Multi-card cells:** click **Append to cell N** in any wizard footer to keep related operations (such as photoresist deposit, mask etch, implant, and photoresist strip) grouped in a single logical cell.
- **Adaptive regrid (`+ Add step → Adaptive regrid`):** inserts `regrid decades=0.5 hmin=0.005` after an implant to refine the mesh along shallow junctions. The shipped UCB161 deck runs without adaptive regrid.
- **Named checkpoints (`+ Add step → Save checkpoint`):** inserts `structure outfile=<name>.str` (such as `locos.str`, `gate_oxide.str`, `gate.str`, and `silicide.str`) at key process stages so `#| @step`, `#| @structure`, and `#| @check` directives can reference them by name.

### 4.6 Process Extractions & Report Items (`Extract` and `Report` wizards)

Add automated scorecard measurements and report figures using **+ Add step → Extract measurement** and **+ Add step → Report item**:

- **Extract (`Film thickness`):** measure `SiO2` thickness in `gate_oxide.str` at mid-channel (`x = 4.25 µm` in the shipped deck; the screenshot below shows `4.275 µm`) with default `Unit: µm` (if you prefer nanometers, append `factor=1000` and set `unit=nm` in the deck line).
- **Extract (`Junction depth`):** measure the N+/P-well S/D junction depth in `silicide.str` at `x = 3.0 µm`.
- **Report (`Structure image`):** embed cross-section figures of `locos.str` (`Field: Material`) and `silicide.str` (`Field: NetActive`, `Scale: log`, which writes `scale=log`). Project-level directives such as `@layout`, `@models`, and `@curve` are added directly in the deck or cell editor.

![Extract measurement wizard for gate oxide thickness](images/ucb161-gui/08-wizard-extract.png)

![Report item wizard for final active doping figure](images/ucb161-gui/09-wizard-report.png)

Click **Save deck** (`Ctrl+S`). The **Cells** view now displays the process cells (16 cells in the shipped deck) aligned beside the wafer-flow graph:

![Assembled UCB161 process recipe and wafer flow](images/ucb161-gui/10-recipe-and-flow.png)

---

## Step 5: Set Up Electrical Tests (`Electrical` Tab)

Switch to the **Electrical** tab in the Process recipe header:

1. Click **Create test file…** beside `nmos_l04` to generate `genius/nmos_l04.inp`. Wafer Fab automatically detects the GDS labels crossed by the cut (`drain`, `gate`, `source`) and generates `CONTACT` cards for them plus a backside `body` contact.
2. Click **Physics…** to open the **Physics models** dialog and set the UCB161 device parameters:
   - **Mobility:** `IALM`
   - **qf:** `1e10` (fixed oxide charge in $\text{cm}^{-2}$)
   - **vandort:** `on` (van Dort quantum correction)
   - **poly depletion:** `on`
   - **nint:** `3e11` (interface scattering charge in $\text{cm}^{-2}$)
   - **contact res:** `718` ($\Omega\cdot\mu\text{m}$ per side: Table 8's 198 $\Omega\cdot\mu\text{m}$ contact resistance plus the remaining linear-region series resistance fitted to the measured curves)
   Click **Set**.

![Electrical Physics models dialog](images/ucb161-gui/11-electrical-physics.png)

3. Choose **+ Add test… → ID–VGS transfer** and configure the transfer sweep:
   - **Body electrode:** `body`
   - **Fixed VDS (V):** `0.05`
   - **VGS stop (V):** `3.3`, **VGS step (V):** `0.05`
   - **High VDS (V):** `3.3`
   - **VT current criterion (A):** `2.5e-7`
   - **Body biases (V):** `0,-1,-2,-3`
   - **2φF for body effect (V):** `0.357` (entered as $\phi_B = 0.357\,\text{V}$ rather than $2\phi_F$ to match UC Berkeley Table 8's definition of $\gamma$)
   Click **Add**.

![ID-VGS transfer test wizard](images/ucb161-gui/12-electrical-transfer-wizard.png)

4. Choose **+ Add test… → ID–VDS output family** and configure **Gate biases (V)** = `1, 2, 3, 4`, **VDS stop (V)** = `4`, and **VDS step (V)** = `0.1`, then click **Add**. *(You can also select **Generic solve** whenever you need a standalone equilibrium or custom DC bias `.vtu` / `.dat` export.)*
5. Click **Save** and verify the green check (`✓ The file reads as Genius tests.`).

![Electrical tab with saved genius/nmos_l04.inp](images/ucb161-gui/13-electrical-tab.png)

---

## Step 6: Run Wafers & Inspect the Results Table

Return to the **Cells** tab and click **▶ Run wafers** in the top bar:

- Each process node turns green as SUPREM-IV completes and caches its checkpoint under `runs/fab/nodes/`.
- After the final process checkpoint (`silicide.str`), Wafer Fab automatically runs `regrid device` and launches the Genius electrical tests (`transfer` and `output`), writing both `.dat` sweep tables and final ON-state `.vtu` structures (`transfer_final.vtu`, `output_final.vtu`).
- If you stop early or edit a downstream cell, completed upstream nodes are reused automatically from cache.

![Wafer flow with completed process nodes](images/ucb161-gui/14-wafer-flow-completed.png)

Switch to the **Results** tab to inspect the live DOE table showing your extracted deck checks (`Gate oxide`, `S/D Xj`; the shipped deck shown in the screenshot extracts S/D sheet resistance instead of junction depth) alongside electrical metrics (`VT`, `VT lin`, `Idlin`, `Idsat`, `Ioff`, `gm max`, `SS`, `DIBL`). From the toolbar you can click **+ Extract**, **⟳ Refresh**, **📄 HTML Report**, or **Download CSV**.

![Results table in Wafer Fab](images/ucb161-gui/15-results-table.png)

---

## Step 7: Inspect Doping, Depletion Edges, and Vectors in the Viewer

Select any completed node in the **Wafer flow** and click **Show the structure** (or toggle **▤ Viewer** in the top bar) to inspect the simulated structures in the docked Viewer.

### 7.1 Final Process Structure (`silicide.str`)

Choose **Field → Net active doping** with **`log₁₀`** enabled, and toggle **Overlays → junction** to inspect the LOCOS bird's beak, TEOS spacers, polysilicon gate, LDD extensions, and N+/P-well junctions:

![Viewer showing final NMOS L=0.4 um net active doping and junction](images/ucb161-gui/16-viewer-process-doping.png)

### 7.2 Solved Electrical Structure (`output_final.vtu`)

Select the completed **⚡ Electrical tests** node in the Wafer flow and click **View .vtu** beside the `output` test (or **↗** to open it in a full Viewer tab) to inspect `output_final.vtu`, captured automatically at $V_{GS} = 4\,\text{V}, V_{DS} = 4\,\text{V}$:

1. Set **Field → `potential[V]`** (switching to a non-density field automatically selects a linear colour scale).
2. Under **Overlays**, enable **depletion edges** (white dashed contour where majority carriers drop below half the net doping, clearly showing the wider reverse-biased drain depletion region on the right).
3. Under **Vectors**, enable **current** (amber) and **E-field** (cyan). Use **Current** (`Total current`, electron, or hole), **Arrow size**, and **Length** (`Log (5 decades)`, `Linear`, or `Uniform (direction)`) to examine channel current flow and drain peak fields as you zoom in.

![Viewer showing potential, depletion edges, current flow, and E-field vectors](images/ucb161-gui/17-viewer-vectors-depletion.png)

---

## Step 8: Generate and View the HTML Report

Click **📄 Report** in the top toolbar (or **📄 HTML Report** in the **Results** tab):

- Wafer Fab compiles the deck's `#|` Markdown notes and `@layout`, `@models`, `@step`, `@structure`, `@profile`, `@check`, `@curve`, and `@trend` directives into a self-contained HTML report saved at `runs/fab/report.html` and opens it in a new browser tab.
- **Partial runs are supported:** you can click **📄 Report** at any stage of a run. Completed checkpoints render their figures and extracted values while unfinished cells appear cleanly as placeholders.

![Generated HTML report opened from Wafer Fab](images/ucb161-gui/18-html-report.png)
