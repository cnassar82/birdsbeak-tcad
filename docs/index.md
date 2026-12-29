# Bird's Beak TCAD Manual

![Bird's Beak TCAD](images/birdsbeak-logo.svg)

**Bird's Beak TCAD** is an open-source semiconductor process and device simulation suite. Its main interface is **Bird's Beak TCAD Wafer Fab** (`tcad-fab`), a browser GUI that connects a 64-bit **SUPREM-IV** process simulator, the **Genius** finite-volume device simulator, and experimental **2.5D** extrusion and **3D** `process3d` flows.

## What You Can Do

- Build 1D and 2D fabrication decks with interactive **Process Wizards** and cell-by-cell or full-file editing inside **Wafer Fab (`tcad-fab`)**.
- Draw the masks in the **layout editor**, or bring your own GDSII file. Define the technology once in a single **mask-driven process deck** (`process.in`) linked to that layout, then simulate 1D points, 2D cuts, **2.5D extruded/joined devices *(experimental)***, and **3D windows *(experimental)*** from that one file.
- Simulate CMOS, bipolar, diode, and thin-film processes: thermal oxidation and LOCOS, analytical (Gaussian, Pearson, dual-Pearson) and Monte Carlo BCA ion implants with damage, amorphization and solid-phase regrowth, furnace ramps and gas flows, solid-source predeposition, transient-enhanced diffusion, deposition, etching, CMP, and salicide, plus experimental `five.stream` pair diffusion and `eta` diffuse-interface oxidation.
- Run multi-factor **Design of Experiments (DOE)** studies on a live **wafer-flow split tree** with per-node caching and restarts at splits, running wafers and electrical tests in **parallel across multiple CPU cores** (**Workers** per deck and a shared cross-deck limit).
- Inspect every process checkpoint in the docked 2D/3D **Viewer** (`.str`, `.vtu`, TIF) with current and E-field vector overlays, compare wafers side by side or against measured SRP profiles, check extracted electrical metrics in the **Results** table (with CSV export), and generate self-contained **HTML reports** right from Wafer Fab.
- Assign electrical contacts from GDS labels, configure calibrated device physics (**IALM** inversion-layer mobility, **van Dort** quantum-mechanical correction, dual-poly gate work functions), and run $I_D$–$V_{GS}$, $I_D$–$V_{DS}$, $BV_{DSS}$, quasi-static $C$–$V$, P–N diode, Gummel, and $I_C$–$V_{CE}$ sweeps in **Genius**.

## Suite Architecture

```text
+-----------------------------------------------------------------------------+
|             Bird's Beak TCAD Wafer Fab (tcad-fab, Browser GUI)              |
|   Layout Editor | Cells & Wizards | DOE Tree | Electrical | 2D/3D Viewer    |
+--------------+------------------------+------------------------+------------+
               |   (parallel / multiprocessor execution)         |
               v                        v                        v
+--------------------------+  +--------------------------+  +-----------------+
| SUPREM-IV (64-bit, 1D/2D)|  | process3d (exp. 3D)      |  | Genius          |
| - C++ Geometry Core      |  | - Full 3D Window Flow    |  | (PETSc / CGNS)  |
| - Block-LU / UMFPACK     |  | - Etch/Dep/Implant/Ox    |  | - IALM Mobility |
| - Calibrated Models + MC |  | - 3D Device Meshing      |  | - van Dort QM   |
+------------+-------------+  +------------+-------------+  | - .vtu Export   |
             |                             |                | - DC / C-V      |
             +--- 2.5D Extrusion (exp.) ---+--------------->+-----------------+
```

## Where to Start

1. Install Bird's Beak TCAD via Docker, WSL2, or `./install.sh` — see [Installation](installation.md).
2. Follow [Getting Started](getting-started.md) to build and run a first transistor, grow a LOCOS field oxide, and run a full CMOS example project.
3. Read the [Wafer Fab (`tcad-fab`) Guide](wafer-fab.md) for the layout editor, DOE split trees, parallel workers, and experimental 2.5D/3D workflows.
4. See [Choosing Process Models](model-selection.md) for high-level trade-offs across implant, diffusion, and oxidation models, and explore the shipped benchmarks in [Example Flows](examples.md).
