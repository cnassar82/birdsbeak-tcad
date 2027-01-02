# Bird's Beak TCAD Manual

![Bird's Beak TCAD](images/birdsbeak-logo.svg)

**Bird's Beak TCAD** is an open-source semiconductor process and device simulation suite. You drive the entire flow from **Bird's Beak TCAD Wafer Fab** (`tcad-fab`), a browser interface that couples a 64-bit **SUPREM-IV** process simulator, the **Genius** finite-volume device simulator, and experimental **2.5D** extrusion and **3D** `process3d` flows.

This manual covers installation, interactive deck authoring, process and device physics, meshing practices, validation benchmarks, and the full SUPREM-IV command reference.

## What You Can Do

- **Author process flows interactively:** Build 1D and 2D fabrication decks in **Wafer Fab (`tcad-fab`)** using **Process Wizards**, structured cell-by-cell editing (**Cells**), or full-file editing (**Deck file**).
- **Define a technology once from a GDSII layout:** Draw masks in the built-in **layout editor** or import an existing GDSII file. Link a single **mask-driven process deck** (`process.in`) to that layout, then simulate 1D monitor columns, 2D transistor cross-sections, **2.5D extruded/joined devices *(experimental)***, and **3D layout windows *(experimental)*** from the same recipe.
- **Model end-to-end wafer fabrication:** Simulate CMOS, bipolar, diode, and thin-film flows, including thermal oxidation and LOCOS, analytical (Gaussian, Pearson, dual-Pearson) and Monte Carlo BCA ion implants with damage, amorphization, and solid-phase epitaxial regrowth (SPER), furnace ramps and gas flows, solid-source predeposition, transient-enhanced diffusion (TED), deposition, etching, CMP, and self-aligned silicides ($\text{TiSi}_2$, $\text{CoSi}$/$\text{CoSi}_2$, $\text{NiSi}$/$\text{NiSi}_2$), plus experimental `five.stream` pair diffusion and `eta` diffuse-interface oxidation.
- **Run parallel Design of Experiments (DOE) studies:** Sweep process factors, cell variants, and layout devices on a live **wafer-flow split tree**. Wafer Fab caches every node, restarts cleanly at splits, and runs SUPREM-IV segments and Genius electrical tests across multiple CPU cores using per-deck **Workers** and a shared cross-deck core limit.
- **Inspect structures, curves, and reports in one place:** View `.str`, `.vtu`, and TIF checkpoints in the docked 2D/3D **Viewer** with current-density and electric-field vector overlays, compare wafers side by side or against measured SRP profiles, export extracted metrics from the **Results** table as CSV, and build self-contained **HTML reports** directly from Wafer Fab.
- **Characterize devices in Genius:** Assign electrodes from GDS text labels, configure calibrated device physics (**IALM** inversion-layer mobility, **van Dort** quantum-mechanical correction, density-gradient `quantum` transport, dual-poly gate work functions, **Schottky contacts** with WKB barrier tunneling and image-force lowering, and **resistive silicides** with temperature-dependent resistivity), and run $I_D$–$V_{GS}$, $I_D$–$V_{DS}$, $BV_{DSS}$, quasi-static $C$–$V$, P–N and Schottky diode, Gummel, and $I_C$–$V_{CE}$ sweeps, plus AC/RF, temperature, transient, and ageing tests.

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

1. **Install the suite** via Docker, Windows WSL2, or `./install.sh`: see [Installation](installation.md).
2. **Run your first simulations** by building a starter NMOS transistor, growing a LOCOS bird's beak, and running a measured CMOS benchmark: see [Getting Started](getting-started.md).
3. **Learn the Wafer Fab workspace** (layout editor, DOE split trees, parallel workers, docked Viewer, and experimental 2.5D/3D flows): see the [Wafer Fab (`tcad-fab`) Guide](wafer-fab.md).
4. **Pick the right physics and mesh** for your technology: see [Choosing Process Models](model-selection.md) for trade-offs across implant, diffusion, and oxidation models, and browse the shipped benchmarks in [Example Flows](examples.md).
