# UCB CMOS 161 — 1D Calibration (SRP Profiles & NMOS C–V)

Fast one-dimensional calibration example based on UC Berkeley Baseline Report IV (*0.35 µm CMOS process on six-inch wafers*, A. Horvath, S. Parsa, H.-Y. Wong, UCB/ERL M05/15, 2005; Appendix B run sheet and `ucbcmos161.gds` masks).

All four 1D vertical columns run from a single mask-driven `process.in` and share the upstream twin-well, active, and gate-oxidation nodes in the Wafer Fab split tree:

- **`nmos_cap`** (`NMOS_CAP`, 1D point `[0.5, 0]`) — NMOS channel SRP profile (Fig. 9), 8 nm gate oxide check, and 1D quasi-static NMOS gate C–V (Fig. 10) plus channel electron/hole concentrations vs. $V_G$ (`n, p vs VG` and interactive `n, p(y) vs VG` bias slider).
- **`pmos_channel`** (`PMOS_L04`, 1D point `[4.25, 0]`) — PMOS channel SRP profile (Fig. 8) and n-well sheet resistance check.
- **`nmos_sd`** (`NMOS_SD`, 1D point `[0.5, 0]`) — NMOS source/drain SRP profile (Fig. 7) and $n^+$ S/D sheet resistance check.
- **`pmos_sd`** (`PMOS_SD`, 1D point `[0.5, 0]`) — PMOS source/drain SRP profile (Fig. 6) and $p^+$ S/D sheet resistance check.

## How to run in Wafer Fab

1. Launch **Bird's Beak TCAD Wafer Fab** (`tcad-fab`).
2. Click **Examples… → UCB CMOS161 — 1D Calibration (SRP Profiles & NMOS C–V)** → **Copy and open**.
3. Click **▶ Run wafers** to run all four 1D columns and the 1D NMOS C–V sweep (`genius/nmos_cap.inp`).
4. Inspect results interactively:
   - Click any finished structure node (`silicide.str`) and click **1D Profile / SRP** to compare `NetDoping` and the 1D Poisson equilibrium carrier profile (`Carriers_eq (SRP)`) directly against the auto-discovered SRP CSVs in `reference/csv/`.
   - Click the `nmos_cap` electrical node and open **Curves** (C–V), **n, p vs VG**, or **n, p(y) vs VG** (depth profiles across all 71 gate biases from $-4\text{ V}$ to $+3\text{ V}$).
   - Click **📄 Report** to build the self-contained HTML report overlaying all four SRP profiles, UCB's TSUPREM4 profiles, Table 8 film/sheet-resistance checks, and Fig. 10 NMOS gate C–V.

## Files

- `process.in` — UCB CMOS161 process deck with `#|` 1D calibration report annotations.
- `layout/ucbcmos161.gds`, `layout/ucbcmos161.lyp`, `layout/devices.json` — GDS layout and the four 1D `"point"` device definitions.
- `genius/nmos_cap.inp` — 1D MOS capacitor quasi-static C–V test (`IALM`, `vandort=on`, `poly_depletion=on`).
- `reference/ucbcmos161_1d.json`, `reference/csv/` — Measured SRP profiles (Figs. 6–9), UCB TSUPREM4 profiles, NMOS C–V (Fig. 10), and 1D Table 8 scalar benchmarks.
