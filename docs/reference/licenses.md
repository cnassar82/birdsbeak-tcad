# Licenses, Citations, and Developer Notes

## Licensing

Bird's Beak TCAD combines new GPL-3.0 code with two upstream open-source simulators whose original license terms are preserved untouched:

- **Bird's Beak TCAD Wafer Fab, Viewer, Example Projects, Packaging, and Manual:** GNU General Public License v3.0 (`LICENSE`).
- **SUPREM-IV.GS (`suprem4/`):** Original Stanford University license and Cogenda patches (`suprem4/README`).
- **Genius Open-Source Edition (`Genius-TCAD-Open/`):** GNU General Public License v3.0 and third-party notices (`Genius-TCAD-Open/COPYRIGHT`, `Genius-TCAD-Open/LICENSE.GPL3`).
- **Bundled geometry-core libraries (`suprem4/core/third_party/`):** CDT (MPL-2.0) and Mmg (LGPL v3+).
- **Public manuals and teaching flows (`Manuals/`, `process_flows/`):** Attribution listed in top-level `NOTICE`.

## Citation

If you use Bird's Beak TCAD in teaching or research, please cite the software metadata in `CITATION.cff` alongside the original Stanford SUPREM-IV.GS and Cogenda Genius references and the respective RIT / UC Berkeley process-flow publications.

## Developer Technical Notes

Detailed implementation, calibration, and audit engineering notes live in `suprem4/doc/`:

- `suprem4/doc/ucb161_key_findings_20261225.md` and `suprem4/doc/ucb_cmos161_benchmark.md` — UCB CMOS 161 calibration against measured curves and BSIM3 SPICE cards, SRP/C–V/sheet-resistance validation, and activation kinetics.
- `suprem4/doc/calibration_lessons_rit100_20261225.md` — RIT 100 nm Advanced CMOS calibration against Athena/Atlas.
- `suprem4/doc/dual_pearson.md`, `suprem4/doc/implant_tilt.md`, and `suprem4/doc/monte_carlo_implant.md` — Dual-Pearson tables, tilted implants, and Monte Carlo BCA implantation.
- `suprem4/doc/hollauer_models_20261227.md` and `suprem4/doc/five_stream_audit_20261227.md` — Experimental `five.stream` pair diffusion, `eta` diffuse-interface oxidation, and RIT wet oxidation rate fit.
- `suprem4/doc/solver_speed_20261228.md` — v0.49 block-LU diffusion/flow solver and binary geometry-core mesh hand-over benchmarks.
- `suprem4/doc/meshing_findings_20261224.md`, `suprem4/doc/mesh_speed_audit_20261128.md`, and `suprem4/doc/mesh_transparency_20261128.md` — Geometry core meshing, `keep.grid`, and performance audits.
- `suprem4/doc/process3d_design.md` — 3D process simulation (`process3d`) architecture and numerics.
- `suprem4/doc/roadmap_2d_cmos_25nm.md` — Long-term 2D CMOS TCAD roadmap.
