# Licenses, Citations, and Developer Notes

This chapter summarizes the component licenses across the Bird's Beak TCAD repository, explains how to cite the software and upstream simulators in publications, and indexes the engineering calibration and audit notes in `suprem4/doc/`.

## Licensing

Bird's Beak TCAD combines new GPL-3.0 software with two upstream open-source simulators and several bundled libraries. Every upstream component retains its original copyright and license terms untouched:

- **Bird's Beak TCAD Wafer Fab, Viewer, 3D Process Simulator, Example Projects, Packaging, and Manual** (`workbench/`, `suprem_viewer/`, `process3d/`, `decks/`, `docs/`, `packaging/`, `install.sh`, `Dockerfile`): GNU General Public License v3.0 (top-level `LICENSE`).
- **SUPREM-IV.GS** (`suprem4/`): Original Stanford University license (permitting use, copying, modification, and distribution, excluding commercial resale, lease, license, or other commercial transactions) and Cogenda Pte Ltd patches under the same terms (`suprem4/README`).
- **Genius Open-Source Edition** (`Genius-TCAD-Open/`): GNU General Public License v3.0 (Copyright (C) 2008 Cogenda Pte Ltd) and third-party notices (`Genius-TCAD-Open/COPYRIGHT`, `Genius-TCAD-Open/LICENSE.GPL3`).
- **Bundled meshing and geometry libraries:**
    - **CDT** (`suprem4/core/third_party/cdt/LICENSE` and `suprem4/src/third_party/cdt/LICENSE`): Mozilla Public License 2.0 (MPL-2.0).
    - **Mmg** (`suprem4/core/third_party/mmg/LICENSE`, `suprem4/core/third_party/mmg/COPYING.LESSER`): GNU Lesser General Public License v3 or later (LGPL-3.0-or-later).
    - **Clipper2** (`suprem4/src/third_party/clipper2/LICENSE`): Boost Software License 1.0 (BSL-1.0), linked by default for the `--domain-offset` deposition backend.
- **Bundled browser code editor** (`suprem_viewer/webapp/static/vendor/codemirror.js`): CodeMirror 6 and Lezer packages under the MIT License (`suprem_viewer/webapp/static/vendor/codemirror.LICENSE.txt`).
- **Public manuals and teaching flows** (`Manuals/`, `process_flows/`): Attribution listed in top-level `NOTICE` (with calibration source details in `process_flows/CALIBRATION_SOURCES.md`).

## Citation

If you use Bird's Beak TCAD in teaching or research, cite the machine-readable software metadata in top-level `CITATION.cff` alongside the original Stanford SUPREM-IV.GS and Cogenda Genius references, plus the corresponding RIT or UC Berkeley process-flow publications when reporting results from those flows.

## Developer Technical Notes

Detailed calibration, modeling, meshing, and performance engineering notes live in `suprem4/doc/`. Start with the topic closest to your work:

### Calibration and Benchmarks

- `suprem4/doc/ucb161_key_findings_20261225.md` and `suprem4/doc/ucb_cmos161_benchmark.md`: UCB CMOS 161 calibration against measured curves and BSIM3 SPICE cards (alongside the earlier 2026-11-30 benchmark), SRP/C-V/sheet-resistance validation, and activation kinetics.
- `suprem4/doc/calibration_lessons_rit100_20261225.md`: RIT 100 nm Advanced CMOS calibration against Athena and Atlas reference simulations.

### Implantation, Diffusion, and Oxidation Models

- `suprem4/doc/dual_pearson.md`, `suprem4/doc/implant_tilt.md`, and `suprem4/doc/monte_carlo_implant.md`: Dual-Pearson tables (Tasch 1989 and University of Texas), tilted and rotated implant geometry, and amorphous/crystalline Monte Carlo BCA implantation.
- `suprem4/doc/hollauer_models_20261227.md` and `suprem4/doc/five_stream_audit_20261227.md`: Experimental `five.stream` pair diffusion (including `{311}` defects, EOR dislocation loops, and dopant clustering), `eta` diffuse-interface oxidation, and the RIT/UCB wet oxidation rate fit.

### Solvers, Meshing, and Architecture

- `suprem4/doc/genius_speed_20261230.md`: v0.5 table-driven Genius DDML1 assembly, IALM mobility split, Jacobian reuse, and verification benchmarks.
- `suprem4/doc/solver_speed_20261228.md`: v0.49 dense-block LU diffusion/flow solver and binary geometry-core mesh hand-over benchmarks.
- `suprem4/doc/meshing_findings_20261224.md`, `suprem4/doc/mesh_speed_audit_20261128.md`, and `suprem4/doc/mesh_transparency_20261128.md`: Geometry core meshing, `keep.grid` behavior, and meshing performance audits.
- `suprem4/doc/process3d_design.md`: 3D process simulation (`process3d`) architecture and numerics.
- `suprem4/doc/roadmap_2d_cmos_25nm.md`: Long-term 2D CMOS TCAD roadmap down to 25 nm.
