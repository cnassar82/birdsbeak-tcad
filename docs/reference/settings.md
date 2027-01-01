# Settings & Advanced Options

This chapter documents the configuration knobs available in Bird's Beak TCAD, from the Wafer Fab's **Settings…** dialog and watchdog limits to simulator path overrides, MPI core controls, and compiled-in SUPREM-IV developer switches.

Click **Settings…** in the **Design** section of the Wafer Fab's DOE panel to configure SUPREM-IV defaults and run limits without touching shell environment variables. Settings are stored in `$XDG_CONFIG_HOME/birdsbeak/settings.json` (typically `~/.config/birdsbeak/settings.json`). If you upgraded from v0.46 or earlier, existing settings under `$XDG_CONFIG_HOME/open-tcad/settings.json` remain active until your first save under the new path.

## Curated SUPREM-IV Options in Settings

The **SUPREM-IV options** section of the Settings dialog exposes five high-impact parameters registered in `workbench/tcad_paths.py` (`SUPREM_OPTIONS`). They override compiled-in defaults in `suprem4/src/include/suprem_options.h` and the geometry core (`suprem4/core/src/capi.cpp`, `suprem4/src/oxide/geometry_core.c`). Leaving a field blank keeps the built-in default.

| Setting | Environment Variable | Default | Effect |
|---|---|---|---|
| **Mesh point limit** | `SUPREM4_MAX_POINTS` | `25000` | Soft point-count cap enforced by the geometry core before diffusion PDE solves. You can also override it per deck with `method max.points=N` (or alias `max.nodes=N`; `0` removes the cap). |
| **Point budget factor** | `SUPREM4_POINT_BUDGET` | `1.5` | Multiplicative node-growth cap per geometry update (`factor * old_points + 2000` when `factor > 1.05`). If an incremental update exceeds this budget, the geometry core discards it and tries bounded mesh regeneration instead (`0` disables the relative cap). |
| **Minimum element layers across thin dielectric films** | `SUPREM4_THIN_FILM_LAYERS` | `4` | Minimum number of triangle layers enforced across thin dielectric films (up to 30 nm thick by default) before non-oxidizing diffusions, preventing discrete dopant leakage across a single-element gate oxide. Setting a value below `2` disables thin-film subdivision. |
| **Skip inert anneals below (°C)** | `SUPREM4_MIN_DIFFUSION_TEMP` | `700` | Skips the dopant-diffusion solve during inert anneals (and during the sub-threshold portion of inert heating or cooling ramps) below this temperature. Below 700 °C, dopants barely move, diffusion models calibrated for 700 to 1200 °C can underflow (such as during a 400 °C metal sinter), and a 650 °C silicide RTA would otherwise deactivate source/drain junctions to 650 °C solid solubility. Silicide growth, solid-phase epitaxial regrowth (SPER), and low-temperature activation still run, so a 600 °C SPER anneal works as expected. Oxidations and dopant predepositions are always solved. With `CoSi2` in the structure the default limit is 500 °C, and ramps crossing 700 °C split at 700 °C so active silicon doping is preserved in the colder segment; a value set here applies to every anneal. |
| **Device mesh: thickest gate oxide (µm)** | `SUPREM4_DEVICE_GATE_OXIDE_MAX_UM` | `0.1` | Used only by `regrid device` when building the mesh for Genius. Places fine silicon rows (0.2 to 1 nm) under every polysilicon or metal gate sitting on an oxide up to this thickness. Raise it for thick-oxide or high-voltage gates; the process mesh ignores it. |

!!! note "Cache invalidation on option changes"
    Changes to SUPREM-IV options apply to every new SUPREM-IV run started afterward. Because these options are part of each wafer's cache key, changing any of them forces affected wafers to run again from the start.

## Run Limits

The **Run limits** section of the Settings dialog configures the watchdog (`workbench/run_guard.py`) that monitors each SUPREM-IV run's log and stops runaway jobs early. When a limit trips, the wafer is marked failed with the exact trigger reason so you can adjust the deck or raise the limit and rerun.

| Limit | `settings.json` Key (`run_limits`) | Default |
|---|---|---|
| Stop when a diffusion is solved on more points than | `max_points` | `50000` |
| Stop when a mesh event makes more points than | `max_event_points` | `150000` |
| Stop when the log is silent for (s) | `stall_s` | `1800` |
| Stop when diffusion steps take longer than (s, median; 0 = off) | `step_s` | `0` (off) |
| Diffusion steps in that median | `window` | `8` |
| Stop a case after (hours, 0 = no limit) | `case_hours` | `0` (no limit) |

The slow-step rule (`step_s`) is disabled by default because wall-clock time per diffusion step depends as much on machine load as on the physics of the run: a fixed threshold can kill healthy runs when several wafers share the host. Enable `step_s` only on a dedicated machine, setting it well above the slowest healthy step you expect. Non-converging steps are already stopped by SUPREM-IV itself (`ERROR: diffusion retry budget exhausted`), hangs by `stall_s`, and mesh blow-ups by the point limits. To cap total wall time per wafer, set `case_hours`.

## Simulators, Folders and Cores

### Simulator Paths and Directories

The Wafer Fab locates simulators and working directories in strict precedence order (`workbench/tcad_paths.py`):

1. **Environment variables:** `TCAD_SUPREM4`, `TCAD_GENIUS`, `TCAD_GENIUS_DIR`, `TCAD_PROJECTS`, and `TCAD_RUNS` (a global run-directory override that redirects all projects' outputs into one folder).
2. **Saved settings:** keys `suprem4`, `genius`, `genius_dir`, `projects`, and `runs` inside `settings.json`.
3. **Installed prefix:** `PREFIX/bin/suprem4`, `PREFIX/lib/genius/bin/genius.LINUX`, and the `--projects` path recorded in `PREFIX/share/birdsbeak/install.json` by `install.sh`.
4. **Source checkout:** `suprem4/bin/suprem4`, `Genius-TCAD-Open/build/install/bin/genius.LINUX`, and `~/tcad_projects`.

The **In use** section at the bottom of the Settings dialog displays the resolved SUPREM-IV, Genius, and Projects folder paths, together with the active `settings.json` path.

### Server Environment Variables

Wafer Fab web-server variables use the `BIRDSBEAK_` prefix (legacy `OPEN_TCAD_` names from v0.46 and earlier still work as fallbacks):

- `BIRDSBEAK_VIEWER_TOKEN`: fixed browser access token (must be at least 16 characters; shorter values are ignored and the generated token in `~/.cache/birdsbeak/viewer_token` is used instead).
- `BIRDSBEAK_WEBGL_HOST` and `BIRDSBEAK_WEBGL_PORT`: bind address and port (defaults: `127.0.0.1` and ephemeral port `0`; set `0.0.0.0` and `8765` when publishing a Docker container port).
- `BIRDSBEAK_VIEWER_IDLE`: idle shutdown timeout in seconds when no browser tab is pinging the server (default `120`).
- `BIRDSBEAK_VIEWER_LOG`: set to any non-empty value to print HTTP request logs.

### Parallel Execution and Genius CPU Cores

Parallelism controls live under **Runs in parallel** in the DOE panel (global limits are also accessible from the header running-jobs indicator):

- **Workers** (per deck, saved in the deck's design file): maximum concurrent SUPREM-IV runs or Genius tests for the active deck.
- **Genius cores** (labeled **Genius CPU cores (MPI per run)** in the header running-jobs menu; stored as `genius_cores` in `settings.json`, default `1`, overridden by `TCAD_GENIUS_CORES`): runs each Genius job across this many MPI processes via Open MPI (`mpirun -np N --oversubscribe --bind-to none`). Results match a single-core run. Use more than 1 core only for large 3D devices: because sparse linear solves are memory-bandwidth bound, 2 cores on a 4-core laptop give roughly a 1.2x to 1.4x speedup on a 500k-unknown 3D device, while small 2D devices see no gain. Concurrent Genius tests share the core budget, so raising **Genius cores** reduces how many device tests run simultaneously.
- **CPU cores, all decks** (`fab_slots` in `settings.json`, default: host CPU count): shared CPU core cap across all decks running on the server. Each SUPREM-IV process counts as 1 core; each Genius test counts as `genius_cores`.
- **3D jobs, all decks** (shown for masked decks; `fab_slots_3d` in `settings.json`, default `1`): limits concurrent `process3d` runs and 2.5D/3D Genius jobs across all decks so memory-heavy 3D runs do not exhaust host RAM.

## Additional Built-In SUPREM-IV Defaults (Developer Reference)

Beyond the five curated Settings options, `suprem4/src/include/suprem_options.h` compiles in the following validated defaults. Production users rarely need to override them:

- **Geometry, etch, and deposition:** `SUPREM4_PROCESS_SURFACE=1`, `SUPREM4_DEPOSITION_GEOMETRY=domain` (when built with `-DSUPREM_DOMAIN_OFFSET`, enabled by default in `build_native64.py`), `SUPREM4_MATERIAL_DOMAINS=oxide`, `SUPREM4_MESH_PATCH_REMOVAL=1`, `SUPREM4_POLYGON_ETCH=1`, `SUPREM4_POLYGON_DEPOSIT=1`, `SUPREM4_PLANAR_DEPOSIT=1`, `SUPREM4_NATIVE_DEPOSIT=1`, `SUPREM4_NATIVE_MIN_UM=0.002`, `SUPREM4_NATIVE_JOIN_CAP=1`.
- **Oxidation and viscous flow FE solver:** `SUPREM4_FE_OXIDANT_P1=1`, `SUPREM4_FE_BBAR_P1=1`, `SUPREM4_FE_LINEAR_TRACE=1`, `SUPREM4_FE_EARLY_ACCEPT=1`, `SUPREM4_FE_WARM_ITER=12`.
- **Diffusion and remeshing:** `SUPREM4_CHARGED_FLUX=sg`, `SUPREM4_OXIDE_REL_STEP=0.05`, `SUPREM4_AUTO_REGRID=1`.
- **Silicide formation:** `SUPREM4_SILICIDE_PUSH_NM=7.0` (exponential decay length in nm of dopant snowplow push-out ahead of growing Co and Ni silicides; set `0` to disable push-out), `SUPREM4_NISI2_TNUC=700` (temperature in °C at which $\text{NiSi}\to\text{NiSi}_2$ nucleation takes 60 s on crystalline silicon; set `0` for no nucleation barrier).

### Reproducible BLAS Kernels

The `suprem4` launcher sets `OPENBLAS_NUM_THREADS=1`, `OMP_WAIT_POLICY=passive`, and `OPENBLAS_CORETYPE=Haswell` (when `OPENBLAS_CORETYPE` is unset and `/proc/cpuinfo` advertises both `avx2` and `fma`, which covers nearly every x86-64 PC since 2013). Without pinning `OPENBLAS_CORETYPE`, OpenBLAS picks architecture-specific kernels that differ in the last floating-point bit; during oxidation, an adaptive mesh can amplify that last-digit difference into a slightly different mesh and electrical result. Set `OPENBLAS_CORETYPE` explicitly in your environment if you want a different target. On older processors without AVX2 and FMA, decks still run, though results can differ slightly from the shipped validation reports.

### Solver and Transfer Regression Switches

For regression comparisons against v0.48 (SUPREM-IV) and v0.49 (Genius):

- `SUPREM4_DIFF_SOLVER=umfpack` restores UMFPACK in place of the v0.49 dense-block LU diffusion solver (`SUPREM4_DIFF_SOLVER=blklu` selects the legacy block solver).
- `SUPREM4_FE_SOLVER=umfpack` restores UMFPACK in place of the v0.49 dense-block LU flow/oxidation solver.
- `SUPREM4_CORE_TEXT=1` restores text mesh hand-over to the geometry core in place of binary transfer. (Text transfer is also selected automatically whenever `SUPREM4_CORE_DUMP_EVERY`, `SUPREM4_DEPOSIT_DUMP`, or `SUPREM4_DIAG_LIVE_TRIANGLES` is enabled.)
- `GENIUS_ASSEMBLY=legacy` restores the original per-element DDML1 semiconductor assembly in place of the v0.5 table-driven fast path.
- `GENIUS_ASSEMBLY=check` runs both the v0.5 fast assembly and legacy assembly on every DDML1 solve and compares residual and Jacobian entries. The first line it prints is the largest difference, the second the largest one that rounding of the solution does not explain.

### Disabling Switches

Options read through `suprem_option()` (every default listed in `suprem_options.h`, as well as `SUPREM4_CORE_TEXT`, `SUPREM4_CORE_DUMP_EVERY`, `SUPREM4_DIAG_LIVE_TRIANGLES`, and `SUPREM4_DEPOSIT_DUMP`) treat `0`, `off`, `no`, `false`, `legacy`, or an empty string as disabled, turning off the feature or reverting that subsystem to legacy behavior.

Diagnostic and trace variables read directly via `getenv()` (such as `SUPREM4_MESH_DIAG`, `SUPREM4_SNAP_DIAG`, `SUPREM4_SPLIT_DIAG`, and `SUPREM4_REPAIR_DUMP`) check only whether the variable is present in the environment. To disable them, unset the variable (`unset VAR`) rather than setting it to `0`.
