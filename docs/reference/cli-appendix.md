# Appendix: Direct Simulator Invocation

This appendix documents how to invoke SUPREM-IV, Genius, and the installation self-test directly from the command line for batch scripts, custom regression harnesses, and CI pipelines. Examples assume `PREFIX` points to your installation directory (by default `~/birdsbeak` when installed with `install.sh`).

!!! note "Use Wafer Fab for interactive work"
    Bird's Beak TCAD is built around **Bird's Beak TCAD Wafer Fab** (`"$PREFIX/bin/tcad-fab"`), which manages mask rendering, caching, run limits, and Genius device coupling automatically. Use direct binary invocation only when scripting outside the Wafer Fab.

## Running SUPREM-IV

An installation under `PREFIX` provides a self-contained wrapper at `$PREFIX/bin/suprem4` (or `suprem4/bin/suprem4` in a source checkout, where `SUPREM4_BUILD=<dir>` overrides the default `build/latest` target). Run a plain SUPREM-IV deck by redirecting it to standard input:

```bash
"$PREFIX/bin/suprem4" < my_deck.in
```

Avoid calling the raw binary under `$PREFIX/share/birdsbeak/suprem4/bin/suprem4` directly unless you replicate the wrapper's environment. The wrapper configures:

- **Runtime data paths:** `SUPREM4_HOME`, `SUP4KEYFILE` and `KEYFILE` (`data/suprem.uk`), `SUP4MODELRC` (`data/modelrc`), `SUP4IMPDATA` and `IMPFILE` (`data/sup4gs.imp`), `DAMFILE` (`data/sup4gs.dam`), and `SUP4MANDIR` (`help/`).
- **Thread and BLAS reproducibility defaults:** `OMP_WAIT_POLICY=passive`, `OPENBLAS_NUM_THREADS=1`, and `OPENBLAS_CORETYPE=Haswell` on CPUs advertising `avx2` and `fma` (any of these can be overridden in your calling shell; see [Settings & Advanced Options](settings.md)).

To inspect built-in command documentation from the help pages under `$SUP4MANDIR`, pipe `man <command>` to SUPREM-IV:

```bash
printf 'man diffuse\nquit\n' | "$PREFIX/bin/suprem4"
```

## Running Genius

Genius requires `GENIUS_DIR` to point at its installation prefix (`$PREFIX/lib/genius`, which contains `lib/` with material libraries and hooks such as `gnuplot_hook.so`). For reliable headless and CI execution, invoke it with the same environment the Wafer Fab uses:

```bash
GENIUS_DIR="$PREFIX/lib/genius" HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 \
    "$PREFIX/lib/genius/bin/genius.LINUX" -i my_device.inp
```

- `HWLOC_COMPONENTS=-gl` stops Open MPI's hwloc layer from probing X11/OpenGL devices on headless or remote hosts (unset `DISPLAY` as well if an X server is unreachable).
- `OMP_NUM_THREADS=1` prevents OpenMP thread oversubscription inside PETSc and BLAS routines.

For large 3D devices, you can split a single Genius run across MPI processes with Open MPI (the same flags used by `workbench/tcad_paths.py`):

```bash
GENIUS_DIR="$PREFIX/lib/genius" HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 \
    mpirun -np 2 --oversubscribe --bind-to none \
    "$PREFIX/lib/genius/bin/genius.LINUX" -i my_3d_device.inp
```

Small 2D devices gain nothing from MPI; stick to a single process unless your 3D mesh has hundreds of thousands of unknowns.

## Installation Self-Test

To verify an installed prefix non-interactively in CI or after an upgrade, run:

```bash
"$PREFIX/bin/tcad-selftest"
```

`tcad-selftest` resolves every tool through the Wafer Fab's own path lookup (`workbench/tcad_paths.py`) and runs five checks:

1. **SUPREM-IV process simulation:** runs a 1D boron implant into n-type silicon followed by a 1000 °C anneal and checks that `check.str` forms a p-n junction.
2. **Mask deck rendering:** renders `decks/rit_advcmos2014/process.in` for its `nmos` layout (`layout/devices.json`) into plain SUPREM-IV cards.
3. **Genius device simulation:** runs the forward sweep of the starter diode deck (`workbench/templates/starter_genius.inp`) and verifies both `diode_forward.vtu` (including `potential[V]`) and `forward_iv.dat`.
4. **Wafer Fab (browser):** launches `suprem_viewer/webapp/server.py --no-browser --fab` on an ephemeral port with a private cache directory, fetches `fab.html`, `vendor/codemirror.js`, and `js/fab/main.js`, and authenticates against `api/fab/decks` using the `X-OTV` header.
5. **Python packages:** verifies that the Wafer Fab virtual environment imports `numpy`, `scipy`, `matplotlib`, `gdstk`, `mistune`, and `PIL`.

When all five checks pass, `tcad-selftest` exits `0` and removes its temporary working directory. Pass `--keep` to preserve the generated files and logs (`run.log`, `fab.log`) for inspection; on any failure, the script exits `1` and keeps the temporary directory automatically.
