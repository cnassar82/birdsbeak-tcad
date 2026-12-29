# Installation

You interact with Bird's Beak TCAD through **Bird's Beak TCAD Wafer Fab** (`tcad-fab`), a browser GUI that orchestrates SUPREM-IV and Genius. This chapter covers the four supported installation paths so you can pick the one that best fits your operating system and workflow:

- **Docker** if you want the fastest start with no compilation on Linux, macOS, or Windows.
- **WSL2** if you are on Windows 10/11 and want native Linux CPU speed.
- **`./install.sh`** if you run Ubuntu, Debian, or Fedora natively and want a local source build.
- **Manual build** if you run another Linux distribution or manage custom PETSc/VTK trees.

## Option 1: Docker (Windows, macOS, and Linux)

Pull and run the pre-built image from GitHub Container Registry (no compilation needed):

```bash
docker run --rm -p 127.0.0.1:8765:8765 -v "$HOME/tcad_projects:/work" ghcr.io/cnassar82/birdsbeak-tcad:latest
```

*(In Windows Command Prompt, replace `"$HOME/tcad_projects:/work"` with `"%USERPROFILE%\tcad_projects:/work"`.)*

Open the `http://localhost:8765/fab.html#t=...` URL printed in the terminal. The port binds strictly to `127.0.0.1` so the server is reachable only from your machine.

For one-click launch (which pulls the newest image, waits until Wafer Fab answers, and opens your browser automatically), use the launcher for your OS:

- **Windows:** `packaging/windows/run-docker.bat`
- **macOS:** `packaging/macos/run-docker.command`
- **Linux:** `packaging/linux/run-docker.sh`

From a Git checkout, you can also run `docker compose up` (note that `compose.yaml` mounts `./tcad_projects` inside the checkout unless you set `TCAD_PROJECTS`), or build the image locally with `docker build -t birdsbeak-tcad:latest .`.

Practical notes for Docker:

- **Projects and settings persist outside the container:** The `docker run` command above and all three one-click launchers store your projects in `~/tcad_projects` (`%USERPROFILE%\tcad_projects` on Windows) and keep Wafer Fab settings in `.birdsbeak` inside that folder. The container runs as the owner of `/work`, so generated files keep your user ownership. If you run the manual `docker run` command on Linux, create the folder first (`mkdir -p ~/tcad_projects`); if Docker creates a missing mount directory, it belongs to `root` (the one-click launchers create it for you).
- **Updating:** The one-click launchers pull the latest image on every start (falling back to the local image when offline). With the plain `docker run` command, run `docker pull ghcr.io/cnassar82/birdsbeak-tcad:latest` first.
- **macOS Gatekeeper:** macOS blocks scripts downloaded directly from the web on first run. Double-click `run-docker.command` once, then open **System Settings → Privacy & Security** and click **Open Anyway**. A script from `git clone` is not quarantined.
- **Apple Silicon Macs:** The published image is x86-64 and runs under emulation, so it is slower than native x86-64. `run-docker.command` sets `DOCKER_DEFAULT_PLATFORM=linux/amd64` automatically; with the plain `docker run` command, add `--platform linux/amd64` right after `docker run`.
- **macOS test coverage:** The launcher and one example in Wafer Fab have been tested on an Intel Mac running macOS 15 with Docker Engine. Apple Silicon and Docker Desktop on macOS have not been tested; please report what you observe.
- **Memory limit:** On Windows and macOS, Docker Desktop's VM memory limit applies to all concurrent simulations. The 3D nanosheet example needs up to 2.6 GB per concurrently running device.

## Option 2: Windows 10/11 via WSL2

To run at full native Linux CPU speed on Windows 10/11, run the PowerShell installer. It configures Bird's Beak TCAD inside WSL2 and adds **Bird's Beak TCAD Wafer Fab** shortcuts (which open Wafer Fab in your Windows browser) to your Desktop and Start Menu:

```powershell
irm https://raw.githubusercontent.com/cnassar82/birdsbeak-tcad/main/packaging/windows/install-wsl2.ps1 | iex
```

From a local source checkout, run:

```powershell
powershell -ExecutionPolicy Bypass -File packaging\windows\install-wsl2.ps1
```

If WSL2 does not yet have `Ubuntu-24.04` (or `Ubuntu`), the script installs `Ubuntu-24.04` and exits: reboot Windows if prompted, finish creating your Linux username and password, and run the command again. Compiling from source takes roughly 15 minutes on four CPU cores. Your projects are stored in `~/tcad_projects` inside the WSL2 distro (accessible from Windows Explorer at `\\wsl.localhost\Ubuntu-24.04\home`).

## Option 3: Automated Linux Source Install (`install.sh`)

Supported distributions: **Ubuntu 24.04 / 26.04**, **Debian 12+**, and **Fedora 41+**.

```bash
git clone https://github.com/cnassar82/birdsbeak-tcad.git
cd birdsbeak-tcad
./install.sh --prefix "$HOME/birdsbeak" --deps install
```

With `--deps install`, `install.sh` installs the required system packages, compiles 64-bit SUPREM-IV and Genius (with the built-in native `.vtu` writer), creates `PREFIX/venv`, writes the desktop menu entry (`~/.local/share/applications/birdsbeak-fab.desktop`), and runs `tcad-selftest` to verify the full toolchain end to end.

Start **Bird's Beak TCAD Wafer Fab** (`tcad-fab`) from your desktop application menu or from a terminal:

```bash
~/birdsbeak/bin/tcad-fab
```

You can optionally pass a process deck path (`~/birdsbeak/bin/tcad-fab path/to/process.in`) to open it directly. See the [Wafer Fab (`tcad-fab`) Guide](wafer-fab.md) for daily usage.

### Updating without recompiling

After `git pull`, you can update Wafer Fab, the Viewer, examples, docs, launchers, and Python packages without recompiling SUPREM-IV and Genius:

```bash
./install.sh --update
```

By default, `--update` looks in `~/birdsbeak`, then falls back to `~/open-tcad` (the default prefix up to v0.46). For any other installation directory, pass `--prefix DIR`. It also preserves the installation's recorded `--projects` path unless you override it with `--projects DIR`.

During `--update`, the installer checks whether the pulled commits modified SUPREM-IV sources/data files (models, implant tables) or Genius sources, and warns if a full `./install.sh` rebuild is needed. It then runs `tcad-selftest`. Your projects folder is never modified; examples you already copied into it keep their existing decks (use **Examples… → New copy** in Wafer Fab when you want a fresh copy of an updated example).

### Installer Options

| Option | Description |
|---|---|
| `--prefix DIR` | Installation prefix (default: `~/birdsbeak`) |
| `--projects DIR` | Persistent projects folder (default: `~/tcad_projects`), preserved across updates |
| `--jobs N` | Parallel build jobs (default: CPU count via `nproc`, or `2`) |
| `--deps print\|install\|skip` | Show the package-manager command, install packages automatically, or skip (default: `print`) |
| `--no-genius` | Build SUPREM-IV and Wafer Fab only (skip Genius) |
| `--no-gui` | Build the simulators only (no Wafer Fab, Python venv, desktop entry, or self-test) |
| `--with-vtk DIR` | Link Genius against an existing VTK 5.x tree instead of the native `.vtu` writer |
| `--python PYTHON` | Base `PREFIX/venv` on this Python interpreter (default: `python3` or `/usr/bin/python3`, whichever has `venv` and `ensurepip`) |
| `--no-desktop` | Skip installing `~/.local/share/applications/birdsbeak-fab.desktop` |
| `--no-selftest` | Skip running `tcad-selftest` after installation |
| `--update` | Reinstall everything except the compiled simulators (cannot be combined with `--no-gui`) |

## Option 4: Manual Build

See [INSTALL.md](https://github.com/cnassar82/birdsbeak-tcad/blob/main/INSTALL.md) in the repository root for exact per-distribution package lists (including `libopenblas-dev` / `openblas-devel`) and step-by-step manual build commands for SUPREM-IV, Genius, and the Python virtual environment.

## Troubleshooting Installation

- **PETSc not detected:** Set `PETSC_DIR` to the directory containing `include/petscversion.h` (for example `/usr/lib/petscdir/petsc3.24/x86_64-linux-gnu-real` on Ubuntu) and rerun `./install.sh`. Ensure the real-scalar PETSc package (`libpetsc-real-dev` on Debian/Ubuntu) is installed rather than a complex-scalar build.
- **Optional ParaView:** Wafer Fab includes its own 2D/3D structure viewer for `.str`, `.vtu`, and TIF files. ParaView is optional and can be installed separately from [paraview.org](https://www.paraview.org/download/) if you want external post-processing of `.vtu` or `.cgns` meshes.
