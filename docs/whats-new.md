# What's New

This page records notable changes in each release of Bird's Beak TCAD, including model changes that affect simulation results and upgrade notes when a full rebuild is required.

## Bird's Beak TCAD v0.7

Released on 2 January 2027.

!!! warning "Upgrade with a full installation"
    Run `./install.sh`, not `./install.sh --update`: both SUPREM-IV and Genius changed, and `--update` keeps the previously compiled simulators. Your projects and settings remain intact. With Docker, pulling the new image is sufficient; it is the first image since v0.5.1 and includes everything in v0.6, which had no image.

- **AC and RF tests:** `test ac` computes Y- and S-parameters (with a Touchstone file), gate capacitances, $f_T$ and $f_{\max}$ of a transistor; `test cv` takes a frequency, such as `freq=1e6`, and plots that $C$–$V$ next to the quasi-static one ([Electrical Tests](device-simulation.md#electrical-tests)).
- **Genius's AC solver corrected for transistors:** its low-frequency conductances agree with the slope of the DC currents within 0.06 %, and all terminal currents add up to zero. Earlier versions were off by 0.2 to 68 % with the models Wafer Fab uses, or stopped.
- **Gate current solved with the device:** `gate_tunneling=` and `hot_carrier=on` now work with polysilicon, line, and resistive silicide gates in 2D and 3D, and all contact currents add up to zero. Direct tunneling has a new model, compared with published oxides: within about a factor of 2 for NMOS inversion at 1.46–2.0 nm, where v0.6.0 was 18 to 47 times too high ([Gate Tunneling](validation.md#12-gate-tunneling)). `gate_tunneling=fn` gives 7 to 22 times less current than before.
- **Density gradient in 2D:** `quantum=on|holes`, and new `both`, now work in 2D transistors. In MOS capacitors the threshold shift is within 7 mV of a Schrödinger–Poisson solution, where `vandort=on` is up to 76 mV too high ([Density Gradient](validation.md#13-density-gradient)). Devices with `quantum=` get a finer surface mesh.
- **The device mesh follows the channel doping:** the first silicon row under the gate is as thin as the inversion layer, 0.2 to 1 nm, where it was always 1 nm. Lightly doped transistors (UCB CMOS161 and CMOS180, RIT Sub-CMOS, PMOS150, silicon-on-glass) keep 0.9 to 1 nm. The on-current of the RIT 100 nm NMOS falls by 15 % and its threshold rises by 20 mV: the 1 nm row held its whole inversion layer ([Meshing](meshing.md#the-first-row-follows-the-channel-doping)).
- **Fixed:** `quantum=` together with `fermi=on` gave a threshold 57 to 59 mV too high; `fermi=on` was ignored in 3D tests; the mobility shown by the viewer in quantum inversion layers was 2 to 17 times too low; `regrid device surf.first=` below 1 nm had no effect.
- **Fixed aborts in Genius:** `impact=local` with IALM mobility on a processed transistor, and `hot_carrier=on` above 3 V on thin oxide.
- **Temperature and self-heating:** `physics temp=` sets the ambient temperature, `self_heating=lattice` lets the device heat itself, and `temps=250,300,350` on a transfer or diode test gives threshold voltage, leakage and its activation energy against temperature ([Temperature and self-heating](device-simulation.md#temperature-and-self-heating)).
- **Four tests in time:** voltage pulses with gate charge and reverse recovery (`test transient`), a resistor-loaded inverter (`test inverter`), particle strikes (`test see`), and light (`test optical`). None has been compared with measurements ([Validation](validation.md#14-self-heating-and-tests-in-time)).
- **Metal gates between two insulators:** the corners of the gate floated, up to 0.5 V from its potential. The fix raises the on-currents of the RIT 100 nm transistors by 0.6 to 1.2 %; $V_T$ moves by 0.1 mV.
- **Heat and transient solvers of Genius corrected:** a forward diode missed about 85 % of its heat, source and drain currents left out the displacement current through the oxide, and particle strikes crashed in 3D. This matters if you wrote such Genius files yourself.
- **Tunneling along a path:** `bbt=nonlocal` and `tat=nonlocal` follow the real shape of the bands in 2D devices, for leakage at gate corners, strongly leaking junctions, low temperature, and tunnel transistors. Within a factor of 2 of a published diode at 295–392 K without fitted tunneling constants; two more heavily doped diodes are not reproduced ([Leakage models](device-simulation.md#leakage-models), [Validation](validation.md#11-tunneling-in-junctions)).
- **Published band-to-band constants for silicon:** `bbt_constants=indirect` for `bbt=local` and `bbt=hurkx`. The defaults are unchanged.
- **Traps and hysteresis:** `trap` cards put trap levels or band tails into the silicon or at its interfaces, and `test hysteresis` shows how far $V_T$ shifts between the gate going up and down ([Traps](device-simulation.md#traps)).
- **Ageing:** `test bti`, `test hci` and `test tddb` estimate the $V_T$ shift under negative bias stress, hot-carrier damage, and the life of the gate oxide. The laws come from published samples and need your own constants for a real process; the hot-carrier test was up to 2 times too high and 3 to 5 times too low on two technologies it was not fitted to ([Validation](validation.md#15-traps-hysteresis-and-ageing)).
- **Transients with traps corrected:** terminal currents missed each other by 0.09 to 0.3 %.
- **Leakage and breakdown sweeps 2.4 to 4.7 times as fast** (`tat=on`, `bbt=`, `impact=local`), with the same currents.
- **Results on several Genius cores corrected:** surface scattering could be missing where the mesh is split (0.4 % too much drain current in one NMOS on three cores). Runs on one core, the default, were right.
- **Changed DC results:** breakdown and substrate current with both `vandort=on` and `impact=local`. The quasi-Fermi levels left out the van Dort shift.

## Bird's Beak TCAD v0.6

Released on 31 December 2026.

!!! warning "Upgrade with a full installation"
    Run `./install.sh`, not `./install.sh --update`. Both SUPREM-IV and Genius changed in v0.6 (silicide kinetics, Schottky barrier tunneling, trap-assisted tunneling, and gate currents), while `--update` keeps the previously compiled simulators. Your projects and settings remain intact. With Docker, pulling the new image is sufficient.

- **Cobalt and nickel silicides in SUPREM-IV and Genius:** Added `cobalt`, `cosi`, `cosi2`, `nickel`, `nisi`, and `nisi2` alongside `titanium` and `tisi2` ([Process Modeling](process-modeling.md#silicide)). Cobalt grows two-step `Co` → `CoSi` → `CoSi2` with nucleation kinetics; nickel grows `Ni` → `NiSi` → `NiSi2` (with nucleation kinetics on crystalline Si, low-temperature growth on amorphous Si, and direct `NiSi2` formation for Ni films $\le 4.8\,\text{nm}$). Growing Co and Ni silicides push dopants ahead of the interface with dose conservation; boron and arsenic diffuse in $\text{CoSi}_2$ at published rates, and ramps crossing 700 °C with $\text{CoSi}_2$ preserve active silicon doping.
- **Corrected $\text{TiSi}_2$ kinetics, transport, and device parameters:** $\text{TiSi}_2$ now shares the sub-nm carryover and restart bookkeeping of Co and Ni silicides (so split anneals and mid-anneal restarts conserve metal budget and dopant dose while keeping the 25.5 nm UCB CMOS161/CMOS180 step unchanged), fixes its interface dopant transport coefficient (`Trn.0=1.667 cm/s`), and uses physical Genius material properties (4.77 eV affinity, 16 µΩ·cm C54 resistivity with 0.38 %/K TCR, and 634 J/(kg·K) specific heat).
- **Schottky contacts with WKB barrier tunneling:** Added `CONTACT Type=SchottkyContact` with unified thermionic, thermionic-field, and field emission through the exact image-rounded parabolic barrier (`physics schottky_tunneling=on`, default electron/hole masses `0.19`/`0.16`), fixing zero-bias equilibrium on p-type silicon, Fermi/bandgap-narrowing consistency at source/drain doping, mesh-independent contact area and field capping, and `ACSWEEP` capacitance and KCL ([Device Simulation](device-simulation.md#schottky-contacts-and-resistive-silicides)).
- **Resistive silicides (`physics silicide_resistive=on`):** Exports silicide layers as Genius `Resistance` regions (`GLOBAL ResistiveMetal=true`) with temperature-dependent resistivity, Fermi bandgap narrowing at ohmic silicide/silicon interfaces, support for both directly exposed silicides (without aluminum pads, as in UCB CMOS161/CMOS180) and buried ILD-encapsulated gates (as in RIT 100 nm CMOS), and `MetalSchottkyInterface` support for resistive Schottky contacts.
- **Trap-assisted tunneling (`physics tat=on`):** Hurkx's field-enhanced SRH generation in Genius, off by default. Fitted to a published diode at 295 K, it predicts the same diode's current at 311–392 K within a mean 4 % (0.66–1.22× at single points, 0.1–1.9 V) ([Leakage models](device-simulation.md#leakage-models), [Model Validation](validation.md#11-tunneling-in-junctions)).
- **A switch for every leakage mechanism** in the **Physics…** form: `srh`, `srh_tau`, `auger`, `tat`, `impact`, `surface_recomb`, `gate_tunneling`, and `hot_carrier` join `bbt`, `dit`, and `schottky_tunneling`. The defaults leave terminal currents unchanged.
- **Corrected gate current in Genius:** Direct tunneling gave a current with every contact at 0 V, because the gate's Fermi level came from its material instead of `WorkFunction` and the levels in silicon left out the van Dort and quantum corrections. Hot-carrier injection gave a gate current at $V_{DS} = 0$. Exported quasi-Fermi levels are now flat at equilibrium.
- **Impact ionization with other models:** a `bvdss` or `diode` test with `impact=local` reset the file's Fermi statistics, traps, and band-to-band tunneling; it now keeps them.
- **`nonlocal` removed** from `impact=` and the Genius `MODEL` card: Genius accepted the word but had no such model. A deck that uses it now stops with an error.
- **Literature validation:** Benchmarked all five silicides and Schottky contacts against published growth, dopant redistribution, diode $I$–$V$/$C$–$V$, and contact-resistivity measurements ([Model Validation](validation.md#10-silicides-and-schottky-contacts) and `suprem4/doc/silicide_literature_validation_20261230.md`).

## Bird's Beak TCAD v0.5

Released on 30 December 2026 (`v0.5.0` and `v0.5.1` Docker/docs patch).

!!! warning "Upgrade with a full installation"
    Run `./install.sh`, not `./install.sh --update`. Both SUPREM-IV (`epitaxy`) and Genius (fast DDML1 assembly) changed in v0.5, while `--update` keeps the previously compiled simulators. Your projects and settings remain intact. With Docker, pulling the new image is sufficient.

- **4× to 6× faster Genius 2D electrical sweeps** with the same currents and extracted threshold voltages (matching v0.49 to solver rounding). Table-driven DDML1 semiconductor assembly, split node/edge IALM mobility, modified-Newton Jacobian reuse, and deferred nodal mobility evaluation cut full transfer + output sweep times dramatically:

    | 2D device sweep (transfer + output) | v0.49 | v0.5 |
    |---|---|---|
    | RIT Sub-CMOS NMOS, 2 µm (1 core) | 571 s | 93 s |
    | RIT Sub-CMOS NMOS, 2 µm (4 MPI ranks) | 191 s | 38 s |
    | UCB CMOS161 NMOS + PMOS, 2 µm (4 MPI ranks) | 1366 s | 334 s |

    Set `GENIUS_ASSEMBLY=legacy` to compare against the previous assembly path, or `GENIUS_ASSEMBLY=check` to cross-check both paths on every solve ([Settings](reference/settings.md#solver-and-transfer-regression-switches)).
- **Native 1D/2D `epitaxy` card in SUPREM-IV:** Added `epitaxy` to SUPREM-IV for blanket single-crystal silicon growth with in-situ doping, interleaved growth and diffusion (`time`, `temp`, `steps`, temperature ramps via `t.final`/`t.rate`, `rate`, `divisions`, `dy`), and gas-phase surface equilibrium matching Athena, TSUPREM-4, and `process3d` blanket syntax ([Process Modeling](process-modeling.md#epitaxy)).
- **New manual chapter, [Choosing Process Models](model-selection.md):** Side-by-side practitioner guide comparing all ion implantation (`gauss`, `pearson`, `dualpearson`, `montecarlo`), diffusion (`fermi`, `steady`, `two.dim`, `full.cpl`, experimental `five.stream`), and oxidation (`erfc`, `vertical`, `compress`, `viscous`, experimental `eta`) models, their physical assumptions, runtime trade-offs, and selection rules.
- **Manual accuracy and completeness pass:** Documented Monte Carlo BCA implantation (`montecarlo`) and `epitaxy` in [Process Modeling](process-modeling.md) and the [Command Reference](reference/commands.md); expanded [Structure Viewer](viewer.md) to cover 3D WebGL2 views, vector overlays, and SRP overlays; completed `test diode`, `quantum`, and `bbt` entries in [Device Simulation](device-simulation.md); removed retired Tk workbench references; reorganized [Example Flows](examples.md) into Supported and Unsupported tiers with all 13 shipped flows documented; updated [Getting Started](getting-started.md) to walk through a supported example; and added solver comparison switches and `BIRDSBEAK_` variables to [Settings](reference/settings.md).
- **Refreshed website, figures, and reports on the v0.5 solver:** Re-ran **UCB CMOS161** (with gate $C$–$V$ extended to `4 V` to match Fig. 10) and **UCB CMOS180** end to end through Wafer Fab (`0` errors), rebuilt their shipped HTML reports, added the **RIT Sub-CMOS 2014** `L = 2 µm` NMOS benchmark plots to the website, regenerated all website plots and screenshots in a unified style via `pages/tools/make_website_plots.py`, and revised the website copy for clarity.
- **Docker image:** Starting with v0.5, images are published solely under `ghcr.io/cnassar82/birdsbeak-tcad` (retiring the legacy `open_tcad` alias after v0.49).

## Bird's Beak TCAD v0.49

Released on 28 December 2026. Includes v0.48, which was not released separately.

!!! warning "Upgrade with a full installation"
    Run `./install.sh`, not `./install.sh --update`. SUPREM-IV's solver changed (and v0.48 updated default wet-oxidation parameters), while `--update` keeps the previously compiled simulators. Your projects and settings remain intact, but cached runs from earlier versions become stale and rerun automatically. With Docker, pulling the new image is sufficient.

- **2× to 3× faster SUPREM-IV runs** with identical models and parameters. Single-core wall-clock times for complete process flows on a laptop:

    | Process flow | v0.48 | v0.49 |
    |---|---|---|
    | UCB CMOS161, 1D PMOS source/drain | 52 s | 18 s |
    | UCB CMOS161 NMOS, 0.4 µm | 14 min | 7 min |
    | RIT Sub-CMOS NMOS, 2 µm | 29 min | 15 min |

    Genius electrical test runtimes are unchanged.

- **Small numerical shifts:** On an identical mesh, doping profiles agree with v0.48 within 0.5 %. After oxidation, remeshing can shift node positions slightly; in UCB CMOS161 NMOS, profiles move by up to 16 nm (for comparison, v0.48 itself shifts by up to 10 nm across OpenBLAS versions).
- **Benchmark reports at release time:** Threshold voltages and drive currents were not yet re-compared in v0.49 (the shipped reports and website stayed on v0.48 until v0.5).
- **Docker image transition:** Last release also published under the legacy image name `open_tcad`. Use `ghcr.io/cnassar82/birdsbeak-tcad` going forward.

## Bird's Beak TCAD v0.48

### Results that change

- **Thinner wet oxides:** Wet oxidation rates at 1000 °C and 1100 °C are refitted to oxides measured at RIT, which previously simulated 9 to 17 % too thick. On UCB CMOS161 (held out of the fit), field oxide error drops from +25 % to +8 %.
- **Shorter bird's beak:** The bird's beak shortens proportionally more than the flat field oxide thickness.
- **Modest transistor shifts:** Threshold voltages change by up to 8 mV on UCB CMOS161 (0.4 µm) and by 1 to 3 mV on RIT Sub-CMOS and PMOS150. See [How Fast Oxide Grows](diffusion-oxidation-models.md#how-fast-oxide-grows) for the comparison numbers and the card that restores the previous rate.
- **Updated UCB benchmarks:** UCB CMOS161 and CMOS180 were re-run and their reports updated. At the shortest gate lengths, PMOS thresholds sit within 20 mV of UCB's tables while NMOS thresholds sit about 75 mV below them. See [Validation](validation.md).
- **1D oxide etching fix:** `etch oxide dry` and `etch oxide isotropic` now remove oxide in 1D runs instead of silently doing nothing.

### Wafer Fab

- **In-browser layout editor:** Draw and edit GDSII masks directly in the browser. Click **Layout…** in the DOE panel to open a deck's GDS file with its layers, cells, and device cuts. See [Layout editor](wafer-fab.md#layout-editor).
- **Streamlined New project… dialog:** Choose either a **New layout** (which creates an editable NMOS transistor, its process deck, and three runnable devices) or import an existing GDS file. This replaces the separate 1D and plain 2D project templates; existing projects built from those templates continue to work. [Getting Started](getting-started.md) walks through this starter layout.
- **Faster RIT Sub-CMOS runs:** All four transistors complete in 2 h 47 min on a GitHub runner instead of 4 h 2 min, with identical results.

### Windows

- **Fixed Docker browser auto-open:** `run-docker.bat` opens the browser reliably again (previously it could stall waiting on an already-running server on some Windows machines).

### Experimental process models

- **`method five.stream`** models dopant–defect pairs, dislocation loops, and dopant clusters. **`method eta`** models diffuse-interface oxidation, including polysilicon oxidation.
- Both models are off by default and **uncalibrated**. On UCB CMOS161, `five.stream` slightly improves NMOS agreement but worsens PMOS agreement. See [Experimental Models](diffusion-oxidation-models.md#experimental-models).

## Bird's Beak TCAD v0.47

Released on 26 December 2026. Includes v0.46, which was not released separately.

- **New name:** Open TCAD was renamed **Bird's Beak TCAD**, after the tapered edge of a LOCOS field oxide. SUPREM-IV, Genius, and the CLI commands (`tcad-fab`, `suprem4`, `tcad-selftest`) keep their names.
- **Upgrading existing installations:** `./install.sh --update` updates an existing installation in place and keeps cached runs valid. New full installations default to `~/birdsbeak`; once you install there, you can remove `~/open-tcad`.
- **Preserved settings and projects:** Your projects and settings carry over automatically, including in Docker. Environment variables now use the `BIRDSBEAK_` prefix, while legacy `OPEN_TCAD_` names continue to work.
- **Updated addresses:** Repository at `cnassar82/birdsbeak-tcad` (the old URL redirects), container image at `ghcr.io/cnassar82/birdsbeak-tcad`, and documentation at `cnassar82.github.io/birdsbeak-tcad`. The old image name continued receiving builds through v0.49.
- **1D device support:** Added starter templates for a MOS capacitor, P-N diode, and bipolar transistor, a [diode electrical test](device-simulation.md#electrical-tests), and **1D Profile / SRP** overlays for comparing simulated doping profiles against measured SRP files.
- **New example:** [UCB CMOS161 in 1D](examples.md#1-ucb-cmos-161-1d-calibration-columns) runs only the 1D SRP columns and gate $C$–$V$ capacitor for fast calibration.
- **Reorganized Examples… menu:** Lists the two UCB CMOS161 flows first, followed by RIT Sub-CMOS and RIT PMOS150. UCB CMOS180, RIT 100 nm CMOS, and RIT silicon-on-glass moved under **Unsupported**, and RIT 1991 NPN was removed from the shipped examples (any copy already in your projects folder stays untouched).

## Open TCAD v0.46

### Results that change

- **UCB CMOS161 is fitted to UCB's own SPICE card**, for both transistor types. At 0.4 µm the NMOS threshold is within 17 mV of the wide-device card at 0 to 3 V body bias, and the PMOS within 11 mV up to 2 V and 37 mV high at 3 V. CMOS180 uses the same process settings.
- **New SUPREM-IV defaults** for boron segregation (Fair and Tsai 1978) and for oxidation-enhanced diffusion. A deck of your own that sets neither keeps more boron at the silicon surface than before.
- **Genius surface scattering:** in some 2D meshes a part of the channel had none, so the current was too high, by up to 70 % just above threshold. Run such devices again.
- **Monte Carlo implants** no longer go too deep in fine 2D meshes.
- **RIT 100 nm CMOS now reproduces RIT's own simulation** with the models and default parameters of Athena and Atlas, and compares with the thesis instead of the slides. Both thresholds agree within 20 mV. The drive currents are 288 µA/µm against 299 (NMOS) and 73 against 62 (PMOS, 19 % high).
- **New implant option `dechannel=false`** (dual-Pearson implants): the oxide above the silicon takes no ions out of the crystal channels. The default is unchanged. RIT 100 nm CMOS uses it on its well implants, because the default puts the channel boron too shallow.
- **Correction to v0.45:** the 316 µA/µm of this example's NMOS did not mean a match. The transient enhanced diffusion of its extensions used a damage factor fitted at much smaller doses, which made the channel too short.

### Wafer Fab

- Pruned wafers stay valid when you switch one of their devices or variants off in the DOE panel, and apply again when you switch it back on.

## Open TCAD v0.45

### Results that change

- **Finer device mesh under every gate.** Each channel point now has a 1 nm first row, and the poly gate has fine rows too. Results of every transistor with a poly gate can change: the thresholds of UCB CMOS161 and CMOS180 are 14 to 21 mV larger, and the gate C–V of CMOS161 in inversion is 1.5 % too high instead of 12 %.
- **RIT 100 nm CMOS** includes transient enhanced diffusion. The NMOS current at 1.2 V is 316 µA/µm, against 324 in RIT's own simulation (183 before).
- **RIT Sub-CMOS** keeps its mesh through the flow, so its PMOS threshold depends much less on the starting mesh. With the flow of the measured lot, both thresholds are now further from the measurement: 0.84 against 0.75 V and −1.48 against −2.0 V.
- **Silicon-on-glass PFET** refitted on the finer mesh. **RIT PMOS150**, with nothing refitted, is 15 to 20 % below the measured current.
- **Still no process is fully calibrated.** The CMOS161 NMOS threshold falls by 62 mV from 2 to 0.4 µm, where the wafers stay flat (38 mV before). [Model Validation](validation.md) has all the numbers.
- **Example reports:** all 13 were checked for this release, and those whose results changed were made again from new runs. A project you copied earlier keeps its old deck; **Examples… → New copy** gives you the new one.

### Wafer Fab

- **Workers is now the limit:** Genius tests count too, with all their cores. Before, every test of a wafer started at once. All settings are under **Runs in parallel** in the DOE panel.
- **Clean up…** deletes a project's stale runs, all its runs, or the whole project, with a warning first.
- **Curves are named by their bias**, such as `output · VGS = -1 V`, not by a run number. This also works for results you already have.
- **PMOS currents** are drawn as magnitudes in every report.
- **Electrical tests start more safely:** some 100 nm PMOS runs used to stop at the first solve.

### Packaging and manual

- **PDF manual:** attached to every [release](https://github.com/cnassar82/birdsbeak-tcad/releases) on GitHub.
- **macOS launcher:** tested for the first time, on an Intel Mac. Apple Silicon and Docker Desktop on a Mac are not tested.
- **Meshing:** the manual explains when to [keep the grid](meshing.md#keep-the-grid-method-keepgrid), with measured examples.

---

## Open TCAD v0.4

### Calibration (23 December 2026)

- **UCB CMOS161 recalibrated** with oxidation-enhanced and transient enhanced diffusion on, and every example deck uses its constants.
- **IALM mobility has its published surface roughness again.** One value is fitted per process: the interface charge that scatters the channel carriers, `nint=` on the `physics` card. A deck without a series resistance and a charge of its own carries more current than before.
- **UCB CMOS180** is simulated with a 0.40 µm gate, and its report shows UCB's measured curves.
- **RIT 1991 NPN** has a refitted base source: the new boron segregation had raised its gain to 423.
- **No process is fully calibrated yet.** [Model Validation](validation.md) lists what is fitted, what was tested blind and what is still off.

### Simulator fixes that change results

- **SUPREM-IV:** implants, deposits and mesh rebuilds keep their dose on every mesh; oxide at rest no longer swallows dopant and growing oxide takes up its full share; anneals written as temperature steps no longer flood the wafer with interstitials; a failed step stops the run.
- **Genius:** impact ionization was too weak, so breakdown voltages came out too high; the curve tracer follows the current through breakdown; every channel gets the same device mesh.
- The [changelog](https://github.com/cnassar82/birdsbeak-tcad/blob/main/CHANGELOG.md) has the details and numbers.

### Docker

- **Files stay yours:** on Linux the image runs its programs as the owner of the projects folder, and settings outlive the container.
- **Always current:** the launchers for Windows, macOS and Linux get the newest image at every start.
- **Tested before it is published:** each image has run an example through the Wafer Fab page on Linux and Windows.

### Wafer Fab (`tcad-fab`): new primary browser GUI

- **Browser-based virtual wafer fab (`tcad-fab`):** The Open TCAD GUI (it replaces the Tk **Workbench**, `tcad-workbench`, which is no longer included). Displays a process deck as editable cells (`#%% cell` / `#%% variant` comment markers, keeping decks valid SUPREM-IV files) beside a live **DOE wafer-flow split tree**.
- **In-browser editing & projects:** CodeMirror 6 cell and full-file editors with SUPREM-IV completion, **Process Wizards** (including **Extract measurement** and **Report item**), **Examples…** and **New project…** dialogs, and a GDS **Devices…** editor (1D points, 2D cuts, Mask layers editor, Generic device type, and experimental 2.5D/3D devices).
- **Electrical view, Results & HTML Reports:** Configure per-device Genius tests in the browser (starter templates, live card checks, polarity-aware test forms, Generic solve, contact/physics forms). **Results** tabulates DOE choices, deck `#| @check` values, and extracted electrical metrics with CSV download, and **📄 Report** builds self-contained HTML reports (including from partial runs).
- **Docked 2D/3D Viewer & comparison:** Inspect structures (`.str`, `.vtu`, TIF) in a docked Viewer tab with scalable current-density and E-field vector overlays, compare profiles across wafers, and flag nodes *changed since they ran* (amber ring). **Clean up…** resets a project's `runs/fab/` cache, and **`? Docs`** opens this manual.

### Multiprocessor / parallel execution

- **Parallel wafer & test execution:** Independent process segments and Genius electrical tests run simultaneously across multiple CPU cores.
- **Per-deck and cross-deck concurrency limits:** Set **Workers** per deck in the DOE panel, and cap total concurrent runs across multiple background decks via the shared limit under **⟳ N running** (defaults to your CPU core count, saved in Settings).
- **Separate 3D slot limit:** Experimental 3D/2.5D runs share a dedicated concurrency limit (`fab_slots_3d`, default `1`) because of their higher CPU and memory footprint.
- **Fast updates without recompiling:** `./install.sh --update` updates `tcad-fab`, the viewer, examples, docs, and Python packages while keeping compiled simulators when their sources have not changed.

### 2.5D & 3D simulation *(experimental)*

- **2.5D extrusion & joined cuts *(experimental)*:** Extrude a 2D channel cut into a 3D `PRISM6` / `TIF3D` Genius mesh, either uniformly across `width_um` or shaped across the width by orthogonal 2D width cuts (capturing LOCOS bird's beak, active-edge doping falloff, channel stop, and poly over field oxide) in minutes instead of hours. Configure mesh options via **2.5D mesh…** in the Electrical view.
- **Full 3D window simulation (`process3d`, *experimental*):** Simulate a rectangular GDS layout window directly in 3D using the same process deck, with per-cell `.vtu`/state caching, exact restarts at splits, 3D device meshing for Genius, GDS-label contacts, and a **3D mesh…** form.
- **Epitaxy, sideways etching and stress in 3D *(experimental)*:** grow faceted, doped silicon, SiGe or Si:C; recess or release a buried layer; solve the lattice-misfit stress and pass it to Genius. Enough for FinFETs and gate-all-around nanosheets, with a worked example in [3D Devices](process-3d.md).
- **Structure Viewer updates:** GPU WebGL2 3D/2.5D viewer with live cutaway sliders and 2D slices; separate **Net doping** (all dopant, showing implants immediately) and **Net active doping** fields.

---

## Open TCAD v0.2 – v0.3

- **`method compress` speedup (8–15×):** Replaced the legacy unordered elastic solver in `elast.c` with SuiteSparse UMFPACK + OpenBLAS and `double`-precision element stiffness; fixed a ramp-oxidation defect-tracking buffer overflow.
- **Genius solver speedup (~4.5× end-to-end on CMOS180):** Optimized `adtl::AutoDScalar` and `Si_mob_IALM` (analytical chain-rule derivatives and isothermal caching) and alternated sweep directions across `VBS` curves.
- **Temperature-adaptive diffusion ramp stepping:** Full `max.dtemp` resolution near ramp peak with relaxed steps well below peak.
- **New examples & materials:** Added **UCB CMOS180** (0.30 µm LOCOS) and **RIT 100 nm Advanced CMOS** (`OxNi` gate dielectric support); updated SRIM-2013 `BF2` tables; added `libopenblas-dev` linking and passive OpenMP defaults.
- **Packaging:** Pre-built Docker image workflow (`ghcr.io/cnassar82/open_tcad:latest`), Windows/macOS Docker launchers, and a Windows WSL2 + WSLg installer.

---

## Open TCAD v0.15

### Example flows and reports

- **Six example projects** (`decks/examples.json`): RIT PMOS150, Sub-CMOS 2014, Advanced CMOS 2014, the 1991 bipolar NPN, the silicon-on-glass TFTs, and UCB CMOS161. Each is one mask deck for every device of its layout, with per-device Genius files and reference data as JSON and CSV.
- **Step-by-step reports.** Every example's report now walks through the process one checkpoint at a time: the step as the process document describes it (recipe, dose, energy, page), and the simulated cross-section for the NMOS and PMOS (or each device) after it. The new `@step` report directive draws these figures: films in flat colours, silicon by net chemical doping, so implants show before they are annealed.
- Reports for all six examples ship in `docs/examples/`.

### SUPREM-IV

- **Implant damage, amorphization and solid-phase epitaxial regrowth.** SRIM damage tables (`sup4gs.dam`), `material silicon amorph.thr=`, Olson–Roth regrowth (`sper.v0`, `sper.E`, `sper.lat`), and the active limit of regrown silicon (`spe.max`). `implant fluorine` is a damage-only pre-amorphization implant. Low-temperature (600 °C) source/drain activation now works.
- **Solid-source predeposition:** `diffuse … boron gas.conc=` and `diffuse … phosphorus solid.sol` hold the exposed silicon at a surface concentration (planar BN and phosphorus sources).
- **Furnace gas flows:** `diffuse f.o2= f.h2= f.steam= f.n2= f.ar= f.hcl=` compute the oxidant partial pressure (pyrogenic steam, HCl).
- **Implants:** `mult.rot=` symmetric multi-rotation implants; SRIM-2013 high-energy B, P and As moments and dual-Pearson channeling entries; negative tilts handled.
- **Materials:** molybdenum; titanium silicide from `deposit titanium` + anneal (TSUPREM-4 growth law).
- **Boron interface trapping:** a three-phase Si/SiO₂ trap model (`boron … trap.max=`); the trapped charge can be passed to Genius as a spatially varying interface charge.
- **Meshing for small and large devices with one rule:** a domain-scaled largest element, an automatic aspect-ratio guard for wide thin films, thin films aligned vertex for vertex with the silicon, and an automatic regrid that only refines. New `regrid` command (`hmax`, `decades`, `hmin`, `hgrad`, `scale`, `coarsen`) and `method keep.grid`. The geometry core is always on.
- **Speed:** log-space concentration transfer and an OpenMP/UMFPACK coupled diffusion solver (up to 38× faster diffusion steps on large meshes); no silicon remesh while photoresist masks are on the wafer.
- **A rejected command stops the run:** a card SUPREM-IV cannot read (an unknown parameter, a `#` comment after a card) or a misspelt command name now stops a batch run at once, with a message quoting the card, instead of being skipped while the run carries on.
- **Robustness:** a deck without `boundary exposed` exposes its top line (it used to crash on the first implant); epitaxial deposition on narrow columns no longer smears the substrate doping into the new layer; tilted implants no longer leak through sidewalls; temperature ramps track point defects and trapped interstitials without the spurious interstitial flood of a ramp-up.

### Genius and device tests

- **Device mesh:** Genius solves on a device copy of each process result, with a structured silicon layer under the gate (first row 1 nm). Drive currents no longer depend on the process mesh: the transconductance spread across meshes of one 0.4 µm NMOS fell from 2.6× to 2 %. Currents are higher than in earlier versions, which under-resolved the inversion layer ([Device Simulation](device-simulation.md#the-device-mesh)).
- **Bipolar tests:** `test gummel` (IC and IB against VBE; peak gain, NF, NE, IS) and `test icvce` (IC–VCE family at fixed base currents; gain and Early voltage).
- **Interface traps:** `physics dit=` places uniform interface traps on every Si/insulator interface.
- **Kelvin contacts:** `CONTACT … Label=a+b` wires the conductors under several GDS labels to one electrode.
- **Breakdown:** BVDSS uses the Valdinoci impact-ionization model with the gradient-of-quasi-Fermi driving force and a curve tracer through the knee.
- The tests of a device run side by side, one per core; output families alternate their sweep direction.
- In a project run, a device's Genius tests overlap the next device's SUPREM-IV process instead of waiting for it.
- Genius exports potential, carriers and impact ionization in its TIF output.

### Workbench

- **Structure viewer:** signed-log net-doping map, depletion edges on Genius results, Medici/Genius TIF reader, overlays of several electrical results and CSV data, and a **Structure viewer** / **Open result** button in the header.
- **Report menu:** **Build project report (all devices)**, case reports from the editor or from a run snapshot, and **Preview report (no run data)**. `@structure` takes `xmin`/`xmax`/`ymin`/`ymax`; `@profile` overlays CSV data (`csv=`).
- **Mask transforms:** `grow`, `shrink` and `shift` on `mask` and `etch … mask=` cards (also in the Process Wizard and as DOE factors).
- **Editor:** tabs, Ctrl+F find bar, an empty start-up deck, **New Folder** in save dialogs; the Etch wizard offers dry depth, isotropic, CMP and mask modes.
- Completed cases of an active batch are reused, and a missing process structure is explained.

---

## Open TCAD v0.1

Open TCAD builds on **SUPREM-IV.GS (9433)** and **Genius Open-Source Edition (1.7.4)** with a unified desktop workbench, modern 64-bit numerical engines, and calibrated semiconductor process and device physics.

### Open TCAD Workbench (New)

- **Single GUI workflow:** Create, edit, run, inspect, measure, and report full process-to-device flows without writing shell or Python wrapper scripts.
- **Mask-driven process flows:** Link one `process.in` to a GDSII layout (`layout/devices.json`) so NMOS, PMOS, gate-length splits, capacitors, and monitor columns are generated from a single process specification.
- **Automated electrical characterization:** Assign contacts from GDS labels, run $I_D$–$V_{GS}$ (with body-bias $\gamma$, constant-current and $g_{m,\max}$ $V_t$, $\beta$, $S$, DIBL, $I_{\text{on}}/I_{\text{off}}$), $I_D$–$V_{DS}$, $BV_{DSS}$, and quasi-static $C$–$V$ sweeps.
- **Measurement recipes & DOE:** Extract $t_{\text{ox}}$, $X_j$, doping cuts, sheet resistance $R_s$, and electrical metrics across full-factorial or Latin-hypercube sweeps.
- **Self-contained HTML project reports:** Embed `#|` markdown notes and report directives directly in `process.in` and build offline reports with provenance-labeled reference overlays and PDF page excerpts.
- **Built-in guardrails & Settings:** Run watchdog limits (point blow-up, stall, timeout) and curated simulator options configured in **Settings**.

### SUPREM-IV Modernization

- **Native 64-bit Linux build** with SuiteSparse **AMD** matrix ordering and **UMFPACK** direct finite-element solver.
- **C++ Geometry & Meshing Core (`suprem4/core`):** Constrained Delaunay Triangulation (**CDT**) and anisotropic **Mmg2d** adaptation replace fragile legacy triangle surgery during deposition, polygon/isotropic etching, planarization, and oxidation.
- **Deck-level mesh point budget (`method max.points=` / `max.nodes=`):** Material-aware Mmg2d coarsening caps 2D node counts with strict dopant-inventory ($\le 10^{-3}$) and silicon-area ($\le 0.1\%$) conservation guards, cutting long CMOS anneal times by up to $6\times$.
- **Thin-film multi-layer enforcement:** Guarantees at least 4 element layers across thin gate oxides prior to diffusion to eliminate numerical dopant leakage.
- **Native continuous temperature ramps:** `diffuse t.final=... t.rate=... max.dtemp=...` integrates furnace ramps smoothly without step-staircase approximations.
- **Calibrated 2026 physics (`modelrc` and `calibrated_2026.mod`):**
  - Dual-Pearson and tilted ion-implant tables (including SRIM P-in-nitride tables).
  - Reversible `{311}` transient enhanced diffusion (`plus.n`, `i311.thr`, `s311.*`) and boron-interstitial clustering (`BCL`).
  - Transient activation kinetics (`act.tau.0`, `act.tau.E`, `act.thresh`) and polysilicon activation limits (`act.poly`).
  - Phosphorus interface trapping (`trap.max`).
  - Conserved intrinsic boron diffusivity (`Dix.0=0.347`, `Dip.0=0.41`, `E=3.46 eV`) and Ghezzo-Brown/TSUPREM-4 phosphorus diffusivity in $\text{SiO}_2$ (`Dix.0=7.23`, `Dix.E=4.44 eV`).
- **Online `man` help pages** generated directly from `suprem.key`.

### Genius Modernization

- **Modern Linux build:** Compiles cleanly against distribution PETSc 3.19–3.24, OpenMPI, CGNS 4.4+, and GCC 14/15.
- **Native `.vtu` XML writer (`--without-vtk`):** Eliminates the legacy VTK 5.8 build requirement while producing standard appended base64 `.vtu` files readable by the workbench viewer, C–V extractor, and ParaView.
- **Calibrated device models:** Integrated **IALM** inversion-layer mobility preset and corrected **van Dort** quantum-mechanical band-gap widening ($\Delta E_g / 2$ partitioning).
