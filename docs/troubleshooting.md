# Troubleshooting, FAQ, and Known Limitations

When a process deck stops early or a device curve looks off, the cause is usually one of two things: a deck syntax or solver-convergence issue you can fix directly, or a documented modeling limitation of the current engine. The first section covers diagnosing and fixing common Wafer Fab, SUPREM-IV, and Genius failures; the second lists known limitations in v0.6.

## Troubleshooting in Wafer Fab

### Browser says "missing or wrong viewer token" (Wafer Fab / Docker)

Every API request to `tcad-fab` requires the secret token carried in the URL fragment (`#t=...`). If the token is missing or stale, the server returns `403` with `missing or wrong viewer token (reopen the viewer from Bird's Beak TCAD)`.

Always open the full `http://localhost:8765/fab.html#t=...` URL printed by `tcad-fab` or Docker (or use the OS Docker launcher script, which opens the tokenized URL automatically). If you restart a container with a fresh random token, reload from the newly printed URL, or set `BIRDSBEAK_VIEWER_TOKEN` to a fixed secret of at least 16 characters (shorter values are ignored with a warning on startup).

### A case failed: where do I see why?

In **Wafer Fab**, click the red failed node in the wafer tree to read the tail of its run log and open the case folder.

If a SUPREM-IV run exits within seconds with:

```text
suprem4: stopped: this <command> command was rejected (see the message above): ... Fix the deck and run it again.
```

SUPREM-IV could not parse a card, quotes the offending line, and prints the reason immediately above it (for example, `parameter # does not exist for this command`). Put `#` comments on their own lines: a `#` appended to the end of a card is parsed as an unknown parameter name. A misspelled command name exits with:

```text
suprem4: stopped: "<name>" is not a SUPREM-IV command. Fix the deck and run it again.
```

Execution-time failures on core process steps (`implant`, `structure`, `etch`, `deposit`, `initialize`, `diffuse`, `regrid`) also halt batch runs with `suprem4: stopped: this <command> command failed (see the message above)` instead of skipping the step (before v0.15, rejected cards were skipped silently). In an interactive SUPREM-IV session, the error is still printed and the prompt waits for your next command.

### The run watchdog stopped a simulation early

Wafer Fab monitors every SUPREM-IV log through its run guard (`workbench/run_guard.py`) to catch runaway mesh growth, solver hangs, and excessive runtimes before they waste hours. You can adjust the limits in the DOE panel (`⚙`) under **Design → Settings…**:

- **Mesh blow-up (`mesh blow-up: a diffusion on N points > ...` or `a mesh event made N points > ...`):** Control automatic mesh coarsening inside SUPREM-IV by adding `method max.points=20000` to your process deck or lowering **Settings… → SUPREM-IV options → Mesh point limit** (default `25000`). If a legitimate silicide or oxidation step briefly spikes above the watchdog cap, raise **Settings… → Run limits → Stop when a diffusion is solved on more points than** (default `50000`) or **Stop when a mesh event makes more points than** (default `150000`).
- **Timeout on a long 2D CMOS flow (`time limit: the case ran longer than ... h`):** Full 2D twin-well CMOS flows (such as UCB CMOS 161 PMOS or RIT Sub-CMOS 2014) can take 30 minutes to several hours depending on mesh density and CPU speed. Raise **Settings… → Run limits → Stop a case after (hours, 0 = no limit)** (default `0`, unlimited), or add `method max.points=20000` to bound mesh growth.
- **Hang (`hang: no log output for N s`):** Triggered when the log stops growing for longer than **Settings… → Run limits → Stop when the log is silent for (s)** (default `1800` s). Check the tail of the log to see whether a viscous oxidation or diffusion step stalled.
- **Slow-step limit (`crawl: median N s per diffusion step over the last W`):** Triggered only if you enabled **Settings… → Run limits → Stop when diffusion steps take longer than (s, median; 0 = off)** (over **Diffusion steps in that median**, default `8`). Because it measures wall-clock time, heavy load on the host machine can trip it on a healthy run; raise the threshold or set it back to `0` (the default, off).
- **Retrying after fixing the deck or limits:** Click **▶ Run wafers** again. Finished nodes are reused automatically, and only failed or stopped nodes rerun.

### A LOCOS viscous oxidation step fails to converge

Keep `oxide stress.dep=false` before a viscous LOCOS step. This is already the default in `suprem4/data/modelrc`, so avoid overriding it to `true` (for example, when porting an older SUPREM-IV deck). Stress-dependent viscosity can stall the finite-element flow Newton solver near sharp nitride corners; keeping stress dependence off preserves the bird's beak while converging reliably. Do not substitute `method erfc` for masked LOCOS: SUPREM-IV's analytical `erfc` model ignores nitride masks.

### Genius reports missing contacts or mesh warnings

- Verify that GDS contact labels (`source`, `drain`, `gate`, `body`) fall inside the device's cut interval on the contact layer in **Devices…**.
- Occasional obtuse-angle mesh warnings during contact export are informational. If a Genius bias sweep fails to converge, inspect the final `.str` structure in the docked **Viewer** to verify that the gate oxide is continuous (no pinhole shorts) and that metal contacts touch the intended silicon or polysilicon regions.

### Schottky contact convergence or mesh-dependent contact resistance

- **Mesh spacing under heavily doped contacts:** Keep vertical silicon rows at **1–2 nm** beneath `SchottkyContact` or resistive `MetalSchottkyInterface` contacts at $N \ge 10^{19}\,\text{cm}^{-3}$, and keep horizontal column spacing under a growing silicide at **$\le 20\,\text{nm}$** so SUPREM-IV does not coarsen the first row below the silicide.
- **`DIVERGED_MAX_IT` with ultra-fine contact rows ($<0.5\,\text{nm}$) at $\ge 10^{20}\,\text{cm}^{-3}$:** If the Newton log shows the last residual column hovering near `-13` (settled solution blocked by floating-point roundoff), add `toler.relax=1e6` to a `METHOD` card before the first `test` card in `genius/<device>.inp`.
- **Do not combine `contact_res=` with a tunneling `SchottkyContact`:** Tunneling already models the physical specific contact resistance; adding `contact_res=` double-counts it.
- **$\text{NiSi}_2$ on Si(100):** The built-in `NiSi2` work function (`4.83` eV) is for Si(111). Set `WorkFunction=4.71` on `CONTACT Type=SchottkyContact` for Si(100) devices.

### Text is too small or too large

Use your browser's built-in zoom controls (`Ctrl +` / `Ctrl −`, or `Cmd +` / `Cmd −` on macOS).

---

## Known Limitations (v0.6)

1. **Silicide in RIT Adv-CMOS 2014:** The `rit_advcmos2014` deck omits the optional $\text{TiSi}_2$ salicide step. Model extrinsic series resistance via per-contact `contact_res` in Genius (see `ucbcmos161` for a full titanium salicide example).
2. **$\text{N}_2\text{O}$ gate anneals:** SUPREM-IV has no $\text{N}_2\text{O}$ ambient model. Flows with $\text{N}_2\text{O}$ segments run them in $\text{N}_2$ with a final $\text{O}_2$ soak calibrated to the target $t_{\text{ox}}$.
3. **Genius AC small-signal solver:** `test ac` and `test cv freq=` work with the classical models and `vandort=on`, not with the density gradient (`quantum=on`), which Genius refuses. $f_{\max}$ leaves out gate-finger resistance. See [Device Simulation](device-simulation.md#electrical-tests) for the other limits. Up to v0.6.0 the solver gave wrong MOSFET results; use a later version for them.
4. **Reading `.vtu` back into Genius (`IMPORT VTKFile`):** The default no-VTK build of Genius writes standard XML `.vtu` files natively (`vtk_native.h`) for the Viewer, $C$–$V$ extraction, and ParaView, but importing `.vtu` back into Genius requires rebuilding with `install.sh --with-vtk DIR`.
5. **Polysilicon oxidation:** Under the oxidation models used by the shipped examples (`vertical` and `viscous`), only silicon oxidizes during a poly re-oxidation, so the gate keeps its etched length. `method compress` and the experimental `method eta` do oxidize polysilicon; the RIT Advanced CMOS examples model re-oxidized gate lengths as separate layout devices instead.
6. **2.5D and 3D run time *(experimental)*:** While 2D devices run in parallel across **Workers**, experimental 3D `process3d` and 2.5D/3D Genius runs are compute- and memory-intensive (minutes to hours, up to several GB per job) and default to one concurrent job across all decks (`fab_slots_3d = 1`, configurable in the DOE panel under **Runs in parallel → 3D jobs, all decks**). Disable unused devices under **Devices (mask sets)** for faster iterations.
7. **2.5D threshold and leakage across a bird's beak *(experimental)*:** The joined 2.5D prism mesh carves the oxide layer by layer across the device width. Where the gate oxide thickens within a single Z-layer, thin oxide remains over lightly doped silicon at the beak edge and turns on early. In `ucbcmos161_3d`, the 2.5D transistor's threshold is 0.51 V against 0.67 V in 2D; strong-inversion current is much less affected.
8. **Raster-digitized RIT reference plots:** Several RIT reference curves (such as PMOS150 p. 76 and AdvCmos2014 pp. 47–48) were digitized from raster slide images and carry pixel-level reading uncertainty (noted in each HTML report).
9. **UCB CMOS 161 is not fully matched:** Against UCB's wide-device SPICE card at $L = 0.4\,\mu\text{m}$, NMOS carries ~18 % too much current at a 1 V gate and its $V_t$ is 14 mV low (78 mV below UCB's Table 8 narrow-width transistor, though UCB's own NMOS devices vary by up to 70 mV), while PMOS $V_t$ is 49 mV high at 3 V body bias. At $L = 1$ and $2\,\mu\text{m}$, NMOS $V_t$ is 51 and 22 mV low and PMOS $V_t$ is 20 and 8 mV high. See [Model Validation](validation.md) and `suprem4/doc/ucb161_key_findings_20261225.md`.
10. **Self-heating and tests in time:** none has been compared with a measurement. The heat path below the device (`rth`) is an input, light works in 2D only, and the inverter has a load resistor instead of a PMOS. See [Temperature and self-heating](device-simulation.md#temperature-and-self-heating).
11. **Ageing tests:** `test hci` gave 2 to 3 times too much or too little loss of current on two technologies its law was not fitted to; it gives a life only from a measured loss, and is too optimistic for supplies below 3.7 V. For a PMOS it gives no life. `test bti` has no recovery and no positive bias stress. `test bti` and `test tddb` need a single insulator between gate and silicon. `test tddb` is for oxides above about 5 nm. Fit the constants to your process before you use a life. See [Validation](validation.md#15-traps-hysteresis-and-ageing).
12. **Off-state leakage:** The example decks use Genius's default SRH lifetime without tunneling through traps, so their off-state currents lie orders of magnitude below measured junction leakage (UCB CMOS 161 NMOS: `~9e-14` vs. `1.2e-11 A/µm`). To model it, set `tat=hurkx` and fit `srh_tau` to a measured junction ([Leakage models](device-simulation.md#leakage-models)); the UCB devices have not been rerun with it.
13. **`method keep.grid`:** Keeping the initial silicon column grid can leave a growing oxide over wide columns only one element thick, making dopant segregation into that oxide mesh-dependent (used by `ucbcmos161` after gate oxidation and by `rit_subcmos2014` with an explicit `regrid` after field oxidation). See [Keep the grid](meshing.md#keep-the-grid-method-keepgrid).
14. **Experimental process models:** `method five.stream` and `method eta` are not calibrated. On UCB CMOS 161, `five.stream` degrades both PMOS threshold and drive current relative to the default `two.dim`. See [Experimental Models](diffusion-oxidation-models.md#experimental-models).
15. **Silicon-on-glass substrate depth:** The `rit_siog_tft` example models the glass as 10 µm thick to keep the mesh compact. Capturing the floating-body and fringing-field effects of the dissertation's Ch. 5 requires a glass thickness of at least the channel length (40 µm in the dissertation).
16. **Silicide modeling limits:** Analytical implant range tables have no entries for silicides (use `implant ... montecarlo`). For $\text{TiSi}_2$, the C49→C54 phase transition (resistivity assumes C54), agglomeration above ~850 °C, and slower growth on heavily boron-doped silicon are not modeled. Restarting from a `.str` file mid-salicide preserves the unreacted metal budget, but discards sub-1 nm unmeshed growth carryover, $\text{CoSi}_2$/$\text{NiSi}_2$ nucleation progress, and the $\le 4.8\,\text{nm}$ thin-nickel flag.
