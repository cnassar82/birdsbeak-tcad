# Review: Traps, Reliability, and Mobility Work (2027-01-01)

Code and physics review of commits `d93e2592`..`81736a44` on branch `genius-trap-mobility` (traps in time, `AGING`, `hysteresis`/`bti`/`hci`/`tddb`, IALM aged-trap mobility scattering, and doping-aware device-mesh first row).

**Part 1** lists concrete bugs, physics flaws, API/UX gaps, and stale documentation to fix, ordered by priority.  
**Part 2** explains how to calibrate the hot-carrier degradation (HCI) model step by step, why the current fit under-predicts $V_D$ acceleration and over-predicts the 8 nm blind technology, and what data and workflow to use.

---

## Executive Summary

**What is in good shape:**
- **Trap unification and time integration** (`include/material/trap_levels.h`, `ddm_solver.cc`, `ddm1/2/dg/ebm3`): consolidating six duplicated `*_trap.cc` implementations into one `TrapLevels` class, sharing the solver's BDF1/BDF2 coefficients so terminal KCL holds to $10^{-8}$, adding trap LTE step control (excluding ghost nodes) and BDF2 positivity checks, and passing `nie(p, n, T)` and local `T` into `trap->Update()` are all clean and well-tested.
- **Doping-aware first silicon row** (`suprem4/core/src/remesh.cpp` `inversion_row`): integrating depletion charge to $2\phi_F$ to size the first row to $kT/(qE_s) \in [0.2, 1.0]\,\text{nm}$ is physically sound and solves the heavy-doping inversion-layer convergence bug.
- **Honest validation reporting** (`suprem4/doc/traps_reliability_20261231.md`): clearly distinguishes fitted vs. blind comparisons and documents failures instead of hiding them.

**What needs fixing before merging / relying on reliability predictions:**
1. Several **correctness bugs** in `aging.cc`, `ddmac_boundary_is_interface.cc`, `workbench/reliability.py`, and `workbench/contact_export.py` (carrier-species/$\lambda$ mismatch in `hot_sources()`, unguarded `NaN`/`inf` from `qFn`/`qFp`, fixed `vgs.stress` biasing at `vds.high`, missing `stopped_early` handling in `hysteresis`, `exp`/`log` overflow-underflow clamping in TDDB, `TrapHeat(true, ...)` on an interface BC in AC, `sigma=0` accepted by Wafer Fab but dropped by Genius).
2. **Geometry and scope limits** in `boundary_nearest_point.cc` (`30 nm` gate-distance cap breaks `bti`/`hci`/`tddb` on shipped thick-oxide decks; same-material insulator check skips `Si3N4`/`HfO2`/oxynitride spacer combinations) and **missing card parameters** (users cannot pass TDDB law constants or HCI `energy`/`lambda`/`reach` on `test tddb` / `test hci`, contradicting the docs).
3. **Mobility scattering limitations** in `Si_mob_IALM.cc` + `aging.cc` (fixed charge `dNf` and user `trap`/`dit` cards do not scatter; `ACC.COUL = 0.25` silently cuts LDD hot-carrier scattering by $4\times$; total `Nit` is used instead of occupied charge; `AGED.P` is uncalibrated; only IALM implements it).
4. **HCI model physics gaps** causing $1.9\times$ vs. $3.6\times$ drain-voltage growth ($20\times$ error in `life_ratio`) and $2$–$5\times$ over-prediction on the 8 nm blind technology.

---

## Part 1: Things to Fix

### P0 — Correctness Bugs (Fix First)

#### 1. `aging.cc`: Single `hot.lambda` applied to both electrons and holes when `Jp > Jn`
- **Where:** `Genius-TCAD-Open/src/solver/ddm_common/aging.cc:61-71`
- **Bug:** `hot_sources()` picks `const bool holes = Jp > Jn;` per element and computes:
  ```cpp
  const double K = std::max(Jn, Jp)*elem->volume()/A*std::exp(-hot.energy/(hot.lambda*F));
  ```
  In an NMOS under HCI stress ($V_D = 7\,\text{V}, V_G = 1.5\,\text{V}$), impact ionization generates substantial hole current $J_p$ in the drain-substrate depletion region. Wherever $J_p > J_n$, `aging.cc` switches to `qFp` and **heats holes using the electron mean free path** (`hot.lambda = 6.8 nm` instead of `4.1 nm`). Because $\exp(-\phi/(\lambda F))$ is exponential in $1/\lambda$, using the electron $\lambda$ on holes overstates hole hot-carrier flux by $\sim 10^2$–$10^3\times$. The mirror bug happens for secondary electrons in a PMOS. Also, switching discontinuously at `Jp == Jn` drops the minority carrier even when both carry current.
- **Fix:** Pass separate `HC.LambdaN` and `HC.LambdaP` (or select carrier species explicitly: `HC.Carrier=Electrons|Holes|Both`) and compute electron and hole contributions separately using `qFn` with `lambda_n` and `qFp` with `lambda_p`, rather than switching on `Jp > Jn`.

#### 2. `aging.cc`: Unguarded `NaN`/`inf` from `log(0)` in `qFn()`/`qFp()` can poison `I_hot`
- **Where:** `Genius-TCAD-Open/src/solver/ddm_common/aging.cc:66-74` (coupled with `src/solver/ddm1/ddm1_semiconductor.cc:1864`)
- **Bug:** `DDM1_Update_Solution` computes `qFn = Ec_flux + log(fabs(n/Nc))*kb*T`. If any depleted node has `n == 0` or `p == 0`, `qFn`/`qFp` becomes `-inf`, making `F = elem->gradient(Q).size()` equal to `inf` or `NaN`. On line 70, `if (F <= 0) continue;` is **false** for both `NaN` and `+inf`:
  - `F = +inf` gives `exp(-energy / (lambda * inf)) = 1.0`, injecting 100% of `J * Area` as hot carriers.
  - `F = NaN` makes `K = NaN`, and `a.K += K` poisons every interface node.
- **Fix:** Guard `if (!std::isfinite(F) || F <= 0 || !std::isfinite(K) || K <= 0) continue;` in `hot_sources()`, and clamp `n`/`p` in `qFn`/`qFp` away from exact zero (e.g., `std::max(fabs(n), 1e-300)`).

#### 3. `reliability.py`: `hci_cards` holds `vgs.stress` fixed when evaluating `_supply` at `vds.high`
- **Where:** `workbench/reliability.py:303-307` and `451-452`
- **Bug:** `hci_cards` ramps `gate` to `gate_stress` once, then records `_supply` at `V_D = vds.high` and `_stress` at `V_D = vds.stress` at the **same** `gate_stress`.
  - If a user stresses at e.g. $V_{DD} = 1.8\,\text{V}$, $V_{D,\text{stress}} = 3.5\,\text{V}$, $V_{G,\text{stress}} = 2.0\,\text{V}$ (peak $I_{\text{sub}}$ at $3.5\,\text{V}$), then at `_supply` ($V_D = 1.8\,\text{V}, V_G = 2.0\,\text{V}$) the MOSFET is in the **linear region** instead of saturation! `supply` collapses and `life_ratio` is grossly overstated.
  - Even when $V_{G,\text{stress}} < V_{DD}$, worst-case DC HCI occurs near $V_G \approx V_D/2$ (peak $I_{\text{sub}}$), which shifts with $V_D$.
- **Fix:** Add an optional `vgs.supply=` (or `vgs.high=`) key to `test hci` (defaulting to scaling $V_{G,\text{stress}}$ or warning/rejecting when $|V_{G,\text{stress}}| \ge |V_{DD}|$), and document that `life_ratio` is evaluated at `(vds.high, vgs.supply)` vs. `(vds.stress, vgs.stress)`.

#### 4. `reliability.py`: `life_ratio` uses the global peak of `I_hot`, which sits inside the LDD extension
- **Where:** `workbench/reliability.py:420-423, 444-452`
- **Bug:** `_hottest()` takes `hot.argmax()` across the entire gated interface. As `traps_reliability_20261231.md` notes, the peak `I_hot` sits ~65 nm *inside the drain extension* where traps degrade $I_{D,\text{sat}}$ $30\times$ less than traps in the channel ($0.01\%$ vs. $0.3\%$ per $10^{12}\,\text{cm}^{-2}\cdot 10\,\text{nm}$). Because the peak position shifts with $V_D$, comparing `max(I_hot_stress) / max(I_hot_supply)` does not track the channel damage that actually causes $\Delta I_{D,\text{sat}}$.
- **Fix:** Either integrate or sample `I_hot` in the channel / junction-edge region, or better yet compute `life_ratio` directly by applying `AGING Type=Damage` from the `_supply` stress state as well and finding the time ratio to reach the same simulated $\Delta I_{D,\text{sat}}$ (one extra stress-damage evaluation, eliminating peak-shift and nonlinearity bias).

#### 5. `reliability.py`: `hysteresis_result` ignores early stops and misaligns `rates` with filtered `curves`
- **Where:** `workbench/reliability.py:174-200` and `502-514` (`tddb_result`)
- **Bug:**
  - `electrical.collect_measurements()` filters `measurement["curves"]` down to existing `.dat` files before calling `hysteresis_result` and `tddb_result`.
  - In `hysteresis_result`, if Genius fails on rate 2 of 3 (missing file) or diverges mid-sweep (so `down is None`), `hysteresis_result` silently drops the unfinished rate and still returns `"status": "curve_ready"` with no note.
  - Both `hysteresis_result` (`zip(measurement["rates"], measurement["curves"])`) and `tddb_result` (`zip(measurement["levels"], measurement["curves"])`) assume `curves` is a contiguous prefix of `rates`/`levels`. If an earlier file is missing, later files get paired with the wrong rate/voltage.
  - In `tddb_result`, if `field > 0` is empty on a curve, `thickness[field > 0].min()` raises `ValueError` and `measurement["area_cm2"] / own` divides by zero; if `rows` is empty, `rows[-1]` raises `IndexError`.
- **Fix:** Store `"rate"` / `"level"` inside each entry of `measurement["curves"]` (do not rely on positional `zip`), add `stopped_early` status and note to `hysteresis_result` when `len(rows) < len(measurement["rates"])`, and guard empty `field > 0` / empty `rows` in `tddb_result`. Add `hysteresis` and `tddb` early-stop cases to `test_reports()` in `suprem4/tests/test_genius_traps_reliability.py`.

#### 6. `reliability.py`: `median_life` + `device_life` clamp at `exp(600)` and can crash on underflow
- **Where:** `workbench/reliability.py:64-78`
- **Bug:** `median_life()` computes `exp(min(power, 600.0))` and `device_life()` immediately takes `log(median_life(...) * ...)`:
  - At low fields (e.g., spacer nodes or $V_G = 3\,\text{V}$ in 10 nm oxide with the $1/E$ model, $247.2/E > 600$), `power` is artificially clamped to `600`, giving low-field nodes a false finite failure rate in the Weibull sum.
  - At very high fields where `power < -745`, `exp(power)` underflows to `0.0` and `log(0.0)` crashes with `ValueError: math domain error`.
- **Fix:** Factor out `ln_median_life(model, field, temperature)` returning `power` directly in log space, and use it in `device_life()` without any `exp`/`log` round-trip or `600.0` clamp.

#### 7. `ddmac_boundary_is_interface.cc`: `TrapHeat(true, ...)` passes `bulk=true` on an interface BC
- **Where:** `Genius-TCAD-Open/src/solver/ddm_ac/ddmac_boundary_is_interface.cc:174-176`
- **Bug:** On an insulator–semiconductor interface with lattice heating enabled (`enable_Tl()`), AC assembly calls `trap->TrapHeat(true, ...)` (bulk traps, in $\text{cm}^{-3}$) instead of `trap->TrapHeat(false, ...)` (interface traps, in $\text{cm}^{-2}$) and multiplies by `boundary_area`. Also `EcEi` and `EiEv` on lines 174–175 are missing the `0.5` factor on `kb*T*log(Nc/Nv)` (compare with `ddm2_boundary_is_interface.cc`).
- **Fix:** Change `TrapHeat(true, ...)` to `TrapHeat(false, ...)` and fix the `0.5*kb*T*log(Nc/Nv)` factor.

#### 8. `contact_export.py`: `TrapCard.check()` accepts `sigma=0`, which Genius silently drops
- **Where:** `workbench/contact_export.py:103-105` vs. `Genius-TCAD-Open/include/material/trap_levels.h:350`
- **Bug:** `TrapCard.check()` allows `0 <= sigma <= 1e-10`. If a user writes `sigma=0` (or `sigman=0 sigmap=0`), `TrapLevels::calibrate()` rejects the card with `"one of the two cross sections must be positive"`, and `material.cc:448` only prints a `WARNING` and silently discards the trap!
- **Fix:** Require `(sigma_n if sigma_n is not None else sigma) + (sigma_p if sigma_p is not None else sigma) > 0` in `TrapCard.check()`.

#### 9. `reliability.py`: `bti_result` reports `abs(E_ox).max()` instead of negative-field max
- **Where:** `workbench/reliability.py:386`
- **Bug:** `aging.cc:164-165` applies NBTI damage only where `-a.E > 0` (field pulling holes to the surface), but `bti_result` computes `abs(E_ox).max() / 1e6`. If any node has a larger positive oxide field than the stressed channel, `E_ox_MV_cm` reports the wrong field.
- **Fix:** Use `max(0.0, float((-time_tests._column(table, "E_ox [V/cm]")).max()) / 1e6)`.

---

### P1 — Physics, Geometry, and Calibration Blockers

#### 10. `boundary_nearest_point.cc`: 30 nm gate search radius and same-material check break thick-oxide and non-SiO2-spacer devices
- **Where:** `Genius-TCAD-Open/src/bc/boundary_nearest_point.cc:92, 142`
- **Issues:**
  1. `const double far = 30*nm;` causes `AGING Type=Stress` (and therefore `test bti`, `test hci`, `test tddb`) to fail with `"no gate within 30 nm of the semiconductor through a single insulator"` on any device with $t_{\text{ox}} > 30\,\text{nm}$ — including shipped decks such as `decks/rit_pmos150` (70 nm oxide) and `decks/rit_siog_tft` (50 nm oxide). (Direct gate tunneling stops well before 30 nm, but `AGING` / `tddb` / `bti` / `hci` do not!)
  2. `if (insulator == NULL || insulator->material() != insulator_region->material()) continue;` excludes any spacer region touching silicon whose material differs from the gate dielectric (e.g., `Si3N4` spacer directly on Si beside `SiO2` gate oxide, or `HfO2`/oxynitride gate dielectric beside `SiO2` spacer). Those interfaces get `has_gate() == false` and receive **zero** hot-carrier damage.
  3. High-$\kappa$/interfacial-oxide stacks (`SiO2` + `HfO2`, e.g., `decks/rit_finfet10nm`) also fail the single-insulator check.
- **Fix:** Separate the tunneling distance cap (30 nm) from the aging/oxide-field search (e.g., configurable or up to `SUPREM4_DEVICE_GATE_OXIDE_MAX_UM` / 200 nm), and allow `AGING Type=Stress` to include all `InsulatorSemiconductorInterfaceBC`s on the same semiconductor region for hot-carrier damage (even if the spacer dielectric differs from the gate oxide), restricting oxide-field BTI/TDDB damage to nodes with a valid gate target.

#### 11. `device_deck.py` / `reliability.py` / `genius_specs.py`: Calibration keys missing from `test hci`, `test tddb`, and `test bti`
- **Where:** `workbench/device_deck.py:96-105`, `workbench/reliability.py:242, 276-282, 474-534`, `workbench/genius_specs.py:170-212`
- **Issue:** `docs/troubleshooting.md`, `traps_reliability_20261231.md`, and `reliability.py` all instruct users to fit and pass process-specific constants as keys of the test cards, yet:
  - **`test tddb`** has **zero** keys to override the `E` or `1/E` law constants (`TDDB_E`, `TDDB_1E`). Users literally cannot calibrate TDDB without editing Python source.
  - **`test hci`** only exposes `rate=` and `power=`. It hardcodes `HC.Energy=3.7`, `HC.Lambda=6.8e-7` (or `0.605*6.8e-7`), `HC.Reach=1.2e-6`, and `HC.Max=1e13`. Users cannot calibrate drain-voltage acceleration (`lambda`), channel spread (`reach`), threshold energy (`energy`), or saturation cap (`hc.max`) on `test hci`.
  - **`test bti`** only exposes `nf=` and `nit=`, with no way to override time exponents (`0.14`, `0.25`), field exponent (`1.5`), or activation energies (`0.15`, `0.20 eV`) when a process's measured $n$ or $E_a$ differs.
- **Fix:** Expose optional keys:
  - `test hci`: `energy=`, `lambda=`, `reach=`, `hc.max=`, `vgs.supply=` (and optionally `carrier=`).
  - `test tddb`: E-model (`tddb.a=`, `tddb.ea=`, `tddb.gamma=`) and 1/E-model (`tddb.a1e=`, `tddb.g=`, `tddb.d=`) or `tddb.e=a,H,p` / `tddb.1e=a,G,d`.
  - `test bti`: `nf.time=`, `nf.ea=`, `nit.time=`, `nit.ea=`, `field.power=`.

#### 12. `Si_mob_IALM.cc` + `aging.cc`: Mobility scattering gaps for aged devices and user traps
- **Where:** `Genius-TCAD-Open/src/material/Si/Si_mob_IALM.cc:467-471, 618-621, 706-707` and `src/solver/ddm_common/aging.cc:183-222`
- **Issues:**
  1. **Fixed charge `a.Nf` is ignored by `scattering()`:** `aging.cc:193` only stores `a.Nit` into `d->aged_traps()`, completely omitting `a.Nf` (fixed oxide charge created by NBTI). A pure fixed-charge stress (`nit=0`) causes zero Coulomb mobility degradation.
  2. **`ACC.COUL = 0.25` silently suppresses HCI mobility loss in the LDD extension:** In an NMOS, the LDD extension is n-type (`Nd > Na`). In `Si_mob_IALM.cc:470`, `w = (Nd > Na) ? ACC_COUL : 1.0` multiplies **both** `NINT` and `AGED_N * ReadAgedTraps()` by `0.25`, cutting scattering by $4\times$ right where the peak HCI damage sits. (Note `docs/device-simulation.md` already flags `ACC.COUL = 0.25` as a coarse-mesh legacy default.)
  3. **Uses total `a.Nit` instead of charged interface trap density `|Q_it|/e`:** Scattering depends on the actually charged traps at the local Fermi level, not total states across the bandgap. Using total `a.Nit` with an empirical `AGED.N = 0.04` hardcodes the 12-level uniform distribution and already drifts $+8$ to $+36\%$ at $4\times 10^{11}\,\text{cm}^{-2}$ traps (`traps_reliability_20261231.md:190`).
  4. **User `dit=` and `trap type=interface` cards do not scatter:** Only `AGING Type=Damage` populates `aged_traps()`.
  5. **`AGED.P = 0.04` is completely uncalibrated** (no PMOS / hole measurement), and **no other mobility model** (`Lucent`, `Lombardi`, `Philips`, etc.) reads `ReadAgedTraps()`.
- **Fix:**
  - Include `a.Nf` (with its own weight or full unit weight, calibrated separately from `a.Nit`) in `scattering()`, or better yet feed actual interface charge `|Q_f + Q_it|/e` into `aged_traps()` / Coulomb scattering.
  - Do not multiply `AGED_N * ReadAgedTraps()` by the legacy `ACC_COUL = 0.25` factor (or retire `ACC_COUL = 0.25` globally once `rit_siog_tft` is migrated).
  - Calibrate `AGED.P` against published PMOS stressed-channel hole mobility data (e.g., Takagi / Matsuoka / NBTI-stressed PMOS $g_m$ vs. $\Delta N_{it}$).

#### 13. `aging.cc`: Hot-carrier physics gaps behind the $V_D$ slope and 8 nm blind errors
- **Where:** `Genius-TCAD-Open/src/solver/ddm_common/aging.cc:51-82, 134-142, 170`
- **Issues (analyzed in detail in Part 2):**
  1. **No vertical/oxide-field dependence on interface arrival:** `exp(-distance/reach)/reach` is purely geometric; it ignores the retarding/attracting transverse electric field $E_\perp$ and Si/SiO$_2$ barrier lowering, which causes the $V_G$ trend to drift $2.0\times \to 4.9\times$ on the 8 nm oxide device.
  2. **Local DD field `F = |grad(qF)|` instead of nonlocal carrier energy:** In thinner oxides / steeper junctions (8 nm Technology II), local DD $F$ spikes sharply over a distance shorter than the energy relaxation length $\lambda_E \sim 50$–$80\,\text{nm}$, systematically over-predicting hot carriers compared to hydrodynamic (`EBML3` $T_n$) or nonlocal energy transport. Note that `aging.cc` ignores `d->Tn()`/`d->Tp()` even when `EBML3` was run!
  3. **Forced coupling `dNit = C * (K * t)^n` with one exponent `n = 0.22`:** Coupling $K$ and $t$ to the same low LDD time exponent $n = 0.22$ severely compresses drain-voltage scaling ($R_K^{0.22}$) whenever apparent $n$ is lowered by LDD series-resistance saturation rather than pure dose scaling.
  4. **No self-limiting feedback, no oxide electron trapping** (dominates NMOS above $V_G = 4.5\,\text{V}$ and PMOS), and **no sub-3.7 V multi-carrier / EES mechanism**.

#### 14. `suprem4/doc/device_mesh_first_row_20261231.md` & `remesh.cpp`: Follow-up items from first-row mesh work
- **Where:** `suprem4/core/src/remesh.cpp:712-770`, `decks/rit_advcmos100/`
- **Issues:**
  - `rit_advcmos100` NMOS drive current drops ~15% on the new 0.22 nm default first row and no longer matches its thesis or saved report; needs recalibration or an updated baseline report.
  - ~25% of gate-edge meshes still have one surface vertex beside the gate without a structured row under it.
  - Classical and van Dort currents at $4\times 10^{18}\,\text{cm}^{-3}$ still shift 5–8% between 0.25 nm and 0.1 nm rows.

---

### P2 — Robustness, Edge Cases, and UI/API Gaps

#### 15. `aging.cc`: Silent zero HCI damage in 3D decks
- **Where:** `Genius-TCAD-Open/src/solver/ddm_common/aging.cc:54`
- **Issue:** In 3D (`mesh_dimension() != 2`), `hot_sources()` silently returns an empty vector and `aging_stress` reports `largest hot-carrier current 0 A/cm` instead of failing or warning. (Wafer Fab blocks 3D in `fab_3d.py`, but raw Genius decks do not.)
- **Fix:** Print a clear `ERROR` (or `WARNING` if only oxide-field BTI/TDDB is intended) when `mesh_dimension() != 2`.

#### 16. `trap_levels.h`: Transient safety edge cases
- **Where:** `Genius-TCAD-Open/include/material/trap_levels.h:82-86, 102, 245-272`
- **Issues:**
  1. **Unclamped `n`, `p` in `_rates`:** If an intermediate Newton iterate has slightly negative `n` or `p`, `r.cn + r.en + r.cp + r.ep + _time[0]` can approach zero or flip sign. Clamping `std::max(n, 0.0)` in the non-AD path (or guarding denominator) avoids poles.
  2. **`set_density()` followed immediately by `TRANSIENT`:** If `AGING Type=Damage` creates new traps (or raises `N` from `0` to `> 0`) and is followed directly by a `SOLVE Type=TRANSIENT` without a DC solve in between, `last[0..2]` holds `0` or `N` instead of steady-state occupancy.
  3. **Hardcoded `v0 = 1e7 cm/s`** for both electrons and holes across all six semiconductors (`Si`, `Ge`, `GaAs`, `AlGaAs`, `Diamond`, `PolySi`), off by $1.6\text{–}2\times$ in Si and $\sim 4\times$ in GaAs electrons (inherited from Gong Ding; effectively rescales `sigma`).
  4. **Redundant `exp()` calls in `_electron_rate` / `_hole_rate`:** Each calls `_rates()` computing all four rates (both `exp(+Et/kT)` and `exp(-Et/kT)`) even though `_electron_rate` only uses `cn, en` and `_hole_rate` only uses `cp, ep`.

#### 17. `reliability.py`: Validation & metric consistency gaps
- **Where:** `workbench/reliability.py:271-275, 447-450`
- **Issues:**
  - `hci_cards` does not validate that `vgs.stress` has the same polarity as `vds` (e.g., negative `vgs.stress` on NMOS is accepted silently).
  - `hci_result` hardcodes `dVT_mV = row[1]` (constant-current $V_T$) without the `VT_lin_V` fallback that `bti_result` has (`reliability.py:382`).
  - `tddb_result` only warns when `V10y_E_V` is outside `vgs.stress`, not when `V10y_1E_V` is outside.

#### 18. `genius_specs.py`: `sigman` and `sigmap` missing from `TRAP_FORM` and editor autocomplete
- **Where:** `workbench/genius_specs.py:437-446, 860`
- **Issue:** `device_deck.py` and `docs/device-simulation.md` support `sigman=` and `sigmap=`, but `TRAP_FORM` only lists `sigma`, so both the **+ Traps…** dialog and editor autocomplete omit `sigman` and `sigmap`.

#### 19. Testing gaps (`suprem4/tests/test_genius_traps_reliability.py` & `tests/run_all.sh`)
- No end-to-end test runs `hysteresis`, `bti`, `hci`, or `tddb` on a **SUPREM-IV processed MOSFET** (polysilicon gate, spacers, real LDD doping, `regrid device`).
- `test_hysteresis` only tests NMOS (no PMOS hysteresis test).
- `test_reports` only tests early stops for `bti` and `hci`, not `hysteresis` or `tddb`.
- No unit test checks `AGING` with `Si3N4` spacers, thick oxide ($>30\,\text{nm}$), or `n == 0` nodes.
- As noted in `device_sim_remaining_work_20261231.md`, `test_viewer_web.py`, `test_maskdeck.py`, `test_genius_tet4_fvm.py`, and `test_genius_dopant_export.py` are still omitted from `tests/run_all.sh`.

---

### P3 — Documentation & Code Hygiene

#### 20. Stale section in `suprem4/doc/traps_reliability_20261231.md`
- **Where:** `suprem4/doc/traps_reliability_20261231.md:85-96`
- **Issue:** The **"The AGING card"** section was not updated in commit `81736a44`. It still prints the deleted interface-only formula `HC.Rate [I/W exp(-HC.Energy/(HC.Lambda F))]^HC.Power` and still states *"The heating field F is the mean of the quasi-Fermi force behind the carrier over 65 nm along the silicon surface"* — which directly contradicts the updated **"Hot carriers (`test hci`)"** section immediately below it.

#### 21. Default `HC.Power` mismatch between Genius and Wafer Fab
- **Where:** `Genius-TCAD-Open/src/solution/control.cc:1347` and `lib/GeniusSyntax.xml:31` (`hc.power` default `0.5`) vs. `workbench/reliability.py:45` (`HC_POWER = 0.22`).
- **Fix:** Document the distinction explicitly (0.5 for conventional non-LDD, 0.22 for LDD NMOS) or unify the defaults.

#### 22. Duplicate `#include` in `ddm_ac.cc`
- **Where:** `Genius-TCAD-Open/src/solver/ddm_ac/ddm_ac.cc:27-29`
- **Issue:** `#include "ddm_solver.h"` is included twice in three lines.

---

## Part 2: How to Calibrate the Hot-Carrier Degradation (HCI) Model

### 1. Exact Model Equations and Parameters in Genius

Understanding what each constant actually controls makes calibration clean and non-degenerate.

At the stress operating point `(vds.stress, vgs.stress)`, `AGING Type=Stress` computes, for every 2D silicon element $e$ of area $A_e$:

$$K_e = |J_e|\, A_e \, \exp\!\left(-\frac{\phi_{\text{it}}}{\lambda \, F_e}\right), \qquad F_e = \frac{|\nabla E_{F,c}|}{q} \text{ (or } \frac{|\nabla E_{F,v}|}{q}\text{)}$$

At every interface node $x_i$ on a gated Si/insulator interface, `AGING Type=Stress` sums the arriving hot-carrier flux (in $\text{A/cm}$):

$$K(x_i) = \sum_e K_e \, \frac{\exp\!\left(-d(x_i, c_e) / r\right)}{r}$$

where $d(x_i, c_e)$ is the Euclidean distance from interface node $x_i$ to element centroid $c_e$.

Then `AGING Type=Damage` creates 12 uniform interface trap levels across the silicon bandgap (6 acceptors above midgap, 6 donors below midgap) with total density (in $\text{cm}^{-2}$):

$$\Delta N_{it}(x_i, t) = \min\!\left(N_{\max},\; C_{\text{HC}} \, \left[K(x_i)\, t\right]^n\right)$$

and (with `mobility=IALM`) adds `AGED.N * dNit(x_i)` (or `AGED.P * dNit(x_i)`) to the local Coulomb scattering charge `NINT` within `LCOUL = 3 nm` of the surface.

| Parameter | Genius Card Key | Wafer Fab Key | Default | Physical Role & What Fits It |
|---|---|---|---|---|
| $\phi_{\text{it}}$ | `HC.Energy` | *(not exposed yet)* | `3.7` eV | Si–H bond-breaking threshold energy. Usually fixed at `3.7 eV` (only the ratio $\phi_{\text{it}}/\lambda$ enters the exponent). |
| $\lambda$ | `HC.Lambda` | *(not exposed yet)* | `6.8e-7` cm (n), `4.11e-7` cm (p) | Hot-carrier mean free path. Controls **drain-voltage ($V_D$) acceleration** of $K$ (and thus `life_ratio`). |
| $r$ | `HC.Reach` | *(not exposed yet)* | `1.2e-6` cm | Spatial spread from silicon bulk to interface. Controls **how far damage extends into the channel** ($\Delta V_T$ vs. $\Delta I_{D,\text{sat}}$ ratio, and forward vs. reverse $I_{D,\text{sat}}$ asymmetry). |
| $n$ | `HC.Power` | `power=` | `0.22` | Time exponent ($\Delta N_{it} \propto t^n$). Controls **slope of degradation vs. stress time** on a log–log plot (`0.2–0.35` for LDD, `0.45–0.65` for non-LDD). |
| $C_{\text{HC}}$ | `HC.Rate` | `rate=` | `7.6e12` | Damage prefactor ($\text{cm}^{-2}\,(\text{A}\cdot\text{s/cm})^{-n}$). Controls **overall magnitude of $\Delta I_D$ / $\Delta V_T$** at fixed $(V_D, V_G, t)$. |
| $N_{\max}$ | `HC.Max` | *(not exposed yet)* | `1e13` $\text{cm}^{-2}$ | Hard saturation cap on $\Delta N_{it}$ per node. |
| `AGED.N`, `AGED.P` | `PMI ... Model=IALM` | `PMI` card | `0.04` | Mobility scattering per unit aged $\Delta N_{it}$. Controls **linear $g_m$ / $1/\mu$ degradation** relative to $\Delta V_T$. |

> **Important parameter degeneracy:** `HC.Energy` and `HC.Lambda` appear **only** as the ratio $\phi_{\text{it}} / \lambda$. Always fix `HC.Energy = 3.7` eV and calibrate `HC.Lambda` — never fit both at once.

---

### 2. Required Experimental Data

To calibrate HCI on a specific CMOS technology (rather than just scaling one point), collect these measurements on **one transistor geometry** (calibration device) and hold out a **second gate length or bias set** for blind verification:

1. **Fresh DC characterization** (prerequisite):
   - $I_D$–$V_G$ at low $V_D$ (linear, $V_T$, $g_{m,\max}$, $R_{\text{sd}}$) and high $V_D$ ($I_{D,\text{sat}}$).
   - **Substrate current $I_{\text{sub}}(V_G)$** at 3–5 drain stress voltages covering the stress window (e.g., $V_D = 5.5, 6.0, 6.5, 7.0, 7.5\,\text{V}$ for 15 nm oxide, or $1.2\text{–}1.8\times V_{DD}$ for scaled nodes). This is the single most important diagnostic for calibrating the drain electric field before touching any HCI parameter.
2. **Time-series degradation** at peak-$I_{\text{sub}}$ stress ($V_G \approx V_{G,\text{peak }I_{\text{sub}}}$):
   - $\Delta I_{D,\text{lin}}(t)$, $\Delta I_{D,\text{sat}}(t)$ (forward and reverse), $\Delta g_m(t)$, and $\Delta V_T(t)$ at 5+ log-spaced stress times spanning 2–4 decades (e.g., $10, 100, 10^3, 10^4, 2\times 10^4\,\text{s}$).
3. **Drain-voltage acceleration** at fixed $V_G$ and fixed $t$ (or time-to-failure $\tau(V_D)$ to a fixed criterion, e.g. $5\%$ or $10\%$ $\Delta I_{D,\text{sat}}$):
   - At least 3–4 values of $V_D$ across the stress range.
4. **Gate-voltage dependence** at fixed $V_D$ and $t$:
   - 3–5 values of $V_G$ spanning below, at, and above $V_{G,\text{peak }I_{\text{sub}}}$ (staying below the $V_G \approx V_D$ regime where oxide electron trapping dominates, since Genius does not model oxide electron trapping yet).
5. *(Optional, for mobility scattering & profile check)*:
   - Forward vs. reverse $I_{D,\text{sat}}$ degradation ratio, subthreshold swing change $\Delta SS$, or charge-pumping $N_{it}(x)$ profile.

---

### 3. Step-by-Step Calibration Procedure

Calibrate in **strictly sequential stages** — each stage isolates one or two parameters cleanly and prevents parameters from compensating for upstream errors.

#### Stage 0: Match the Fresh Transistor AND Its Substrate Current $I_{\text{sub}}(V_G, V_D)$
*Never fit HCI parameters on top of a wrong drain electric field.*

1. **Match fresh $V_T$, $I_{D,\text{lin}}$, $I_{D,\text{sat}}$, and $R_{\text{sd}}$** first using the standard process/mobility calibration (`nint=`, `contact_res=`, gate workfunction, channel doping, LDD overlap/length).
   - Pay special attention to **gate-to-LDD overlap** ($L_{\text{drawn}} - L_{\text{eff}}$) and **LDD peak doping & lateral gradient**! As `traps_reliability_20261231.md` proved, an error of 100 nm in gate-to-LDD overlap changes simulated $\Delta I_{D,\text{sat}}$ by $30\times$ because channel traps cost $0.3\%/(10^{12}\cdot 10\,\text{nm})$ while LDD traps cost only $0.01\%$.
2. **Turn on `impact=local` (Valdinoci or Selberherr) and simulate $I_{\text{sub}}(V_G, V_D)$** across all measured $(V_G, V_D)$ stress points.
3. **Check BOTH the magnitude AND the $V_D$ slope of $I_{\text{sub}}$:**
   - Remember Hu's identity: $K / I_D \propto (I_{\text{sub}} / I_D)^{\phi_{\text{it}}/\phi_i} \approx (I_{\text{sub}} / I_D)^{2.85}$.
   - **Rule of thumb:** If your simulated $I_{\text{sub}}(V_{D,\text{high}}) / I_{\text{sub}}(V_{D,\text{low}})$ is off by a factor of $2\times$, your hot-carrier flux ratio $K(V_{D,\text{high}}) / K(V_{D,\text{low}})$ will automatically be off by $2^{2.85} \approx 7.2\times$!
   - Adjust LDD implant dose/anneal/gradient (or analytic `N.PEAK`, `X.CHAR`, `Y.CHAR`) until simulated $I_{\text{sub}}(V_G, V_D)$ matches both the **peak position in $V_G$** and the **ratio across $V_D$** within $\sim 20\text{–}30\%$.
   - *Verify mesh convergence at the drain:* refine lateral mesh spacing around the drain junction (`2.5–5 nm`) and confirm `I_hot` changes by $< 2\%$.

#### Stage 1: Fit the Time Exponent `HC.Power` ($n$)
1. From the measured time series at peak-$I_{\text{sub}}$ stress, plot $\log|\Delta I_{D,\text{sat}}(t)|$ (and $\log|\Delta V_T(t)|$) vs. $\log t$.
2. Fit the linear slope over the mid-to-late stress window (excluding the first few seconds if noisy, and excluding late saturation if $\Delta I_D > 15\text{–}20\%$):
   $$n = \frac{d \ln |\Delta I_{D,\text{sat}}|}{d \ln t}$$
   - Expect $n \approx 0.20\text{–}0.35$ for LDD NMOS, $n \approx 0.45\text{–}0.65$ for single-drain / non-LDD NMOS.
3. Cross-check in simulation: run `AGING Type=Damage` at 3–4 times with that `HC.Power` and verify that the simulated $\Delta I_{D,\text{sat}}(t)$ slope matches $n$ (at high $\Delta N_{it}$, nonlinear channel pinch-off or `HC.Max` clamping can bend the simulated slope slightly below `HC.Power`).

#### Stage 2: Fit the Mean Free Path `HC.Lambda` ($\lambda$) to Drain-Voltage Acceleration
1. Keep `HC.Energy = 3.7` eV fixed.
2. From the measured $V_D$ series at fixed $V_G$ and fixed stress time $t$, compute the measured degradation ratio across the stress range:
   $$R_{\text{meas}} = \frac{|\Delta I_{D,\text{sat}}(V_{D,2}, t)|}{|\Delta I_{D,\text{sat}}(V_{D,1}, t)|}$$
   (Or, even better, if you measured time-to-failure $\tau(V_D)$ to a fixed $\Delta I_D$ criterion, use $R_{\tau,\text{meas}} = \tau(V_{D,1}) / \tau(V_{D,2})$ directly — that decouples $\lambda$ from any error in $n$!)
3. Run `AGING Type=Stress` at $V_{D,1}$ and $V_{D,2}$ for several candidate values of `HC.Lambda` (typically in the range `4.5e-7` to `8.0e-7 cm` for electrons in Si):
   - Decreasing `HC.Lambda` **steepens** $V_D$ acceleration ($\partial \ln K / \partial (1/F) = -\phi_{\text{it}} / \lambda$).
   - Match either $K(V_{D,2}) / K(V_{D,1}) \approx R_{\tau,\text{meas}}$ (preferred) or simulated $|\Delta I_D(V_{D,2}) / \Delta I_D(V_{D,1})| \approx R_{\text{meas}}$.
   - **Check:** After picking `HC.Lambda`, inspect `I_hot` across $V_G$ at fixed $V_D$ — the peak of $I_{\text{hot}}$ in $V_G$ should align with the measured worst-case $V_G$.

#### Stage 3: Fit the Spatial Reach `HC.Reach` ($r$) to $\Delta V_T$ vs. $\Delta I_{D,\text{sat}}$ and Forward/Reverse Asymmetry
1. `HC.Reach` controls how far the hot-carrier damage tail spreads from the peak field inside the LDD into the inversion channel:
   - Larger `HC.Reach` pushes more traps into the channel $\rightarrow$ increases $\Delta V_T$ and $\Delta I_{D,\text{lin}}$ relative to $\Delta I_{D,\text{sat}}$, and changes the ratio $\Delta I_{D,\text{sat,rev}} / \Delta I_{D,\text{sat,fwd}}$.
   - Smaller `HC.Reach` keeps traps localized near the drain junction $\rightarrow$ stronger reverse-vs-forward $I_{D,\text{sat}}$ asymmetry and smaller $\Delta V_T$ for the same $\Delta I_{D,\text{sat}}$.
2. Sweep `HC.Reach` (typically `0.5e-6` to `2.5e-6 cm`, i.e., `5–25 nm`), adjusting `HC.Rate` at each step to keep $\Delta I_{D,\text{sat}}$ at the reference stress equal to the measurement, until:
   - Simulated $\Delta V_T$ matches measured $\Delta V_T$ at the reference stress, **and**
   - Simulated $\Delta I_{D,\text{sat,rev}} / \Delta I_{D,\text{sat,fwd}}$ (and, if available, charge-pumping $N_{it}(x)$ in the channel) agrees with measurement.

#### Stage 4: Fit the Prefactor `HC.Rate` ($C_{\text{HC}}$) and Mobility Scattering `AGED.N`
1. **Fit `HC.Rate`:** At the chosen `(HC.Energy, HC.Lambda, HC.Reach, HC.Power)`, scale `HC.Rate` so simulated $\Delta I_{D,\text{sat}}$ minimizes RMS log-error across all calibration $(V_D, V_G)$ stresses. Because $\Delta N_{it} \propto C_{\text{HC}}$, one or two secant iterations converge to $< 1\%$.
2. **Check/fit `AGED.N` (if linear $g_m$ / mobility data are available):**
   - Compare simulated $\Delta g_{m,\max} / g_{m,\max}$ (or $\Delta(1/\mu)$ vs. $N_s$ as in `test_scattering`) against measurement at matched $\Delta V_T$.
   - If $\Delta V_T$ matches but $\Delta g_m$ is too small (or too large), adjust `PMI Region=<Si> Type=Mobility Model=IALM real<AGED.N>=<val>` (typically `0.01–0.08`, default `0.04`), then re-tweak `HC.Rate` slightly.

#### Stage 5: Blind Validation and Lifetime Extraction
1. **Blind checks (do not retune):**
   - Predict $\Delta I_{D,\text{sat}}$ on a **different gate length** (e.g., $L_{\text{cal}} \pm 0.1\,\mu\text{m}$) at the same process conditions.
   - Predict $\Delta I_{D,\text{sat}}$ across **$V_G$** (from $V_T + 0.5\,\text{V}$ up to $V_D/2$) and across **stress times**.
   - Check the RMS factor across all blind points; if a second gate length is off systematically, revisit Stage 0 ($L_{\text{eff}}$ and LDD overlap).
2. **Lifetime extrapolation in `test hci`:**
   - **Recommended right now (production):** Once `HC.Lambda` is calibrated to your $V_D$ slope, pass one measured stress point directly to `test hci` via `measured=<loss_pct> measured.time=<t_s> limit=<10> power=<n>`. That anchors the absolute lifetime directly to your silicon while using Genius only for the voltage acceleration factor `life_ratio` (and eliminates cross-technology prefactor error).
   - **Watch the $< 3.7\,\text{V}$ regime:** If $V_{DD} < 3.7\,\text{V}$, a single-particle lucky-electron law with $\phi_{\text{it}} = 3.7\,\text{eV}$ underestimates hot-carrier generation at $V_{DD}$ (it misses electron–electron scattering and multi-vibrational Si–H excitation), so `life_ratio` becomes **optimistic** (real lifetime is shorter than predicted). Do not extrapolate below $V_{DD} \approx 3.7\,\text{V}$ without measuring stress data closer to $V_{DD}$ or switching to an effective lower $\phi_{\text{it}}$ / EES model.

---

### 4. Practical Deck Template for Calibrating Today

Until `test hci` exposes `lambda=`, `reach=`, and `energy=` directly (Fix #11 above), run Stages 2–3 with a small Genius deck (or `test custom`) so you can sweep `HC.Lambda`, `HC.Reach`, and `HC.Rate` directly:

```genius
# --- 1. Fresh baseline (V_T, I_dlin, I_dsat forward & reverse) ---
SOLVE Type=Equilibrium
SOLVE Type=DCSWEEP VScan=drain VStart=0 VStep=0.05 VStop=0.1 out.prefix=ramp_d
SOLVE Type=DCSWEEP VScan=gate  VStart=0 VStep=0.1  VStop=5.5 out.prefix=fresh_lin
SOLVE Type=DCSWEEP VScan=drain VStart=0.1 VStep=0.25 VStop=5.5 out.prefix=fresh_sat_fwd

# --- 2. Stress operating point (also check I(Body) = I_sub here!) ---
SOLVE Type=DCSWEEP VScan=gate  VStart=5.5 VStep=-0.25 VStop=1.5 out.prefix=ramp_gs
SOLVE Type=DCSWEEP VScan=drain VStart=5.5 VStep=0.25  VStop=7.0 out.prefix=stress_iv
AGING Type=Stress HC.Energy=3.7 HC.Lambda=5.7e-7 HC.Reach=1.2e-6 out.prefix=stress_7v

# --- 3. Apply calibrated damage at t = 2e4 s and re-measure ---
SOLVE Type=DCSWEEP VScan=drain VStart=7.0 VStep=-0.5 VStop=0.1 out.prefix=ramp_back
SOLVE Type=DCSWEEP VScan=gate  VStart=1.5 VStep=-0.25 VStop=0.0 out.prefix=ramp_g0
# HC.Rate = C_HC * t^n  (e.g. 7.6e12 * (2e4)^0.22 = 6.72e13)
AGING Type=Damage HC.Rate=6.72e13 HC.Power=0.22 HC.Max=1e13 out.prefix=dmg_7v
SOLVE Type=DCSWEEP VScan=gate  VStart=0 VStep=0.1 VStop=5.5 out.prefix=aged_lin
SOLVE Type=DCSWEEP VScan=drain VStart=0.1 VStep=0.25 VStop=5.5 out.prefix=aged_sat_fwd
```

Once `(HC.Lambda, HC.Reach, HC.Power, HC.Rate)` are determined:
- Update the defaults or pass `rate=` and `power=` (and `lambda=`, `reach=`, `energy=` once Fix #11 lands) on `test hci`, plus `measured=` and `measured.time=` for lifetime calculation.

---

### 5. Why the 2026-12-31 Fit Missed $V_D$ Slope ($1.9\times$ vs. $3.6\times$) and 8 nm Blind ($2$–$5\times$)

Diagnosing the two known errors in `traps_reliability_20261231.md` clarifies what calibration alone can fix vs. what requires model changes:

1. **Why $V_D$ growth from 5.5 to 7.5 V is $1.9\times$ instead of $3.6\times$ (~$20\times$ too small in `life_ratio`):**
   - **Cause A (Stage 0 — LDD field profile):** Simulated $I_{\text{sub}}$ at $V_G = 1.5\,\text{V}$ drops from $1.08\times$ measured at $5.5\,\text{V}$ to $0.53\times$ at $7.5\,\text{V}$ — a $2.04\times$ under-prediction of $I_{\text{sub}}$ growth. Because $\phi_{\text{it}}/\phi_i \approx 3.7/1.3 = 2.85$, that alone under-predicts $K(7.5)/K(5.5)$ by $2.04^{2.85} \approx 7.6\times$ (and $\Delta I_D$ growth by $7.6^{0.22} \approx 1.56\times$). Tightening the LDD lateral profile / $n^+$ offset so $I_{\text{sub}}(V_D)$ keeps its measured slope recovers most of the missing growth.
   - **Cause B (Stage 2 — `HC.Lambda = 6.8 nm` vs. `5.7 nm`):** The report itself notes that substrate currents preferred `5.7 nm`, not `6.8 nm`. Raising $\phi_{\text{it}}/\lambda$ from $5.44$ to $6.49\,\text{MV/cm}$ adds another $\sim 2\times$ in $K(7.5)/K(5.5)$. Together, Causes A + B explain almost the entire $18\text{–}20\times$ shortfall in `life_ratio` ($1.9 \times 1.56 \times 2^{0.22} \approx 3.5\times$ vs. $3.6\times$ measured!).
   - **Cause C (Model form):** Forcing $\Delta N_{it} \propto (K \cdot t)^n$ with $n = 0.22$ compresses any change in $K$ to the $0.22$ power. If a device's low apparent $n$ comes from LDD series-resistance saturation rather than pure dose kinetics, calibrating `HC.Lambda` directly to $\tau(V_D)$ (not just $\Delta I_D(V_D)$) is essential.

2. **Why the 8 nm oxide blind test is $2\text{–}5\times$ too high (and worsens with $V_G$):**
   - **Nonlocal heating (local DD field overshoot):** In thinner oxide (`8 nm` vs. `15 nm`) with higher LDD doping (`2e18` vs. `1e18`), the drain field peak is much narrower ($l_c \propto t_{\text{ox}}^{1/3} x_j^{1/3}$). Electrons crossing a narrow peak cannot equilibrate to the local field $F = |\nabla \phi_n|$ over one energy relaxation length ($\sim 50\text{–}80\,\text{nm}$), so local-field lucky-electron models systematically **over-predict** hot carriers in sharper junctions unless upgraded to nonlocal energy balance (`EBML3` $T_n$) or an effective smoothed energy field.
   - **Missing transverse-field $E_\perp$ factor:** `aging.cc` uses a purely geometric kernel `exp(-dist/reach)/reach` with no dependence on the vertical field pushing electrons away from or toward the Si/SiO$_2$ interface, which explains why the 8 nm error grows monotonically from $2.0\times$ at $V_G = 1.5\,\text{V}$ to $4.9\times$ at $V_G = 3.0\,\text{V}$.

---

## Suggested Fix Order

1. **Quick correctness fixes (1 PR):** Fixes #1 (`HC.LambdaN`/`P`), #2 (`isfinite` guard), #5 (`hysteresis`/`tddb` early-stop & curve-key pairing), #6 (`ln_median_life`), #7 (`TrapHeat(false)` in `ddmac`), #8 (`sigma > 0` check), #9 (negative `E_ox` max in `bti_result`), #15 (3D error in `aging_stress`), #17, #18, #20, #22.
2. **Calibration & geometry unblockers (1 PR):** Fixes #3 (`vgs.supply=` in `test hci`), #4 (channel-weighted or damage-matched `life_ratio`), #10 (remove 30 nm cap & same-material spacer restriction for aging), #11 (expose HCI/TDDB/BTI law keys on the test cards), #12 (`a.Nf` scattering & decouple aged traps from `ACC.COUL = 0.25`).
3. **Physics & validation follow-up:** Refit `measured_nmos()` LDD + `HC.Lambda` using the Stage 0–5 workflow above, add a second published HCI dataset, run all four reliability tests on a SUPREM-IV processed CMOS deck, and evaluate using `EBML3` carrier temperature $T_n$ (or nonlocal energy relaxation) + transverse-field barrier factor for cross-technology HCI scaling.
