# Code and Physics Audit: Aging, Traps, and Reliability Models

**Scope:** Independent code and physics review of the Genius C++ trap, aging, gate-field, and mobility-scattering implementation and the Wafer Fab Python reliability framework at commit `eb5b8f65` (`genius-trap-mobility`), following the initial review fixes of 2027-01-01.

**Files reviewed:**
- **Traps & Solvers (C++):** `Genius-TCAD-Open/include/material/trap_levels.h`, `include/material/PMI.h`, `src/solver/ddm_common/ddm_solver.cc`, `src/solver/ddm1/ddm1_semiconductor.cc`, `src/solver/ddm1/ddm1_semiconductor_fast.cc`, `src/solver/ddm1/ddm1_boundary_is_interface.cc`, `src/solver/ddm2/ddm2_semiconductor.cc`, `src/solver/ddm2/ddm2_boundary_is_interface.cc`, `src/solver/ebm3/ebm3_semiconductor.cc`, `src/solver/ebm3/ebm3_semiconductor_jacob.cc`, `src/solver/ebm3/ebm3_boundary_is_interface.cc`, `src/solver/dg/dg_semiconductor.cc`, `src/solver/dg/dg_boundary_is_interface.cc`, `src/solver/poisson/poisson_semiconductor.cc`, `src/solver/poisson/poisson_boundary_is_interface.cc`, `src/solver/ddm_ac/ddm_ac.cc`, `src/solver/ddm_ac/ddmac_utils.cc`, `src/solver/ddm_ac/ddmac_boundary_is_interface.cc`, `src/solver/ddm_ac/ddmac_semiconductor.cc`, `src/solution/semiconductor_region.cc`, `src/solution/vtk_io.cc`, `src/hook/surface_recombination_hook.cc`.
- **Aging, Oxide Field & Mobility Scattering (C++):** `Genius-TCAD-Open/include/solver/aging.h`, `src/solver/ddm_common/aging.cc`, `src/solution/control.cc`, `include/bc/boundary_condition_is.h`, `src/bc/boundary_nearest_point.cc`, `src/solver/ddm_common/gate_current.cc`, `src/material/Si/Si_mob_IALM.cc`, `lib/GeniusSyntax.xml`.
- **Wafer Fab Reliability & Tests (Python):** `workbench/reliability.py`, `workbench/contact_export.py`, `workbench/device_deck.py`, `workbench/electrical.py`, `workbench/genius_specs.py`, `workbench/time_tests.py`, `workbench/fab_3d.py`, `suprem4/tests/test_genius_traps_reliability.py`.

---

## 1. Executive Summary

### What is solid
- **Core DDML1 / DG trap dynamics and charge conservation:** `TrapLevels` (`include/material/trap_levels.h`) unifies six previously duplicated material plugins cleanly. Variable-step BDF1/BDF2 coefficients (`set_trap_time()`), positivity guard (`second_order_ok()`), Milne local truncation error (`trap_LTE_norm()`), and small-signal AC trap lag (`Dynamic()`, $\Delta\delta n_t = \frac{-i\omega}{A_n + A_p + i\omega}\delta n_t^{(0)}$) are mathematically exact for the isothermal Poisson and carrier continuity equations.
- **Fast DDML1 assembly cache safety:** `_ddm1_fast` caches `NodePart()` per solve, and `FVM_Node::new_dof_map()` invalidates it on every new `SOLVE` card, so `AGING Type=Damage` updates to `aged_traps()` are not stale on subsequent `DDML1` solves.
- **Progress from commit `eb5b8f65`:** Most P0/P1 defects from the earlier review (`suprem4/doc/traps_reliability_mobility_review_20270101.md`) were cleanly fixed—separate `HC.LambdaN`/`HC.LambdaP`, finite checks in `hot_source()`, `settle()` for newly created aged traps, log-space TDDB lives, `vgs.supply=` and damage-matched `life_ratio`, exposing BTI/HCI/TDDB law keys, early-stop handling in `hysteresis`/`tddb`, fixed-charge scattering, decoupling `ACC.COUL` from aged traps, and `TrapHeat(false, ...)` in `ddmac_boundary_is_interface.cc`.

### Key remaining issues uncovered in this audit
1. **Critical solver bugs (P0):**
   - `ebm3_boundary_is_interface.cc` has **two copy-paste bugs** in interface-trap assembly: the electron energy (`Tn`) residual uses `TrapHole` instead of `TrapElec`, and the hole continuity (`p`) Jacobian uses `TrapElec` instead of `TrapHole`.
   - `trap_levels.h` divides by both degeneracy factors (`ni/g_n` and `ni/g_p`), which **violates detailed balance** ($n_1 p_1 = n_i^2 / (g_n g_p) \neq n_i^2$) and creates spurious nonzero recombination at 0 V thermal equilibrium whenever $g_n g_p \neq 1$.
2. **High-priority code bugs (P1):**
   - A print-only or invalid `PMI Type=Trap` card **doubles every existing trap density** because `calibrate()` returns without clearing `_store` while `set_pmi()` / `pmi_init_bc()` still run `init_node()` / `init_bc_node()`.
   - High-$\kappa$ / dual-insulator `covered` gate detection in `boundary_nearest_point.cc` fails for line `GateContact`s and short gates with wide spacers, and `gate_current.cc` never checks `GateTarget::covered` at all.
   - `ebm3_semiconductor_jacob.cc` skips Poisson Jacobian derivatives whenever net bulk trapped charge passes through zero (`if (TrappedC != 0)` checks only primal value).
   - `ddm2` uses lagged `node_data->Eg()` in `TrapHeat` (missing `dEg/dT`), and both `ddm2` and `ebm3` compute `qFn()`/`qFp()` **before** updating `Nc(T)`/`Nv(T)` (and omit `dEcStrain`/`dEvStrain`), corrupting `aging.cc::hot_source()` under self-heating or strain.
   - `DDMAC::add_trap_response()` omits the frequency-dependent lag $\Delta(\delta n_t)$ from the thermal and energy-balance equations (`enable_Tl`, `enable_Tn`, `enable_Tp`).
3. **Reliability post-processing bugs (P2):**
   - `_life()` / `_lifetime()` in `workbench/reliability.py` misreports `"not reached"` if `damage[0] == 0` and `damage[1] >= limit`.
   - `_time_of()` / `_life_ratio()` still does an unnecessary `exp`/`log` round-trip via `_seconds()`, and `life_ratio` breaks (becomes `rate`-dependent) if stress damage hits `HC.Max`.
   - Unchecked division by `drive[0][way]` (`ZeroDivisionError`), `OverflowError` risk in `lifetime_s`, empty `.dat` crashes in `hysteresis_result`/`tddb_result`, and steady-state `0/0` NaN risk in `trap_levels.h` for single-carrier traps at low $T$ or wide bandgap.
4. **Core physics limitations:**
   - Oxide field uses a chord `(V_gate - psi_Si)/t` instead of the local normal insulator field $-\nabla\psi_{\text{ins}}\cdot\hat{\mathbf{n}}$, unnecessarily disabling high-$\kappa$ stacks and inflating thin-oxide TDDB gate area (by up to $+60\%$ on a $0.1\,\mu\text{m}$ gate via 30 nm diagonal spacer targets).
   - HCI remains local-field DD (ignores `EBML3` $T_n$/$T_p$ and nonlocal energy relaxation), omits transverse oxide-field barrier modulation, couples dose and time to one low exponent `n = 0.22`, and maps PMOS secondary hot electrons into interface traps rather than oxide electron trapping.
   - `AGED.P = 0.04` in `Si_mob_IALM.cc` is uncalibrated and implicitly $\sim 1.9\times$ stiffer per trap than electrons due to `D1P_COUL = 1.07e14` vs. `D1N_COUL = 2.0e14`.
   - NBTI hardcodes `Nit.Tox = 1` ($\propto 1/t_{\text{ox}}$), and `AGING` hardcodes negative oxide field only (blocking PBTI).
   - `1/E` TDDB uses a linearized temperature factor that can invert field dependence for custom $\delta > 0.02585\,\text{eV}$, and `V10y_1E_V` interpolates linearly in $V_G$ instead of $1/V_G$.

---

## 2. Code Findings

### P0 — Critical Correctness Bugs

#### C1. `ebm3_boundary_is_interface.cc`: Wrong trap rates in EBML3 interface residual and Jacobian
- **Where:**
  - `Genius-TCAD-Open/src/solver/ebm3/ebm3_boundary_is_interface.cc:235-238` (Residual)
  - `Genius-TCAD-Open/src/solver/ebm3/ebm3_boundary_is_interface.cc:507-511` (Jacobian)
- **Code:**
  ```cpp
  // Residual (lines 235-238):
  if(sregion->get_advanced_model()->enable_Tn())
    VecSetValue(f, fvm_nodes[i]->global_offset()+node_Tn_offset, -1.5*kb*Tn*TrapHole, ADD_VALUES);
  if(sregion->get_advanced_model()->enable_Tp())
    VecSetValue(f, fvm_nodes[i]->global_offset()+node_Tp_offset, -1.5*kb*Tp*TrapHole, ADD_VALUES);

  // Jacobian (lines 507-511):
  AutoDScalar TrapElec = mt->trap->ElectronTrapRate(false,n,ni,T);
  AutoDScalar TrapHole = mt->trap->HoleTrapRate    (false,p,ni,T);
  jac->add_row(  index[node_n_offset],  n_node_var,  &index[0],  (-TrapElec*boundary_area).getADValue() );
  jac->add_row(  index[node_p_offset],  n_node_var,  &index[0],  (-TrapElec*boundary_area).getADValue() );
  ```
- **Impact:**
  1. Line 236 subtracts hole capture energy (`TrapHole`) from the **electron** energy balance (`node_Tn_offset`) instead of `TrapElec`. Meanwhile the Jacobian (line 515) differentiates `TrapElec`, so residual and Jacobian disagree whenever `TrapElec != TrapHole` (all transients and all unconverged Newton iterates).
  2. Line 510 inserts `-TrapElec` derivatives into the **hole** continuity Jacobian row (`index[node_p_offset]`) instead of `-TrapHole`, corrupting Newton convergence in EBML3 whenever interface traps are present (including after `AGING Type=Damage` or with `dit=` / `trap type=interface`).
  3. *(Related, line 492 in the same file)*: surface recombination Jacobian for `node_Tp_offset` computes `Hp = 1.5*kb*Tn*GSurf` using `Tn` instead of `Tp`.
- **Why tests missed it:** `test_derivatives` in `suprem4/tests/test_genius_traps_reliability.py` only tests **bulk** traps in a 1D diode (no `InsulatorSemiconductorInterfaceBC`).
- **Fix:** Change line 236 `TrapHole` $\to$ `TrapElec`, line 510 `TrapElec` $\to$ `TrapHole`, and line 492 `Tn` $\to$ `Tp`. Add an EBML3 interface-trap finite-difference Jacobian test.

#### C2. `trap_levels.h`: Degeneracy factors `g_n` and `g_p` violate detailed balance
- **Where:** `Genius-TCAD-Open/include/material/trap_levels.h:97, 107`
- **Code:**
  ```cpp
  r.emission = t.sigma_n*v/t.g_n*ni*exp(t.E_t/kb/Tl);   // n_1 = n_i * exp(+Et/kT) / g_n
  r.emission = t.sigma_p*v/t.g_p*ni*exp(-t.E_t/kb/Tl);  // p_1 = n_i * exp(-Et/kT) / g_p
  ```
- **Physics & Math:** In thermal equilibrium ($n p = n_i^2$), detailed balance requires zero net capture for both carriers simultaneously ($R_n = R_p = 0$), which demands:
  $$n_1 p_1 = n_i^2$$
  With the current code, $n_1 p_1 = n_i^2 / (g_n g_p)$. Whenever a user sets standard semiconductor trap degeneracies via `PMI Type=Trap` (e.g., `double<gn>=2`, `double<gp>=4`, or `gn != 1/gp`), $n_1 p_1 \neq n_i^2$, producing **spurious perpetual net recombination or generation and non-zero current at 0 V thermal equilibrium**:
  $$R_{\text{eq}} = N \frac{c_n c_p n_i^2 (1 - 1/(g_n g_p))}{c_n(n + n_1) + c_p(p + p_1)} \neq 0$$
  (The default `g_n = g_p = 1` hides the bug because $1 \cdot 1 = 1$.)
- **Fix:** In standard SRH degeneracy theory (Shockley & Last 1957; Sentaurus / Silvaco), a single occupancy degeneracy ratio $g = g_{\text{occ}}/g_{\text{empty}}$ shifts the effective trap level by $-kT\ln g$, giving $n_1 = (n_i / g) e^{E_t/kT}$ and $p_1 = (g\, n_i) e^{-E_t/kT}$ so $n_1 p_1 = n_i^2$ identically. Either replace `(g_n, g_p)` with a single ratio $g = g_n / g_p$ (so `n_1 = ni * (g_p/g_n) * exp(Et/kT)` and `p_1 = ni * (g_n/g_p) * exp(-Et/kT)`), or enforce $g_n \cdot g_p = 1$ in `calibrate()`.

---

### P1 — High-Priority Bugs

#### C3. `trap_levels.h`: Print-only or invalid `PMI Type=Trap` cards duplicate all existing traps
- **Where:** `Genius-TCAD-Open/include/material/trap_levels.h:335-355`, `src/solution/semiconductor_region.cc:352-363`, `src/solution/control.cc:1494-1495`
- **Bug:**
  - When `SolverControl::set_pmi()` processes a `PMI Region=Sub Type=Trap` card, `SemiconductorSimulationRegion::set_pmi()` calls `calibrate()`, and then **unconditionally** calls `init_node()` on every local node, followed by `pmi_init_bc()` calling `init_bc_node()` on every boundary node.
  - Inside `TrapLevels::calibrate()`, `_store.clear()` is only called at line 353—**after** both `if (!any) return 0;` (print-only card, line 335) and all error returns `return _error(...)` (lines 337-350, where `material.cc` prints a warning and continues).
  - Consequently, placing a print-only `PMI Region=Sub Type=Trap` card (or a mistyped card that fails validation) after valid trap cards causes `init_node()` and `init_bc_node()` to append a **second full copy** of every existing spec into `_store`, **silently doubling the trap density**.
  - Similarly, a card containing only `double<Prefactor>=...` leaves `any == false` and hits the same duplication path.
- **Fix:** Clear `_store` inside `init_node()`? No (`init_node` is called per node). Instead, make `_add(spec, N)` replace/update an existing entry for `(TrapLocation, spec)` (or have `calibrate()` set a `_dirty` flag so `init_node()` / `init_bc_node()` are no-ops unless a new spec was actually committed).

#### C4. `boundary_nearest_point.cc` & `gate_current.cc`: High-$\kappa$ / dual-insulator `covered` gate detection flaws
- **Where:**
  - `Genius-TCAD-Open/src/bc/boundary_nearest_point.cc:171-174, 218-220, 248-254`
  - `Genius-TCAD-Open/src/solver/ddm_common/gate_current.cc` (all `_gate_target` loops)
  - `Genius-TCAD-Open/include/bc/boundary_condition_is.h:189`
  - `Genius-TCAD-Open/src/solver/ddm_common/aging.cc:310-313`
- **Bugs:**
  1. **`gate_current.cc` ignores `GateTarget::covered`:** While `aging.cc` skips `_gate_target[k].covered`, `gate_current.cc` does not check `.covered` anywhere. On a dual-insulator stack (`SiO2` + `HfO2`), direct or FN gate tunneling still computes spurious tunneling current through the `SiO2` edge path around the `HfO2` layer.
  2. **Broken for line `GateContact`s (`conductor == NULL`):** Line 171 sets `f.gate = (conductor ? conductor : insulator)->subdomain_id()`. When a gate is a boundary `GateContact` (no conductor region), the `HfO2` gate face gets `f.gate = HfO2_id` while the `SiO2` edge face gets `f.gate = SiO2_id`. Then `covered[HfO2_id]` is incremented while `open[SiO2_id]` is incremented, so `covered[SiO2_id]` stays `0`, and `covered[target.gate] > open[target.gate]` is always `false`.
  3. **Majority vote `covered[g] > open[g]` fails on short gates with wide spacers:** In 2D (`far = 200 nm`), a short high-$\kappa$ gate (e.g., $L_g = 20\,\text{nm}$ with `SiO2` spacers extending 150 nm on each side and touching the gate sidewall) can have far more `SiO2` spacer nodes with `t < other` (`open[g]`) than channel nodes directly under `HfO2` (`covered[g]`). `open[g]` outvotes `covered[g]` and all channel nodes receive bogus edge-path oxide fields.
  4. **`has_gate()` counts covered targets:** `has_gate()` returns `_gate_target_total + _far_gate_target_total > 0` even when 100% of targets are `covered`. In `aging_stress()`, `nearest` remains `1e30` and `farthest = max(30*nm, 1.5*nearest) = 1.5e30`—harmless if all gates are covered, but in a device with one covered gate and one uncovered thick-oxide gate it disables the `farthest` cutoff.
- **Fix:**
  - Check `if (_gate_target[k].covered) continue;` in `gate_current.cc`.
  - Key `f.gate` by `conductor ? conductor->subdomain_id() : bc->bc_id()` (or a `(is_bc, id)` map) rather than `insulator->subdomain_id()`.
  - Evaluate `covered` **per channel node** (whether the straight segment from the channel node to the gate point passes through a second insulator, or whether `best_covered && other < t`), rather than a global vote across the whole gate.
  - Exclude covered targets from `has_gate()` (or separate `has_open_gate()`), and guard `nearest < 1e29` before computing `1.5*nearest`.

#### C5. `ebm3_semiconductor_jacob.cc`: `if (TrappedC != 0)` drops Poisson Jacobian derivatives at zero net charge
- **Where:** `Genius-TCAD-Open/src/solver/ebm3/ebm3_semiconductor_jacob.cc:902-906`
- **Code:**
  ```cpp
  AutoDScalar TrappedC = mt->trap->ChargeAD(true);
  if (TrappedC != 0)
  {
    jac->add_row( index[node_psi_offset], n_node_var, &index[0], (TrappedC*fvm_node->volume()).getADValue() );
  }
  ```
- **Bug:** `AutoDScalar::operator!=(PetscScalar)` (`include/math/adolc.h:1019`) compares only the primal scalar value (`val != v`), ignoring derivatives. When bulk traps have zero net charge value (e.g., symmetric donor and acceptor traps at midgap, or a charge-neutral crossing), `TrappedC != 0` is `false` and the nonzero derivatives $\partial Q_{\text{trap}}/\partial n$, $\partial Q_{\text{trap}}/\partial p$, $\partial Q_{\text{trap}}/\partial T$ are omitted from the Poisson Jacobian. (`ddm1_semiconductor.cc:1500` and `ddm2_semiconductor.cc:1248` call `jac->add_row(...)` unconditionally.)
- **Fix:** Remove the `if (TrappedC != 0)` guard.

#### C6. `ddm2` and `ebm3`: Lagged `Eg`, `Nc`, `Nv` and missing strain shift in `TrapHeat` and `qFn`/`qFp`
- **Where:**
  - `Genius-TCAD-Open/src/solver/ddm2/ddm2_semiconductor.cc:668-669, 1257-1258, 1639-1649`
  - `Genius-TCAD-Open/src/solver/ddm2/ddm2_boundary_is_interface.cc:202-203, 401-402`
  - `Genius-TCAD-Open/src/solver/ebm3/ebm3_semiconductor_jacob.cc:1156-1166`
- **Bugs:**
  1. In `ddm2_semiconductor.cc` and `ddm2_boundary_is_interface.cc`, `EcEi` and `EiEv` for `TrapHeat` use `node_data->Eg()` (from the previous accepted step, at $T_{\text{old}}$, and including BGN) rather than `mt->band->Eg(T)` (differentiated w.r.t. $T$ in the Jacobian, matching `ebm3` and `ddmac_boundary_is_interface.cc`). This omits $\partial E_g/\partial T$ from the DDML2 thermal Jacobian and causes a small residual/Jacobian inconsistency when $T$ changes during Newton iterations.
  2. In both `ddm2_semiconductor.cc:1639-1649` and `ebm3_semiconductor_jacob.cc:1156-1166`, `node_data->qFn()` and `node_data->qFp()` are computed **before** `node_data->Nc() = mt->band->Nc(T)` and `node_data->Nv() = mt->band->Nv(T)` are updated, and **without** `node_data->dEcStrain()` / `node_data->dEvStrain()` (which `ddm1` and `dg` include). Under self-heating or mechanical stress/van Dort shifts, `aging.cc::hot_source()` differentiates these stale/unshifted `qFn`/`qFp` values.
- **Fix:** Use `mt->band->Eg(T)` (and `mt->band->Nc(T)`/`Nv(T)`) in DDML2 `TrapHeat`. Move `node_data->Nc()`/`Nv()` updates **above** `qFn`/`qFp` in `DDM2_Update_Solution` and `EBM3_Update_Solution`, and include `dEcStrain`/`dEvStrain` as in `DDM1_Update_Solution`.

#### C7. `ddmac_utils.cc`: Missing dynamic trap lag in `DDM_AC` thermal / energy-balance equations
- **Where:** `Genius-TCAD-Open/src/solver/ddm_ac/ddmac_utils.cc:99-126`
- **Bug:** `DDMAC::add_trap_response()` adds the frequency-dependent lag correction $\Delta(\delta n_t) = \frac{-i\omega}{A_n + A_p + i\omega}\delta n_t^{(0)}$ to `POTENTIAL`, `ELECTRON`, and `HOLE` rows only. When lattice heating (`enable_Tl()`) or carrier heating (`enable_Tn()`, `enable_Tp()`) is active in AC, `J_` and `ddmac_boundary_is_interface.cc` include the quasi-static ($\omega = 0$) derivatives of `TrapHeat`, `Hn`, and `Hp`, but never subtract the high-frequency lag correction as traps freeze out ($\omega \gg A_n + A_p$).
- **Fix:** When `enable_Tl()` / `enable_Tn()` / `enable_Tp()` is set, add the corresponding dynamic $\Delta(\delta R_n) = -A_n \Delta(\delta n_t)$ and $\Delta(\delta R_p) = +A_p \Delta(\delta n_t)$ heat terms to `TEMPERATURE`, `E_TEMP`, and `H_TEMP` in `add_trap_response()`.

---

### P2 — Medium-Priority Bugs & Edge Cases

#### C8. `workbench/reliability.py`: `_life()` / `_lifetime()` misreports `"not reached"` when `damage[0] == 0`
- **Where:** `workbench/reliability.py:362-367, 463-471`
- **Bug:** `_life()` filters `points = [(t, abs(d)) for t, d in zip(times, damage) if d]`, dropping any point where `d == 0.0`. If `damage[0] == 0.0` and `abs(damage[1]) >= limit`, `points[0]` is already $\ge \text{limit}$, so `_life()` returns `None`. Then `_lifetime()` checks `elif abs(damage[0]) >= limit:` (which is `False` because `damage[0] == 0`) and falls into `else:`, falsely reporting `"|dVT| = ... is not reached in 10 years"` even though `limit` was exceeded at `times[1]`.
- **Fix:** In `_lifetime()`, check `any(abs(d) >= limit for d in damage)` (or `abs(damage[-1]) >= limit` / first index where `abs(d) >= limit`) before claiming `"not reached"`.

#### C9. `workbench/reliability.py`: HCI post-processing edge cases (`_time_of`, `_life_ratio`, `hci_result`)
- **Where:** `workbench/reliability.py:474-503, 534, 548, 562`
- **Issues:**
  1. **Unnecessary `exp`/`log` round-trip in `_time_of` $\to$ `_life_ratio`:** `_time_of()` returns `_seconds(log(t) + log(loss / x) / power)` (which returns `None` if `|ln_stress| >= 690`), and `_life_ratio()` immediately takes `log(stress)` again (`_seconds(ln_supply - log(stress))`). If `_time_of()` returns `ln_stress` directly, `ln_supply - ln_stress` stays finite even when `ln_stress < -690` or `> 690`.
  2. **`life_ratio` breaks when stress damage saturates at `HC.Max`:** Under strong stress (e.g., scaled MOSFETs like `test_processed`), early stress times can already hit `HC.Max = 1e13 cm^-2` while `_supply` is evaluated at `HC_COMPARED = 1e12 cm^-2`. Because the stress curve is clamped by `HC.Max`, `_time_of` extrapolates backwards from a clamped loss using `power`, **overestimating `t_stress`**, **underestimating `life_ratio`**, and making `life_ratio` depend on `rate=` (violating the design intent). Note: doing a single `HC.Peak = compared` damage evaluation for `_stress` as well (parallel to `_supply`), or ensuring at least one unclamped stress point, avoids `HC.Max` corruption completely.
  3. **Unguarded division by zero:** Line 534 `change = lambda k, way: 100 * (drive[k][way] / drive[0][way] - 1)` raises `ZeroDivisionError` if `drive[0][way] == 0.0` (unlike `_common`, which guards `if fresh.get(key)`).
  4. **Missed `max=` saturation warning on early stop:** Line 548 only checks `out["dNit_cm2"] > 0.999 * most_cm2` inside `if last := _after_ten_years(rows):`. If `10 years` failed to converge after earlier times already hit `HC.Max`, no warning is emitted.
  5. **`OverflowError` in `lifetime_s`:** Line 562 computes `(limit_pct / measured_pct) ** (1 / power) * life_ratio` in linear float space instead of `_seconds(log(measured_s) + log(limit_pct / measured_pct) / power + log(life_ratio))`.

#### C10. `trap_levels.h`: Steady-state `0/0` or `inf/inf` NaN risk for single-carrier traps at low $T$ or wide bandgap
- **Where:** `Genius-TCAD-Open/include/material/trap_levels.h:117-120, 297`
- **Bug:** Both `_calculate()` and `settle()` compute:
  ```cpp
  (t->N*(rn.capture + rp.emission) ...) / (rn.capture + rn.emission + rp.capture + rp.emission + _time[0])
  ```
  Because `TrapCard` and `calibrate()` explicitly allow one cross section to be `0` (`sigma_n = 0` or `sigma_p = 0`), if at any node (in steady state, `_time[0] == 0`) the active carrier density is `<= 0` (clamped to `0` by `_positive()`) **and** `ni * exp(±E_t / (kT))` underflows to `0` (possible in wide-bandgap Diamond/4H-SiC or cryogenic Si), the denominator is `0.0` and occupancy becomes `NaN`. Conversely, at cryogenic $T$ with large $|E_t|/(kT) > 709$, `exp(|E_t|/kT)` overflows to `+inf` giving `inf/inf = NaN`.
- **Fix:** Guard `const S denom = rn.capture + rn.emission + rp.capture + rp.emission + _time[0];` against `denom == 0` (preserve previous/neutral occupancy) and clamp the exponent `E_t/(kb*Tl)` (or factor `ni*exp(...)` in log space before calling `exp`).

#### C11. `workbench/reliability.py`: Empty `.dat` files in `hysteresis_result` / `tddb_result` and `log(1 - p)` precision
- **Where:** `workbench/reliability.py:183-187, 619, 623-625`
- **Bugs:**
  1. `electrical.collect_measurements()` checks `is_file()` but not whether a `.dat` table has any data rows. If Genius aborts after writing a header-only `.dat` file, `volts.min()` (line 186) raises `ValueError` and `collect_measurements()` collapses the entire measurement to `{"status": "unavailable"}` instead of `"stopped_early"`. Wrapping `_table()` in `try/except ValueError` (as `_aged()` already does on line 384) fixes this cleanly.
  2. Line 619 computes `log(-log(1 - measurement["ppm"] * 1e-6)) / slope`. For very small `ppm` (e.g., `< 1e-9`), `1 - ppm * 1e-6` loses float64 precision; `log(-log1p(-measurement["ppm"] * 1e-6)) / slope` is exact.

#### C12. Minor `AGING`, hook, and solver hygiene issues
- **Pure fixed-charge `AGING` enables `Trap=true` overhead (`aging.cc:198-204, 219`):** Even when `law.Nit == 0 && law.hot == 0 && law.hot_peak == 0` (e.g., `test bti ... nit=0`), `aging_damage()` creates 12 zero-density interface trap levels and sets `semi->advanced_model().Trap = true`, forcing every bulk and interface node in `DDM1_Function_fast` / `DDM1_Jacobian_fast` to execute `mt->mapping()` and `mt->trap->Calculate()`.
- **Missing validation in `control.cc:1349-1354`:** `Nf.Power`, `Nit.Power`, and `Nit.Tox` are not checked for negativity or finiteness, and specifying both `HC.Rate > 0` and `HC.Peak > 0` silently ignores `HC.Rate`.
- **3D `report()` units (`aging.cc:278`):** `a.area/um` divides a 3D surface area ($\mu\text{m}^2$) by $\mu\text{m}$ under the header `"Length [um]"` and omits `z [um]`.
- **Hardcoded `scattering()` reach (`aging.cc:230`):** `const double reach = 60*nm;` ignores any user-calibrated `LCOUL` in `Si_mob_IALM.cc` (default `3 nm`, where `40*LCOUL = 120 nm`).
- **`surface_recombination_hook.cc:208`:** Calls `trap->Calculate(false, ...)` inside the post-update hook after `Update_Solution()` has already shifted `last[0..2]`, so transient trap capture currents logged by that hook use shifted time history.
- **`dg_semiconductor.cc:1521-1522`:** Dead unused `AutoDScalar EcEi, EiEv` statements inside the `Trap` Jacobian block.

---

## 3. Physics Findings

### P1. Trap Statistics, Kinetics, and Energetics (`trap_levels.h`, `contact_export.py`)
- **What is physically exact:**
  - Single-level SRH capture/emission ODE $\frac{dn_t}{dt} = c_n n(N-n_t) - e_n n_t - c_p p n_t + e_p(N-n_t)$ integrated with the exact same BDF1/BDF2 operator as the carrier continuity equations guarantees discrete charge conservation ($\sum I_{\text{terminal}} = 0$ to $\sim 10^{-8}$).
  - Effective intrinsic density `nie(p, n, T)` (with BGN) is used consistently in `Calculate()`, `Update()`, and `settle()`.
  - `TrapHeat` energy exchange ($1.5 k_B T_n + (E_c - E_i) - E_t$ for electron capture; $1.5 k_B T_p + (E_i - E_v) + E_t$ for hole capture) sums to $E_g + 1.5 k_B (T_n + T_p)$ per full recombination cycle ($R_n = R_p$), satisfying total energy conservation in steady state.
- **Physical gaps & approximations:**
  1. **Detailed balance broken for $g_n g_p \neq 1$:** See C2 above.
  2. **Single universal thermal velocity $v_{\text{th}} = 10^7\sqrt{T/300}\,\text{cm/s}$** (`trap_levels.h:86`): Used for both electrons and holes across all six semiconductors (`Si`, `Ge`, `GaAs`, `AlGaAs`, `Diamond`, `PolySi`). At 300 K in silicon, true thermal velocities are $v_{\text{th},n} \approx 2.0\text{–}2.3\times 10^7\,\text{cm/s}$ and $v_{\text{th},p} \approx 1.6\text{–}1.7\times 10^7\,\text{cm/s}$; in GaAs electrons, $v_{\text{th},n} \approx 4.4\times 10^7\,\text{cm/s}$. While documented for Si (`docs/device-simulation.md`), cross sections taken from literature without rescaling will have time constants off by $1.6\text{–}4.4\times$.
  3. **Hardcoded 300 K Si bandgap (`GAP = 1.12 eV`, `±0.56 eV`):**
     - `aging.cc:32`, `contact_export.py:118-123` (`TrapCard.levels()`), and `contact_export.py:422` (`dit=`) hardcode $E_g/2 = 0.56\,\text{eV}$.
     - At elevated temperature (e.g., `temps=400` in `test hysteresis` or `test bti`), $E_g(400\,\text{K}) \approx 1.095\,\text{eV}$ ($E_g/2 \approx 0.547\,\text{eV}$). For a narrow exponential band tail (`width = 0.005–0.02 eV`), the top levels sit at $E_t = +0.558\,\text{eV} > E_c - E_i$, **inside the conduction/valence band**.
     - Even at 300 K, $E_c - E_i = E_g/2 + \frac{1}{2}k_B T \ln(N_c/N_v) \approx 0.573\,\text{eV}$ and $E_i - E_v \approx 0.547\,\text{eV}$ (13 meV asymmetry ignored by `±0.56`).
     - In `aging.cc`, `GAP = 1.12` is also applied unconditionally to any semiconductor material (e.g., Ge with $E_g = 0.66\,\text{eV}$ would get aged traps outside its bandgap).
  4. **No border traps (oxide tunneling traps) or TAT coupling:**
     - Real MOSFET hysteresis in high-$\kappa$ and thin-oxide devices is often dominated by **oxide border traps** communicating via elastic/inelastic tunneling ($\tau(x) \propto e^{2\kappa x}$, spanning many decades of frequency). `TrapLevels` models only interface traps with direct thermal capture/emission; slow hysteresis can only be mimicked by giving interface traps artificially tiny cross sections (e.g., `sigma=1e-20 cm^2`).
     - Explicit `TrapLevels` traps do not couple to `tat=hurkx` or `tat=nonlocal` (which use independent midgap SRH parameters).

### P2. Gate Oxide Field Extraction (`aging.cc`, `boundary_nearest_point.cc`, `gate_current.cc`)
- **Chord approximation vs. local normal insulator field:**
  `aging.cc` computes $E_{\text{ox}} = (V_{\text{gate}} - \psi_{\text{Si}})/t$ via `_gate_flow()` instead of extracting the normal component of the solved insulator electric field $-\nabla\psi_{\text{ins}}\cdot\hat{\mathbf{n}}$ from the insulator element adjacent to each interface node. This creates four physical limitations:
  1. **Unnecessarily blocks high-$\kappa$ stacks (`SiO2`/`HfO2`):** Poisson already solves $\psi$ continuously through the `SiO2` and `HfO2` regions with Gauss's law enforced at their interface, so $-\nabla\psi_{\text{SiO2}}\cdot\hat{\mathbf{n}}$ gives the **exact** interfacial `SiO2` electric field needed for NBTI and interfacial-layer TDDB, even when the gate lies behind `HfO2`.
  2. **Inflates TDDB gate area and applies spurious diagonal fields under thin-oxide spacers:** `_gate_target` keeps every node within `tunneling_reach() = 30 nm` of the gate. For a 5 nm oxide MOSFET, silicon nodes up to $\sim 29.5\,\text{nm}$ outside the gate edge (under the spacer) receive a nonzero diagonal chord field $(V_g - \psi)/\sqrt{t_{\text{ox}}^2 + \Delta x^2}$. `tddb_result` sums `Length [um]` over all nodes with `field > 0` to compute the gate area `own`, inflating the apparent transistor gate area by up to **+60%** on a $0.1\,\mu\text{m}$ gate (though high-field nodes still dominate the Weibull sum when `area=` is not given, scaling `areas * (area_cm2 / own)` dilutes the active channel area!).
  3. **Distance cutoffs (`200 nm` in 2D, `30 nm` in 3D, `1.5 * nearest`):** Blocks HV/power MOS oxides $> 200\,\text{nm}$ (2D) or $> 30\,\text{nm}$ (3D), and `1.5 * nearest` drops the thicker oxide in dual-oxide devices.
  4. **Ignores bulk oxide charge:** If fixed/trapped bulk charge exists inside the oxide (e.g., after irradiation/TID), the chord average $(V_g - \psi_{\text{Si}})/t$ differs from the actual Si/SiO$_2$ interface field.

### P3. Negative Bias Temperature Instability (`test bti` / `aging.cc`)
- **Model form:**
  $$\Delta N_f = N_{f,0} E^{p} t^{n_f} e^{-E_{a,f}/kT}, \qquad \Delta N_{it} = N_{it,0} E^{p} t^{n_{it}} e^{-E_{a,it}/kT} \left(\frac{1\,\text{nm}}{t_{\text{ox}}}\right)$$
- **Physics assessment:**
  1. **Hardcoded $1/t_{\text{ox}}$ scaling (`Nit.Tox = 1`) not exposed on `test bti`:** The default prefactors were fitted to $2.2\text{–}2.7\,\text{nm}$ oxides. Extrapolating `Nit.Tox = 1` to thicker oxides (e.g., 10 nm in `test_processed` or 50–70 nm in older CMOS/TFT decks) suppresses $\Delta N_{it}$ by $4\text{–}25\times$ relative to $\Delta N_f$, even though reaction-diffusion NBTI in thick oxides ($t_{\text{ox}} > 4\,\text{nm}$) is governed by H/H$_2$ diffusion and does not scale as $1/t_{\text{ox}}$ at fixed $E_{\text{ox}}$. Furthermore, `bti_cards` forces `Nf.Power == Nit.Power` (`field.power=`) even though `AGING` supports them separately.
  2. **No PBTI support:** `aging.cc:205` hardcodes `E = -a.E/(1e6*V/cm); if (E > 0 ...)`, making it impossible to model positive-bias stress (essential for high-$\kappa$/metal-gate NMOS) even with custom `AGING` parameters.
  3. **No stress self-limiting feedback or recovery:** The oxide field $E_{\text{ox}}$ is frozen at the fresh stress point. At large $\Delta V_T$ (e.g., $> 100\,\text{mV}$ in thin oxides), generated positive charge reduces $E_{\text{ox}}$ during stress, causing the fresh-field model to slightly overestimate late-time shifts. Fast recovery (microseconds to seconds after stress removal) is also absent, so predictions correspond to the quasi-permanent / slow-measurement component.
  4. **Process sensitivity:** As documented in `traps_reliability_20261231.md`, published oxides vary by $1.8\times$ RMS (up to $3.8\times$) across fabs due to nitridation/hydrogen content; process-specific calibration via the exposed keys is necessary for quantitative predictions.

### P4. Hot-Carrier Degradation (`test hci` / `aging.cc`)
- **Model form:**
  $$K(x_i) = \sum_e \sum_{c\in\{n,p\}} |J_{c,e}| A_e \exp\!\left(-\frac{\phi_{\text{it}}}{\lambda_c F_{c,e}}\right) \frac{\exp(-d(x_i, c_e)/r)}{r}, \qquad \Delta N_{it}(x_i, t) = \min\!\left(N_{\max},\; C_{\text{HC}} [K(x_i) t]^n\right)$$
- **Physics assessment:**
  1. **Local DD field vs. nonlocal carrier energy:** `F_c = |\nabla E_{F,c}|/q` assumes the carrier energy distribution equilibrates instantaneously to the local driving field. In steeper junctions / thinner oxides (e.g., the 8 nm Technology II blind device), the drain field peak is narrower than the energy relaxation length ($\lambda_E \sim 50\text{–}80\,\text{nm}$), so local-field lucky-electron models **over-predict** carrier heating ($1.8\text{–}3.4\times$ too high on 8 nm). Even when `EBML3` is run, `aging.cc` ignores `d->Tn()` and `d->Tp()`.
  2. **Effective mean free path compensates for shallow $V_D$ slope:** Because the simulated drain field grows more slowly with $V_D$ than in the measured 0.7 µm LDD NMOS, fitting pushed `HC.LambdaN` down to `4.6 nm` (below the physical surface impact-ionization value `6.8 nm`). Even at `4.6 nm`, 5.5 $\to$ 7.5 V loss grows $2.7\times$ vs. $3.6\times$ measured ($\sim 4\times$ underestimate of `life_ratio`), and the shorter $\lambda$ worsens blind under-prediction on the 17.5 nm SFU device ($0.3\text{–}0.5\times$ measured).
  3. **No transverse / oxide electric field factor:** The arrival kernel $\exp(-d/r)/r$ is purely geometric and omits both image-force / oxide-field barrier modulation and vertical electric field repulsion/attraction near the Si/SiO$_2$ interface. This explains why the 8 nm blind error drifts systematically with $V_G$ ($1.8\times$ at $V_G = 1.5\,\text{V}$ to $3.4\times$ at $V_G = 3\,\text{V}$).
  4. **Forced $(K t)^n$ coupling with $n = 0.22$:** Tying flux scaling to the same low time exponent ($n = 0.22$, largely an LDD series-resistance saturation effect) compresses $V_D$ sensitivity into $K^{0.22}$ and under-predicts technologies whose degradation follows $t^{0.4\text{–}0.5}$.
  5. **Sub-3.7 V regime & no temperature dependence:** Single-particle lucky electrons with $\phi_{\text{it}} = 3.7\,\text{eV}$ cannot capture electron–electron scattering (EES) or multi-vibrational excitation (MVE) at modern supplies $V_{DD} < 3.7\,\text{V}$ (optimistic `life_ratio`, properly warned). `test hci` also omits `temps=`, ignoring $\lambda(T)$ phonon scattering (negative $T$-dependence at high $V_D$) and thermal-tail enhancement (positive $T$-dependence at low $V_D$).
  6. **PMOS physics mismatch:** In a PMOS with impact ionization, secondary electrons have a $1.65\times$ longer mean free path (`4.6 nm` vs. `2.78 nm` for holes), so `exp(-3.7/(lambda*F))` can be $10^2\text{–}10^4\times$ larger for secondary electrons than for primary channel holes. In real PMOS devices, those secondary electrons trap **in the oxide** (HEIP: shifting $V_T$ toward 0 and *increasing* $|I_D|$), whereas `aging.cc` converts them into **interface traps** (reducing $|I_D|$). (Honestly warned in `reliability.py:559`.)
  7. **Full $|\nabla E_F|$ vs. field along $\mathbf{J}$:** In isothermal DD, $\mathbf{J}_n \parallel \nabla E_{Fn}$, so $|\nabla E_{Fn}|$ equals the component along current. Under `DDML2`/`EBM3` ($\nabla T$ thermal diffusion) or `DG` (quantum potential gradients), $\mathbf{J}$ and $\nabla E_F$ are no longer collinear, and `|grad(qF)|` can heat carriers in regions where they are not accelerating along $\mathbf{J}$.

### P5. Aged-Trap Mobility Scattering (`Si_mob_IALM.cc` + `aging.cc::scattering`)
- **What improved in `eb5b8f65`:** Fixed oxide charge `a.Nf` is now included (`a.Nit + a.Nf / 0.44`), and `ACC.COUL` no longer suppresses aged-trap scattering in n-type LDD extensions.
- **Remaining physical issues:**
  1. **`AGED.P = 0.04` is uncalibrated and implicitly $\sim 1.9\times$ stronger than electrons:** In `Si_mob_IALM.cc`, `D1N_COUL = 2.0e14/(V*s)` while `D1P_COUL = 1.07e14/(V*s)`. Setting `AGED.P = AGED.N = 0.04` therefore makes hole inverse-mobility degradation per trap $2.0 / 1.07 \approx 1.87\times$ larger than for electrons without any PMOS mobility calibration data.
  2. **Scale discrepancy between `NINT` and aged fixed charge:** Because `D1N_COUL = 2.0e14/(V*s)` in IALM is $\sim 10\times$ stiffer than physical single-charge Coulomb scattering at the interface, fresh `NINT` enters with weight `1.0`, whereas aged fixed charge `a.Nf` enters with effective weight `AGED_N / 0.44 = 0.091`—an $11\times$ difference per $\text{cm}^{-2}$ of fixed charge. While `0.091` matches Matsuoka's measured $\Delta(1/\mu)$ per charged trap, users should not confuse IALM's empirical `NINT` parameter with a physical 1:1 charge density.
  3. **Bias-independent occupancy proxy (`0.44`):** Using static `a.Nit + a.Nf / 0.44` ignores actual local trap charge $|Q_{it}|/e$, slightly overestimating trap Coulomb scattering in depletion/subthreshold (where interface traps are mostly neutral) and tying `AGED.N = 0.04` to the specific 12-level uniform distribution.
  4. **Scope:** Only `Si_mob_IALM.cc` reads `ReadAgedTraps()`. Other silicon mobility models (`Lucent`, `Lombardi`, `Philips`, `Default`) and non-silicon materials exhibit zero mobility loss from aging, and user `dit=` / `trap type=interface` cards do not scatter.

### P6. Time-Dependent Dielectric Breakdown (`test tddb`)
- **What is solid:** The Weibull weakest-link spatial integration over non-uniform oxide fields and areas (`ln_device_life`), conversion from $t_{50}$ to $t_{63}$ via $\ln\ln 2$, and ppm quantile scaling are mathematically exact and overflow/underflow-safe in log space.
- **Physical nuances:**
  1. **Linearized $1/E$ temperature factor (`reliability.py:76`):**
     $$\ln t_{50} = a + \frac{G}{E}\left[1 + \frac{\delta}{k_B}\left(\frac{1}{T} - \frac{1}{300\,\text{K}}\right)\right]$$
     With default $\delta = 0.0237\,\text{eV}$, the linear term reaches $-0.51$ at $400\,^\circ\text{C}$ (far beyond a small linear perturbation, contributing to the $1/E$ model's worse fit/blind scatter of $2.16\times$ / $9.7\times$ vs. $1.76\times$ / $3.0\times$ for the $E$ model). Worse, if a user supplies a custom `law.1e` with $\delta > 300 k_B \approx 0.02585\,\text{eV}$, the bracket turns **negative** at high $T$, unphysically predicting that lifetime *increases* with electric field. (The physical Chen–Hu form uses an Arrhenius factor $\exp[\frac{\delta}{k_B}(1/T - 1/T_0)]$ or $G_0 + \Delta H / (k_B T)$ which stays strictly positive.)
  2. **Convexity bias in `V10y_1E_V` interpolation (`reliability.py:642`):** Linearly interpolating $V_G$ vs. $\ln t$ is accurate for the $E$ model ($\ln t \propto -V_G$), but for the $1/E$ model ($\ln t \propto 1/V_G$) it systematically overestimates $V_{10\text{y}}$ on coarse voltage grids (e.g., 3 V steps); interpolating $1/V_G$ vs. $\ln t$ removes this bias.
  3. **Oxide area inflation on thin oxides:** See P2 (#2).
  4. **Thickness limit ($t_{\text{ox}} < 5\,\text{nm}$):** Correctly warns that field-driven $E$ and $1/E$ models break down below $\sim 5\,\text{nm}$ (where breakdown becomes voltage-driven / power-law $t_{\text{BD}} \propto V_G^{-n}$ with soft-breakdown percolation).

---

## 4. Verification Against Prior Review (`2027-01-01`)

| Prior Review Item (`traps_reliability_mobility_review_20270101.md`) | Status at `eb5b8f65` | Remaining Gap |
|---|---|---|
| #1 Single `HC.Lambda` for e/h | **Fixed** (`HC.LambdaN`, `HC.LambdaP`, separate loops) | PMOS secondary-electron oxide trapping still unmodeled (physics) |
| #2 Unguarded `NaN`/`inf` from `qFn`/`qFp` | **Fixed** (`std::isfinite`, `d->n() > 0`, `std::max(..., 1e-300)`) | `ddm2`/`ebm3` still compute `qFn`/`qFp` before updating `Nc`/`Nv` (C6) |
| #3 Fixed `vgs.stress` at supply | **Fixed** (`vgs.supply=` added, `supply > high` rejected) | None |
| #4 Global-peak `life_ratio` in LDD | **Fixed** (damage-matched `HC.Peak` at supply) | Breaks if stress hits `HC.Max`; `_time_of` `exp`/`log` round-trip (C9) |
| #5 `hysteresis`/`tddb` early stop & curve alignment | **Fixed** (`rate`/`level` stored in `curves`, `stopped_early` tested) | Empty 0-row `.dat` file still unhandled (C11) |
| #6 TDDB `exp(600)` clamp / underflow crash | **Fixed** (log-space `ln_median_life`/`ln_device_life`) | Linearized $1/E$ $T$-factor & linear-$V$ interpolation (P6) |
| #7 `ddmac_boundary_is_interface` `TrapHeat(true)` | **Fixed** (`TrapHeat(false)`, `0.5*kb*T*log(Nc/Nv)`) | Dynamic trap lag still missing in AC thermal/EBM rows (C7) |
| #8 `TrapCard` accepts `sigma=0` | **Fixed** (`not any(self.sigmas())` rejected) | Single-carrier `0/0` NaN edge case at low $T$/wide-gap (C10) |
| #9 `bti_result` `abs(E_ox).max()` | **Fixed** (`(-E_ox).max()`) | None |
| #10 30 nm cap & same-material spacer | **Partially fixed** (200 nm in 2D, all interfaces age, high-$\kappa$ check) | `covered` check flaws & `gate_current.cc` ignores `covered` (C4); 30 nm in 3D; chord field vs. $-\nabla\psi\cdot\hat{\mathbf{n}}$ (P2) |
| #11 Missing calibration keys on `bti`/`hci`/`tddb` | **Mostly fixed** (keys exposed) | `Nit.Tox` & separate `Nf.Power`/`Nit.Power` still missing on `test bti` (P3) |
| #12 Mobility scattering (`a.Nf`, `ACC.COUL`, `AGED.P`) | **Partially fixed** (`a.Nf/0.44` added, `ACC.COUL` decoupled) | `AGED.P` uncalibrated & $1.9\times$ stiffer than `AGED.N`; IALM-only (P5) |
| #13 HCI physics gaps ($V_D$ slope, 8 nm blind) | **Partially mitigated** (refitted $\lambda = 4.6\,\text{nm}$, $r = 9\,\text{nm}$) | Still local DD, no $E_\perp$ barrier, no `EBML3` $T_n$, no oxide trapping (P4) |
| #15 Silent zero HCI in 3D | **Fixed** (warning in `aging_stress`, error in `aging_damage`) | `report()` prints wrong area units in 3D (C12) |
| #16 `trap_levels.h` transient safety | **Fixed** (`_positive()`, `settle()`, split `_electrons`/`_holes`) | **New bugs found:** `g_n`/`g_p` detailed balance (C2), `PMI` duplication (C3), `0/0` NaN (C10), `ebm3` interface bugs (C1, C5) |
| #17–#22 Validation, `TRAP_FORM`, tests, docs | **Fixed** (`sigman`/`sigmap`, SUPREM tests, PMOS hyst, docs updated) | `ebm3` interface-trap Jacobian test still missing |

---

## 5. Prioritized Fix List

### Immediate (Correctness — P0/P1)
1. **Fix `ebm3_boundary_is_interface.cc:236, 492, 510` (C1)** and **`ebm3_semiconductor_jacob.cc:903` (C5)**, and add an EBML3 interface-trap Jacobian finite-difference test (including symmetric midgap traps) to `suprem4/tests/test_genius_traps_reliability.py`.
2. **Fix degeneracy detailed balance in `trap_levels.h:97, 107` (C2)** so $n_1 p_1 = n_i^2$ holds for any valid degeneracy setting, and guard `denom == 0` / `exp` overflow (C10).
3. **Prevent trap duplication on print-only or invalid `PMI Type=Trap` cards (C3)** in `trap_levels.h`.
4. **Fix `ddm2` `TrapHeat` (`mt->band->Eg(T)`) and `ddm2`/`ebm3` `Nc`/`Nv` + strain ordering before `qFn`/`qFp` (C6)**.
5. **Check `GateTarget::covered` in `gate_current.cc`, fix `f.gate` for line `GateContact`s, and replace global `covered > open` voting with per-node check (C4)**.
6. **Add thermal/energy-balance dynamic trap terms to `DDMAC::add_trap_response()` (C7)**.

### Short-Term (Reliability Robustness — P2)
7. **Fix `workbench/reliability.py` edge cases (C8, C9, C11):**
   - Fix `_lifetime()` when `damage[0] == 0`.
   - Keep `_time_of()` and `lifetime_s` in log space (remove `_seconds` $\to$ `log` round-trip).
   - Compute `life_ratio` using matched `HC.Peak` on both `_supply` and `_stress` (or check against `HC.Max` saturation).
   - Guard `drive[0][way] == 0`, emit `max=` warning on partial runs, guard empty `.dat` files in `hysteresis_result`/`tddb_result`, use `log1p`, and interpolate `V10y_1E_V` in $1/V_G$.
8. **Expose `nit.tox=` on `test bti` (P3)** and guard `aging_damage` from setting `Trap=true` when `Nit == 0 && hot == 0` (C12).

### Longer-Term (Physics Upgrades)
9. **Extract local normal oxide field $-\nabla\psi_{\text{ins}}\cdot\hat{\mathbf{n}}$ from adjacent insulator elements (P2):** Enables accurate BTI/TDDB on high-$\kappa$ (`SiO2`/`HfO2`) stacks, eliminates spacer area inflation in TDDB, and lifts the 200 nm (2D) / 30 nm (3D) oxide-thickness caps.
10. **Calibrate `AGED.P` against PMOS mobility degradation data (P5)** and consider coupling aged scattering to actual local $|Q_f + Q_{it}|/e$.
11. **Upgrade HCI physics for cross-technology scaling (P4):** Support `EBML3` carrier temperature $T_n$/$T_p$ (or nonlocal energy relaxation) and transverse oxide-field barrier modulation in `aging.cc`, decouple $K$ exponent from $t$ exponent, and add PBTI support (`E_ox > 0`) for high-$\kappa$ NMOS.
