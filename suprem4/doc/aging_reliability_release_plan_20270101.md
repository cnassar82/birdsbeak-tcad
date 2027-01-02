# Aging & Reliability Review and `v0.7.0` Release Plan (2027-01-01)

**Base commit reviewed:** `8eadb9f9` on branch `genius-trap-mobility` (15 commits ahead of `main` / `v0.6.0`).  
**Scope decisions:** Skip 3D test runs; skip `rit_advcmos100`; defer HCI physics upgrades ($V_G$ drift, dynamic multi-step HCI, `AGED.P`) to `v0.8`; rerun the supported example flows (`ucbcmos161_1d`, `rit_pmos150`, `ucbcmos161`, `rit_subcmos2014`) and refresh their shipped HTML reports for `v0.7.0`; commit the two `2027-01-01` audit/review docs under `suprem4/doc/` and leave `process_flows/` untracked.

---

## 1. Code & Physics Review Summary (`8eadb9f9`)

### Verified Solid
- All P0/P1 items from `suprem4/doc/aging_traps_reliability_audit_20270101.md` landed cleanly: `EBML3` interface-trap residual/Jacobian swaps and `EB.Level=Te` crash are fixed (finite-difference error $\le 2.5\times 10^{-5}$), `TrapLevels` enforces $n_1 p_1 = n_i^2$ with single degeneracy `g`, second/print-only `PMI Type=Trap` cards no longer double aged traps, `DDM2`/`EBM3` evaluate `Eg(T)`/`Nc(T)`/`Nv(T)` locally with strain in `qFn`/`qFp`, `DDMAC` includes thermal/carrier-temperature trap lag, and `boundary_mos_channel_elem.cc` fixes multi-rank MPI surface-scattering loss.
- Fast DDML1 assembly (`GENIUS_ASSEMBLY=check`) matches legacy assembly to $\sim 10^{-13}$ (Jacobian) / $\sim 10^{-17}$ (residual) on an aged MOSFET with fixed charge, interface traps, and IALM scattering.
- `heating_field()` short-characteristics algebra (`dG/ds = (F - G)/relax`) has exact signs for both electrons (`+qFn`) and holes (`-qFp`) and converges in 1 sweep on structured `S_Tri3` meshes (`measured_nmos`).

### Bugs Found at `8eadb9f9` (All Applied in Working Tree, Uncommitted)

| Priority | File | Issue & Fix |
|---|---|---|
| **P0** | `Genius-TCAD-Open/src/solver/ddm_common/aging.cc` | **Triple-point permittivity & sidewall-area bug in `_insulator_field()` / `aging_stress()`:** Where $\text{SiO}_2$ ($\varepsilon = 3.9$) meets a $\text{Si}_3\text{N}_4$ spacer ($\varepsilon = 7.5$) on silicon, `_insulator_field()` summed displacement flux over both insulators but divided by `own->eps() * total_area`, and `g->second.second` included the vertical $\text{SiO}_2$/$\text{Si}_3\text{N}_4$ sidewall (`+1.25 nm` per corner). On a symmetric 5 nm NMOS with nitride spacers, this caused a **$1.923\times$ left/right corner asymmetry** (`6.315` vs. `3.284 MV/cm` at $-4\,\text{V}$) and cut `test tddb` `t63_E` by **27.5×** (`1.03e7 s` vs. `2.83e8 s`). **Fix:** Weight the denominator by $\sum_m \varepsilon_m A_m$ using `FVM_Node::boundary_face_area()` (`interface_area()` helper, excluding vertical sidewalls) and sum `a.area` over all `InsulatorRegion` ghost nodes via `interface_area()`. Verified: corner fields match to 5 digits (`-4.3503` vs. `-4.3503 MV/cm`), total interface length matches pure $\text{SiO}_2$ to $<10^{-4}$, and `test tddb` `t63_E` matches pure $\text{SiO}_2$ within `0.03%` (`2.835e8` vs. `2.834e8 s`). |
| **P0** | `workbench/fab_results.py`, `suprem_viewer/suprem_viewer.py` | **Phantom `BVDSS` column in Wafer Fab Results:** `failure()` returns `str(result["note"])` for every test kind, and `table()` appended `("BVDSS_V", "BVDSS", "V", None)` whenever `missing` was non-empty — injecting a bogus empty `BVDSS (V)` column for nearly every `test hci`, thick-oxide `test bti`, or `stopped_early` run. **Fix:** Only append `BVDSS_V` for `BVDSS` tests missing `BVDSS_V`; attach `note` to the test's first metric column (or a `<kind>:status` column if no metrics exist). Added `dIdsat_pct`, `dIdsat_rev_pct`, `dNf_cm2`, `dNit_cm2`, `E_ox_MV_cm`, `V10y_1E_V` to `ELECTRICAL` and viewer summaries. |
| **P1** | `workbench/reliability.py` | **BTI `nit.tox` & partial-run / overflow guards:** (1) Positive bias stress (`stress > 0`) silently defaulted `nit.tox` to `1` while suppressing the `1/thickness` warning; now defaults `nit_tox` to `0` for `stress > 0`. (2) `nit=0` on thick oxide emitted a spurious `1/thickness` interface-trap warning; now tracks `has_nit = nit > 0`. (3) `hci_result` computed `full` (`HC.Max` saturation) over `rows` while `_ln_life_ratio()` iterated `drive`; now computes `full` over `drive`. (4) `hci_result` silently dropped `lifetime_s` on `exp(690)` overflow; now emits an explanatory note. (5) Guarded `_stress.dat` / `damage.dat` reads with `_rows()` so truncated files report `stopped_early` instead of crashing to `unavailable`. |
| **P1** | `Genius-TCAD-Open/src/solver/ddm_common/aging.cc` | **Hardening:** Replaced fixed 4 sweeps in `heating_field()` with a convergence check (`change <= 1e-6 * largest`, max 20 sweeps) plus `length > 0` and `std::isfinite` guards; called `semi->material()->mapping()` before `band->Eg()` in `aging_damage()`. |
| **P1** | `.github/workflows/ci.yml` | **CI skipped `test_viewer_web.py`:** Installed `pytest` for `gui|process3d` (was `process3d` only) so `run_all.sh --part gui` actually runs `test_viewer_web.py` in CI. |
| **P1** | `docs/device-simulation.md`, `docs/troubleshooting.md`, `suprem4/doc/traps_reliability_20261231.md`, `suprem4/doc/device_sim_remaining_work_20261231.md` | Updated stale device-file summary (added `trap`, `temp`/`self_heating`/`rth`, and all 9 newer `test` kinds), updated `v0.6` headings to `v0.7` in troubleshooting, and documented the triple-point and PBTI fixes. |
| **Tests** | `suprem4/tests/test_genius_traps_reliability.py`, `suprem4/tests/test_fab.py` | Added regression assertions for symmetric nitride-spacer corner `E_ox` & length conservation, PBTI default `nit.tox=0`, thick-oxide `nit=0` no-spurious-warning, `hci` `lifetime_s` overflow, empty `_stress.dat`, and `fab_results.table()` non-BVDSS notes. |

### Already Passed Locally After the Fixes
- Genius incremental rebuild (`cd Genius-TCAD-Open && python3 ./waf build install -j4`)
- `test_genius_traps_reliability.py high_k aging_card` (plus `test_cards` and `test_reports`)
- `./tests/run_all.sh --quick --part gui --part suprem --part mesh --part fab --part decks` (using the `birdsbeak` venv Python with `gdstk`)
- `mkdocs build --strict`

---

## 2. Step-by-Step Instructions to Finish and Release `v0.7.0`

### Step 1 — Run the Remaining 2D Genius Verification Tests
Run the full 2D Genius test suite (excluding 3D tests):

```bash
# Full traps & reliability suite (all 16 cases, ~8–10 min)
python3 suprem4/tests/test_genius_traps_reliability.py

# Other Genius 2D regressions touched by v0.7 work
python3 suprem4/tests/test_genius_assembly.py
python3 suprem4/tests/test_genius_ac_mosfet.py
python3 suprem4/tests/test_genius_gate_current.py
python3 suprem4/tests/test_genius_quantum.py
python3 suprem4/tests/test_genius_quantum_mos.py
python3 suprem4/tests/test_genius_breakdown.py
python3 suprem4/tests/test_genius_leakage.py
python3 suprem4/tests/test_genius_nonlocal_tunneling.py
python3 suprem4/tests/test_genius_thermal_transient.py
python3 suprem4/tests/test_genius_surface_distance.py
python3 suprem4/tests/test_genius_stress.py
python3 suprem4/tests/test_genius_silicides.py
```

*Note:* If `part genius` in `.github/workflows/ci.yml` takes longer than ~30 minutes sequentially on a 4-core GitHub runner, consider splitting `genius` into two matrix parts in `tests/run_all.sh` and `.github/workflows/ci.yml`.

### Step 2 — Commit the P0/P1 Fixes and Review Docs
Review `git diff`, then commit the 11 modified files together with the two `2027-01-01` audit/review docs (leaving `process_flows/` and other unrelated untracked files untouched):

```bash
git status
git add \
  .github/workflows/ci.yml \
  Genius-TCAD-Open/src/solver/ddm_common/aging.cc \
  workbench/fab_results.py \
  workbench/reliability.py \
  suprem_viewer/suprem_viewer.py \
  suprem4/tests/test_fab.py \
  suprem4/tests/test_genius_traps_reliability.py \
  docs/device-simulation.md \
  docs/troubleshooting.md \
  suprem4/doc/traps_reliability_20261231.md \
  suprem4/doc/device_sim_remaining_work_20261231.md \
  suprem4/doc/aging_traps_reliability_audit_20270101.md \
  suprem4/doc/traps_reliability_mobility_review_20270101.md \
  suprem4/doc/aging_reliability_release_plan_20270101.md
git commit -m "Ageing and reliability: triple-point field fix, Results table fix, PBTI nit.tox default, CI pytest"
```

### Step 3 — Rerun the Supported Example Flows and Refresh Shipped HTML Reports
Run the four supported flows in `decks/examples.json` using the freshly built `suprem4/bin/suprem4` and `Genius-TCAD-Open/build/install/bin/genius.LINUX` (default devices; skip `rit_advcmos100` and all 3D flows):

| Example | Devices | Shipped HTML Report |
|---|---|---|
| `ucbcmos161_1d` | `nmos_cap`, `pmos_channel`, `nmos_sd`, `pmos_sd` | *(none shipped — run to verify 0 errors)* |
| `rit_pmos150` | `pmos_l20` | `docs/examples/rit_pmos150.html` |
| `ucbcmos161` | `nmos_l04`, `pmos_l04`, `nmos_l1`, `pmos_l1`, `nmos_l2`, `pmos_l2`, `nmos_cap`, `nmos_sd`, `pmos_sd` | `docs/examples/ucbcmos161.html` |
| `rit_subcmos2014` | `nmos_l2`, `pmos_l2` | `docs/examples/rit_subcmos2014.html` |

You can run them either:
- **In Wafer Fab (`tcad-fab`)** after running `./install.sh` (or pointing `TCAD_SUPREM4` / `TCAD_GENIUS` at the checkout build), clicking **▶ Run wafers** then **📄 Report**, and copying each `runs/fab/report.html` into `docs/examples/<flow>.html`; **or**
- **Via GitHub Actions** (`Actions → Examples in the Wafer Fab → workflow_dispatch` with `only` empty, which automatically selects the 4 supported flows from `decks/examples.json`), downloading the `report.html` artifacts into `docs/examples/`.

After copying the refreshed HTML reports:
1. Inspect each report's scorecard and warning count (target: 0 warnings) and compare key numbers ($V_T$, $I_{\text{on}}$, $t_{\text{ox}}$, $R_s$, $C$–$V$) against `docs/validation.md` and `docs/examples.md`.
2. Update any shifted numbers or run-version notes in `docs/validation.md` and `docs/examples.md` (currently dated v0.5 / Dec 2026).

### Step 4 — Finalize `v0.7.0` Release Metadata & Docs
1. **`CHANGELOG.md`:** Promote `## [Unreleased]` to `## [0.7.0] — 2027-01-XX` (keep the prominent note that both SUPREM-IV and Genius changed, so updating requires the full `./install.sh`, not `./install.sh --update`).
2. **`docs/whats-new.md`:** Promote `## Unreleased` to `## Bird's Beak TCAD v0.7` with release date.
3. **`CITATION.cff`:** Bump `version: "0.7.0"` and `date-released: "2027-01-XX"`.
4. **`pages/index.html`:** Update the hero badge from `2026 / Bird's Beak TCAD v0.6` to `2027 / Bird's Beak TCAD v0.7`.
5. **`README.md`:** Mention the v0.7 electrical capabilities (AC/RF, self-heating, transient/SEE/optical, nonlocal tunneling, traps/hysteresis, BTI/HCI/TDDB) if desired, and update any `v0.5 run` caption if website plots are regenerated.
6. **Final doc & hygiene checks:**
   ```bash
   ./tests/run_all.sh --quick --part gui --part decks --python /path/to/venv/bin/python
   mkdocs build --strict -d /tmp/birdsbeak-mkdocs-check && rm -rf /tmp/birdsbeak-mkdocs-check
   ```

### Step 5 — Pull Request, CI Gate, Merge, and Tag `v0.7.0`
1. Push `genius-trap-mobility` and open a PR to `main` (or `release/v0.7`).
2. Wait for all `.github/workflows/ci.yml` jobs to pass green:
   - `image` (Docker build + `tcad-selftest`)
   - `checks` (`gui`, `suprem`, `mesh`, `process3d`, `fab`, `genius`, `decks`)
   - `gui-linux` and `gui-windows` (Playwright Wafer Fab end-to-end checks)
3. Also verify `.github/workflows/native-install.yml` passes on a clean install.
4. Merge to `main`, create and push annotated tag `v0.7.0`:
   ```bash
   git checkout main && git pull
   git tag -a v0.7.0 -m "Bird's Beak TCAD v0.7.0"
   git push origin v0.7.0
   ```
5. Confirm post-tag automation succeeds:
   - Docker image published: `ghcr.io/cnassar82/birdsbeak-tcad:v0.7.0` and `:latest`
   - PDF manual attached via `manual-pdf.yml`
   - Docs site updated via `pages.yml`
   - GitHub Release created with notes from `CHANGELOG.md`

---

## 3. Post-`v0.7.0` (`v0.8`) HCI & Reliability Roadmap

Deferred intentionally from `v0.7.0` (documented as known limits in `docs/validation.md`, `docs/troubleshooting.md`, and `suprem4/doc/traps_reliability_20261231.md`):

1. **HCI $V_G$ drift (`1.4–1.6×` too steep from $1 \to 3\,\text{V}$, ~1–3 days):** Decouple vertical arrival depth from lateral channel spread in `aging.cc` (currently one isotropic `HC.Reach = 9 nm`, which amplifies high-$V_G$ damage when the current path moves closer to the surface) and verify `I_sub(V_G)` roll-off at $3\,\text{V}$.
2. **Multi-step dynamic HCI for cross-technology time slopes (`17.5 nm` SFU blind `0.2–0.4×`, ~1–2 weeks):** Replace the single fresh-field `AGING Type=Stress` snapshot + empirical `n = 0.22` LDD exponent with an intrinsic $n \approx 0.5$ law stepped across log-time so accumulated traps self-limit the drain field in LDD devices while preserving $t^{0.4\text{–}0.5}$ growth on non-saturated devices.
3. **PMOS & modern-node HCI (multi-week):** Calibrate `AGED.P` against measured PMOS $\Delta(1/\mu)$ vs. $\Delta N_{it}$; add oxide electron trapping (high-$V_G$ NMOS and PMOS HEIP); add `temps=` / $\lambda(T)$ on `test hci`; investigate sub-3.7 V EES/MVE mechanisms and `EBML3` $T_n$/$T_p$ coupling.
4. **BTI / TDDB / Trap polish:** Optional BTI fast recovery and stress field self-limiting; Arrhenius temperature factor and sub-5 nm voltage power law for TDDB; per-carrier thermal velocity and $T$-dependent band-tail edges for `trap` cards.
