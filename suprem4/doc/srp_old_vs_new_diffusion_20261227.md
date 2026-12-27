# Old and new diffusion model against the UCB SRP profiles (2026-12-27)

Question: how well does `method five.stream` (after Hollauer's thesis, `hollauer_models_20261227.md`) match the measured spreading-resistance (SRP) profiles of UCB
CMOS161 and CMOS180, compared with the model the decks use (`two.dim`)? The shipped decks were not changed.

> **Later the same day:** the N+ numbers of `five.stream` in sections 1 to 5 are from before commit c155c8e and before the two corrections in section 8. The recommendation
> (keep `two.dim` in the decks) has not changed.

## 1. Answer

**No better than the old model.** In the wells both models give the same profile. With the shipped settings the new model is clearly worse for N+ (error factor 1.97 against 1.48 on
CMOS161). After refitting both models the same way they are about equal: on the fitted lot the new one is slightly ahead (1.24 against 1.31), on the blind lot the old one (1.42 against
1.52). The differences are smaller than the scatter between the two measured lots (1.43). P+ is the same in both models.

Recommendation: keep `two.dim` in the UCB decks. `five.stream` stays an experimental option.

## 2. How it was compared

- Eight columns: p-well, n-well, N+ and P+ source/drain, each for CMOS161 (`decks/ucbcmos161_1d`) and CMOS180 (`decks/ucbcmos180`, LOCOS wafers, rendered on the same column layout).
- Only the diffusion model differs. Same binary, mesh, implants and cards.
- Compared are carriers (1D Poisson solution of the active doping), because SRP measures carriers.
- "Error factor" is 10^(rms of log10(simulated/measured)): 1.00 is perfect, 1.50 means typically 50 % off. Window: wells 0.12-2.0 um (the SRP is unreliable above that),
  source/drain 0.05-0.22 um from the top of the silicide.
- **The two lots set the limit.** CMOS161 and CMOS180 have the same source/drain recipe, but their measured profiles differ by a factor of **1.43** (N+) and **1.43** (P+) from each other.
  A single-lot fit much better than that describes the scatter, not the process.
- Fits use the same three parameters, bounds and search (differential evolution, seeded with the deck's values) for both models: damage per ion (`plus.n`), and the threshold and rate of
  the dopant activation (`act.thresh`, `act.tau.0`).

## 3. Settings of the shipped decks, nothing refitted

| Error factor | CMOS161 old | CMOS161 new | CMOS180 old | CMOS180 new |
|---|---|---|---|---|
| p-well under the NMOS gate | 1.30 | 1.31 | 1.16 | 1.16 |
| n-well under the PMOS gate | 1.16 | 1.16 | 1.19 | 1.20 |
| N+ source/drain | 1.48 | 1.97 | 1.52 | 1.92 |
| P+ source/drain | 1.59 | 1.60 | 1.65 | 1.65 |

The wells are dilute. There the new equations reduce to the old ones, so they cannot tell the models apart. P+ hardly diffuses (section 5).

## 4. Each model refitted

| Error factor | Old | New | Kind |
|---|---|---|---|
| N+ CMOS161 | 1.31 | 1.24 | fitted, 3 parameters |
| N+ CMOS180 | 1.42 | 1.52 | blind |
| N+ both lots at once | 1.36 | 1.39 | fitted, 3 parameters |
| N+ both lots at once, more freedom | 1.36 (4) | 1.34 (5) | fitted; share of phosphorus diffusion carried by interstitials, new model also the P-I pair energy |
| P+ CMOS161 | 1.46 | 1.45 | fitted, 3 parameters |
| P+ CMOS180 | 1.52 | 1.49 | blind |

| Fitted to CMOS161 | `plus.n` | `act.thresh` (cm-3) | `act.tau.0` | Sheet resistance CMOS161 / 180 (ohm/sq) | Measured |
|---|---|---|---|---|---|
| N+ old | 0.074 | 1.1e18 | 2.7e-14 | 65 / 65 | 40 / 52 |
| N+ new | 0.036 | 1.3e19 | 1.2e-14 | 57 / 58 | 40 / 52 |
| P+ old | 0.004 | 6.3e18 | 3.5e-15 | 98 / 99 | 80 / 64 |
| P+ new | 0.000 | 1.7e19 | 4.0e-15 | 99 / 100 | 80 / 64 |

The sheet resistance was not fitted. **Do not use the P+ values:** they lower the profile error by switching off boron, and the sheet resistance moves from 76 to about 100 ohm/sq,
away from both measurements. The searches are not exhaustive: they had 140 to 480 runs each, not the same number for both models, and with the five best sets still spread by up to a
factor of six in the P+ threshold. A joint P+ fit was stopped.

## 5. What the profiles say

- **N+: the shapes differ.** The old model moves the phosphorus as a box, and `plus.n` shifts shoulder and tail together. The new model gives a steep shoulder and a slow tail, and
  `plus.n` moves only the tail (1e18 from 153 to 284 nm for `plus.n` 0 to 1, while 1e19 stays at 100-111 nm).
- **P+: the error is activation, not diffusion.** At 100 nm the implant puts 2.4e20 cm-3 boron, the anneal leaves 2.0-2.2e20 in both models, and the SRP sees 5.4e19 (CMOS161) and
  7.1e19 (CMOS180) carriers. Two thirds or more of the boron there is inactive. The model leaves 1.4e20 active. No diffusion model can repair this; a boron-cluster model for the peak could.
- **N+ kink at 0.08 um.** Both models have a kink there that the SRP does not show; in the new model it is a bump. It is near the edge of the layer that the implant made amorphous.
  The change of the activation at that edge is the likely cause, not tested.
- **Damage is still a fitted number.** With the full implant damage (`plus.n=1`) the N+ depth of 1e18 is 284 nm (new) and 496 nm (old), measured 183. The new model needs less of a
  correction, but it needs one.
- **The total phosphorus is not checked.** Both models leave a hump of inactive phosphorus at 80-100 nm (2.8-3.2e20). SRP cannot see it. A SIMS profile would decide between the models.
- The vacancy pair energy has almost no influence from 0.3 to 0.9 eV. At 1.2 eV the solver fails.

## 6. Bug found and fixed

`method five.stream` did not get through a wet oxidation under a closed nitride film when the mesh is fine down to 1.6 um. The oxidant under the nitride has neither source nor sink, so its matrix
is singular. UMFPACK refuses it, and the old iterative fallback does not converge for the coupled pairs. Now a tiny diagonal (1e-13 of the row's largest entry) is added and the matrix is
factored again, for `five.stream` only (`src/math/solblk.c`). That step went from never finishing to 0.2 s. The old models give the same bytes as before. New check in `tests/run_hollauer_models.py`.

## 7. Wrong turns

- The first score compared the CMOS161 p-well with UCB's TSUPREM4 curve instead of the SRP (file pattern too wide).
- **"The shipped 10 nm mesh smears the P+ tail" was wrong.** In 1D mode `etch oxide dry thick=0.232` removed nothing and gave no message, so the source/drain was implanted through
  239 nm of oxide. With the film stripped by `etch oxide all` and 7.9 nm put back, 1D and 2D agree. The silent etch in 1D is an old SUPREM fault and still open.
- `etch oxide all` in a 1D column with poly on top also takes the buried gate oxide and then crashes, with the old model too. Open.
- The solver stall looked like a wrong derivative. A numerical derivative test showed that all derivatives are right; the linear solve was not.
- **"The new model fits CMOS161 N+ better (1.34 against 1.51)" was wrong.** The old model's search had stopped too early. With the same seeded, longer search the old model reaches 1.31.
- A 2D strip with 5 nm mesh fails for the CMOS161 P+ column in a dry oxidation, with the old model ("diffusion retry budget exhausted"). Not looked into.

## 8. Physics check and corrections (2026-12-27, later)

Commit c155c8e corrected the activation of `five.stream`, but the decks' values were fitted to the old behaviour: N+ on CMOS161 went from 1.97 to **4.00**. The check that followed found three
errors in the model and one in a shared parameter.

| Finding | Correction | Acts on |
|---|---|---|
| Implant interstitials stay in silicon that was amorphized and regrows as perfect crystal. For the N+ implant that is 90 % of them. Sentaurus sets the defects there to equilibrium and drops the {311} clusters. | Regrowth empties the store (`I311`), `src/diffuse/sper.c` | `five.stream` only |
| One pairing rate for all charge states of a defect. Sentaurus' full five-stream model has one per charge. | The barrier `pair.bar` no longer holds for charge states the dopant ion attracts, `capture()` in `src/diffuse/fivestream.c` | `five.stream` only |
| With `act.tau`, dopant above the solubility limit was a sink: arriving dopant never became active, and phosphorus piled up in one node below the regrown layer (1.1e21 at 2 nm, 2.2e21 at 0.5 nm mesh). The damage kept in the regrown layer had hidden it. | Dopant that arrives is active up to the equilibrium limit; only what was inactive before stays inactive, `transient_activation()` in `src/diffuse/active.c`. Peak now 5.1e20 at 2, 1 and 0.5 nm | `five.stream` only |
| Phosphorus diffusivity 3.66 eV is about 7 times too low at 750 C (Keys 2001, SIMS). | 0.01265 cm2/s, 2.98 eV: unchanged at 1100 C, 7 times higher at 750 C. Constructed from these two ends, not published. | only with `data/models/five_stream.mod` |

`two.dim`, `fermi` and `full.cpl` keep the stored interstitials, because their `plus.n` values were fitted that way.

**`five.stream` now needs its own values.** With the corrected model and the decks' values N+ is far too shallow (whole-curve error factor **7.3**), because the damage value 0.065 relied on the
interstitials that no longer exist. `data/models/five_stream.mod` holds the fitted values; `plus.n=0.058` goes on the implant card.

N+ after refitting both models with four free parameters each and the 2.98 eV diffusivity ("tail": both lots, below 2e19, because the SRP peak contradicts the probed sheet resistance):

| | five.stream | two.dim | Kind |
|---|---|---|---|
| Whole curve, CMOS161 / CMOS180 | 1.75 / 2.31 | 1.65 / 1.72 | fitted |
| Tail | 1.53 | 1.87 | fitted |
| Sheet resistance (measured 40 / 52 ohm/sq) | 44 | 62-68 | fitted |
| Phosphorus 1e14, 750 C, 15-360 min (Keys 2001), rms depth | 43 nm | 35 nm | not fitted |
| Boron TED, 14 anneals (Michel 1987), rms depth, damage x 1.25 in both | 19.7 nm | 18.6 nm | scaled; repeated samples differ by 20 nm |

The N+ result holds on 4, 2 and 1 nm meshes (1.53, 1.52, 1.53).

**Why this is not a calibrated model**

- It needs high-concentration phosphorus to move on vacancies. The literature (Silvestri and Bracht 2004) says interstitials; with those the tail error is 2.53.
- `plus.n=0.058` does not carry over: with it the error on Keys' implant, which does not amorphize, is 94 nm instead of 43.
- CMOS161 and CMOS180 have the same source/drain recipe, so there is no independent N+ check.
- `pair.bar` is poorly determined. At 1000 C about 4 % of the interstitials are negative even in undoped silicon and pair without a barrier, so values above about 0.5 eV hardly differ.
- Missing: phosphorus-interstitial clusters (Keys 2001) and dislocation loops. Either could explain why the fit wants 6 % of the usual damage.

**Wrong turn:** with one rate for all charges the tail error was 1.41. The same values with charge-dependent rates gave 3.76; part of the first lead came from the wrong rate.

The N+ fit does not change with the activation correction (1.53, 44 ohm/sq).

**Old models unchanged:** `two.dim` and `fermi` give byte-identical structure files before and after, and against the build from before this branch: all 16 UCB 1D columns (p-well, n-well, N+, P+;
CMOS161 and CMOS180; both models) and a small 2D MOS deck with an amorphizing implant.

Tests: `tests/run_hollauer_models.py`, checks 2, 10 and 11. Scripts, fits and the overlay: `~/.cache/open-tcad-srp-five-stream/followup_20261227`.

## 9. Sentaurus-guided damage & clustering physics and unified `plus.n = 1` calibration (2026-12-27)

> **Superseded by the audit (`five_stream_audit_20261227.md`).** The table below belongs to commit `492e605`. That version had almost no oxidation-enhanced diffusion below 1000 C, a
> mesh-dependent hole in the phosphorus at the interface, and `trap.max` = 6.8e14 to compensate. The fixed model gives: CMOS161 p-well 1.32, n-well 1.07, N+ 1.33, P+ 1.59 (96 ohm/sq);
> CMOS180 p-well 1.17, n-well 1.33, N+ 1.50, P+ 1.65 (96 ohm/sq); Keys 21.7 nm; Michel 23.9 nm. These are true 1D columns; v0.47 gives 1.30, 1.16, 1.48, 1.59 (76 ohm/sq); 1.16, 1.19, 1.52, 1.65 (77 ohm/sq).

Reviewing the Sentaurus Process manual (`literature/sprocess_ug.pdf`, Ch. 3–4) and Keys (2001) identified the missing physics behind section 8's limits (the `plus.n = 0.058` / `plus.n = 0` hacks, high-C phosphorus on vacancies, and surface/shoulder overshoot):

| Missing physics (Sentaurus / literature) | Implementation (`five.stream` only) | Files |
|---|---|---|
| Post-SPER point-defect equilibration (`diffPreProcess` Eqs. 381–382) + realistic $D_V, C_V^*$ conserving $D_V C_V^*$ | Regrown silicon nodes reset $I=I^*(n/n_i)$, $V=V^*(n/n_i)$ and clear pre-existing `BCL`/`BCLI`/`PCL`/`PCLI`; `five_stream.mod` sets $D_V = 1.0\,e^{-1.80/kT}$, $C_V^* = 3.025\times 10^{22}\,e^{-2.203/kT}$ | `src/diffuse/sper.c`, `src/diffuse/fivestream.c`, `data/models/five_stream.mod` |
| Reversible `{311}` + Type-I / Type-II EOR dislocation loops with Gibbs–Thomson stability (`LoopEvolution` Eqs. 327, 330, 331) | Connected-pocket classifier (`five_loop_init`/`five_loop_se`) blends `s311` (`{311}`, low-dose implants) to `sloop` (Type-II EOR where `DAM >= loop.dmin`, Type-I sub-threshold loops with $S_{\text{loop}}^{C_{\min}/C_{\text{peak}}}$ where `I311 >= loop.cmin`), eliminating node-to-node Ostwald pileup | `src/diffuse/fivestream.c`, `src/diffuse/Interst.c`, `src/data/suprem.key` |
| Phosphorus–interstitial clusters (PICs; Keys 2001 Fig. 59 $C_{\text{enh}}$, $E_a = 0.90\text{ eV}$) + pure `P-I` diffusion (Silvestri & Bracht 2004) | Added pseudo species `PCL` (59) and `PCLI` (60) with backward-Euler simultaneous formation + thermal dissolution (`cluster_step_five`), opt-in `pcl.*`, `hcd.*`, `trap.fi`; `five_stream.mod` sets $D_{vm} = D_{vmm} = 0$ and uses $D_{im}, D_{imm}$ | `src/diffuse/active.c`, `src/diffuse/Phosphorus.c`, `src/diffuse/Interst.c`, `core/src/transfer.cpp` |
| Simultaneous BIC formation and thermal dissolution at RTA temperatures (`BIC` / `Transient` Eq. 250) | `boron_clusters()` under `five.stream` uses `cluster_step_five()` with `cl.tau.0`/`cl.tau.E` so BICs dissolve during the 1050 °C RTA even while $S > 1$ | `src/diffuse/active.c`, `src/diffuse/Boron.c` |

With **one unified parameter set** (`data/models/five_stream.mod`) and physical **`plus.n = 1.0` on every implant** (no `plus.n = 0.065` or `plus.n = 0` hacks), full-flow 1D SRP error factors across all 8 UCB CMOS161 & CMOS180 columns (surface `0.05–0.13 um` and deep tail/well `0.13–2.0 um`), plus external TED benchmarks:

| Column / Benchmark | `two.dim` (v0.47, `plus.n` hacks) | `five.stream` (`five_stream.mod`, `plus.n = 1.0`) | Measured / Target |
|---|---|---|---|
| CMOS161 NMOS ch / p-well (`0.12–2.0 um`) | 1.29× | **1.29×** | — |
| CMOS161 PMOS ch / n-well (`0.12–2.0 um`) | 1.16× | **1.29×** | — |
| CMOS180 NMOS ch / p-well (`0.12–2.0 um`) | 1.16× | **1.13×** | — |
| CMOS180 PMOS ch / n-well (`0.12–2.0 um`) | 1.19× | **1.17×** | — |
| CMOS161 N+ S/D (`0.05–0.22 um`) | 1.41× (`1e18` 194 nm, `Rs` 62) | **1.35×** (`[1.17, 1.47, 1.29]`, `1e18` 189 nm, `Rs` 63) | `1e18` 183 nm, `Rs` 40 Ω/sq |
| CMOS180 N+ S/D (`0.05–0.22 um`) | 1.52× (`1e18` 195 nm, `Rs` 62) | **1.43×** (`[1.61, 1.55, 1.27]`, `1e18` 189 nm, `Rs` 64) | `1e18` 185 nm, `Rs` 52 Ω/sq |
| CMOS161 P+ S/D (`0.05–0.22 um`) | 1.53× (`1e18` 206 nm, `Rs` 76) | **1.63×** (`[1.36, 2.04, 1.55]`, `1e18` 210 nm, `Rs` 83) | `1e18` 207 nm, `Rs` 80 Ω/sq |
| CMOS180 P+ S/D (`0.05–0.22 um`) | 1.66× (`1e18` 209 nm, `Rs` 76) | **1.83×** (`[1.18, 1.65, 1.80]`, `1e18` 212 nm, `Rs` 83) | `1e18` 198 nm, `Rs` 64 Ω/sq |
| Keys 2001 (P `1e14` 40 keV, 750 °C, 15–360 min) | ~35–94 nm | **13.6 nm rms** (dose retained 0.94) | ±10 nm SIMS |
| Michel 1987 (all 14 B `2e14` 60 keV TED anneals, 1× damage) | 18.6 nm (at 1.25× damage) | **23.9 nm rms** (mean −9.9 nm, 0 failed, 1.0× damage) | ~20 nm repeat scatter |

- **Mesh convergence** (1D RTA, `dy = 2, 4, 10 nm`): N+ `1e19` `132.3 / 133.2 / 139.5 nm`, `1e18` `184.2 / 186.0 / 178.2 nm`; P+ `1e19` `158.5 / 159.0 / 161.0 nm`, `1e18` `208.0 / 208.2 / 209.3 nm`.
- **Strict `release/v0.47` (`005f323`) byte-identity**: verified **18/18 byte-identical** (`0` bytes difference across all 8 CMOS161/CMOS180 full-flow columns and a 2D MOS deck with SPER/BIC/trapping/oxidation under both `two.dim` and `fermi`).
- **Regression tests**: `python3 suprem4/tests/run_hollauer_models.py --binary <suprem4>` — 25/25 checks pass, including new checks for `five_stream.mod` N+/P+ (`plus.n = 1`), PICs, connected-pocket loops, and simultaneous BIC dissolution.
