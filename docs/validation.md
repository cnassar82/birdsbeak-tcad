# Model Validation

Bird's Beak TCAD's physical model defaults (`suprem4/data/modelrc`, `suprem4/data/models/calibrated_2026.mod`, and Genius IALM / van Dort QM) are shared by all decks. They come from published values and were matched to one measured process, UCB CMOS161 (section 7). The mobility model has its published constants and one fitted interface charge per process (section 8). Some example decks add a few values of their own.

## 1. Thin-Oxide Growth Kinetics (Massoud Model)

SUPREM-IV's Deal–Grove model with the Massoud thin-oxide term was compared with Massoud's measured dry $\text{O}_2$ growth curves at 800–1000 °C (15 to 600 Å). The default constants give oxides that are too thin, by 5 to 22 % rms, worst at 800 °C. The optional `suprem4/data/models/oxidation_massoud1985.mod` reduces this to 3 to 5 %. In the example runs the gate oxides of Sub-CMOS 2014 (147 Å, target 150 Å), Advanced CMOS 2014 (102 Å, target 100 Å), UCB CMOS161 (78 Å, measured 80 Å) and UCB CMOS180 (75 Å, measured 77 Å) are within 3 %; that of PMOS150 is 5 % thin (664 Å, target 700 Å).

**Wet oxidation (since v0.48).** The parabolic rate at 1000 and 1100 °C is fitted to oxides measured at RIT, which the old rate made 9 to 17 % too thick; they are now within 2.5 %. Not fitted: RIT's oxide at 900 °C (3 % thin) and the field oxide of UCB CMOS161 (560 nm as grown against 520 nm measured, 8 % too thick; 25 % before). See [Diffusion and Oxidation Models](diffusion-oxidation-models.md).

## 2. Conserved Intrinsic Boron Diffusivity & Extrinsic Diffusion

To reconcile high-temperature P-well drives (1100 °C, intrinsic) with heavily doped P+ source/drain junctions (extrinsic), Bird's Beak TCAD uses:

- `boron silicon Dix.0=0.347 Dip.0=0.41 Dix.E=3.46 Dip.E=3.46`

This preserves the classic Fair / Haddara intrinsic diffusivity sum ($D_{\text{int},0} = D_{ix,0} + D_{ip,0} = 0.757\,\text{cm}^2/\text{s}$ at $E = 3.46\,\text{eV}$) while keeping the CMOS161-calibrated positive-charge-state contribution (`Dip.0=0.41`), matching measured UCB CMOS 161 P+ S/D junction depth ($X_j = 0.286\,\mu\text{m}$ simulated vs. $0.29\,\mu\text{m}$ measured).

## 3. Phosphorus Diffusivity in $\text{SiO}_2$

Upstream SUPREM-IV's 1991 oxide phosphorus diffusivity (`Dix.0=7.6e-3, Dix.E=3.5 eV`) was $5.5\times$ too high at 1000 °C, causing unrealistic phosphorus penetration through thin gate oxides during n+ polysilicon S/D anneals. Bird's Beak TCAD promotes the Ghezzo–Brown / TSUPREM-4 parameters (`phosphorus oxide Dix.0=7.23 Dix.E=4.44`) to `modelrc` and `calibrated_2026.mod`.

## 4. Transient Enhanced Diffusion (`{311}` Defects & BCL)

The TED model is valid for boron in inert anneals **with its fitted settings, not with the defaults**. The settings were fitted to four published experiments (Packan, Stolk, Cowern and Lim). They then predicted the boron depths of a fifth, Michel (1987), within 22 nm rms over 14 anneals from 800 to 1000 °C. With the default point-defect values, boron moves several times too far.

TED is off unless a deck sets `plus.n`. The UCB CMOS161 and CMOS180 decks do; the other example decks do not. (RIT 100 nm Advanced CMOS did in v0.45, with a damage factor fitted at much smaller doses; v0.46 removed it.) The optional reversible `{311}` model (`s311.*`) fitted the same data less well (27 nm rms against 17.5 nm when the two were compared). The settings ship as `suprem4/data/models/ted_boron.mod`, which a deck has to load. See [Diffusion and Oxidation Models](diffusion-oxidation-models.md#turning-on-ted).

## 5. Continuous Furnace Temperature Ramps

Native `diffuse t.final=... t.rate=... max.dtemp=...` integration matches analytical Arrhenius $D\cdot t$ integrals to within $0.22\%$ (`suprem4/tests/run_diffuse_ramp.py`) across heating and cooling ramps without manual staircase splitting.

## 6. Mesh Point-Budget Conservation (`method max.points=`)

Material-aware Mmg2d coarsening enforces strict dopant-inventory conservation ($\le 10^{-3}$ relative error across all active species) and silicon-area conservation ($\le 0.1\%$), accelerating long 2D CMOS anneals by up to $6\times$ with no measurable shift in $t_{\text{ox}}$, $X_j$, or $V_t$.

## 7. Measured Silicon End-to-End Benchmark (UCB CMOS 161)

The [UCB CMOS 161 example report](examples/ucbcmos161.html) compares the deck, run in the Wafer Fab with v0.48 on 28 December 2026, with measured SRP profiles, sheet resistances ($R_s$), quasi-static gate $C$–$V$, $I_D$–$V_G$, $I_D$–$V_D$, and $V_t(L)$. See also `suprem4/doc/ucb_cmos161_benchmark.md`.

The deck was last recalibrated on 25 December 2026, against UCB's measured curves and UCB's own SPICE card; the reasons and the details are in `suprem4/doc/ucb161_key_findings_20261225.md`. **Fitted:** the printed gate length (0.43 µm for 0.40 µm drawn), the scattering charge, the series resistance and the width, to the linear curves; the phosphorus trap at the oxide, to the PMOS threshold. The NMOS threshold was in view when the published boron segregation was chosen. **Not fitted:** the output curves, the currents at full drain voltage, the swing and the sheet resistances. Nothing was refitted for the wet oxidation rate of v0.48. The state at $L = 0.4\,\mu$m:

| | NMOS | PMOS |
|---|---|---|
| $\lvert V_t\rvert$ error at 0 / 1 / 2 / 3 V body bias (Fig. 15) | −42 / −32 / −44 / −50 mV | +9 / +24 / +14 / +34 mV |
| The same against the SPICE card of a wide transistor | −11 / +13 / −11 / −6 mV | −2 / +5 / +15 / +45 mV |
| $\lvert V_t\rvert$ error at 0 V body bias (Table 8) | −75 mV | −9 mV |
| $I_D$–$V_D$, mean error at $\lvert V_G\rvert$ = 1 / 2 / 3 / 4 V (Fig. 17) | +34 / +1 / −1 / −4 % | −2 / +1 / +6 / +5 % |
| $I_D$ at 3.3 V drain and $\lvert V_G\rvert$ = 1 / 2 / 3.3 V (Figs. 11, 12) | +75 / +6 / +6 % | −19 / −20 / −16 % |
| Swing (Table 8) | 86 (85) mV/dec | 84 (90) mV/dec |
| $\lvert V_t\rvert$ error at $L$ = 1 / 2 µm (Fig. 18) | −49 / −22 mV | +18 / +11 mV |

The NMOS thresholds in UCB's Fig. 15 and Table 8 are those of a 2.5 µm wide transistor. According to the SPICE card that width raises the threshold by 30 to 37 mV, which a 2D cut does not include; the card without this term is the second row. The PMOS currents at full drain voltage are low against Fig. 11 and right against Fig. 17: the two figures differ from each other by more than 10 %.

Still open: the p-well holds 26 % more boron than the SRP shows (dose from 0.25 to 2.45 µm; UCB's own TSUPREM4 profile holds 50 % more), the n-well 4 % more, the N+ sheet resistance is 58 Ω/sq against 40, the n-well sheet resistance 989 Ω/sq against 770, and the gate $C$–$V$ turns on 0.21 V early at the start of the rise (2.0 fF/µm²) and 0.31 V near its top (2.8 fF/µm²). The inversion capacitance agrees within 2 % (3.71 against 3.63 fF/µm² at 2.8 V). In a 1D solution with the same doping the turn-on is within 14 mV if the curve was measured at 1 MHz, which UCB's report does not say. The threshold-implant split was not rerun since 23 December 2026, when it moved $V_t$ by 182 mV where 222 mV was measured. The NMOS transistors of UCB's Figs. 12, 15 and Table 8 differ by 70 mV in threshold among themselves.

## 8. Device Mesh and Mobility (v0.15)

Genius solves on a device mesh with a structured silicon layer under the gate dielectric (first row 1 nm, see [Device Simulation](device-simulation.md#the-device-mesh)). On four process meshes of one UCB 0.4 µm NMOS the linear transconductance spread by 114 %; on their device meshes by 2 %. Halving the first row moves $K$ by 1.3 % and $V_t$ by 4 mV.

Until 23 December 2026 IALM's surface roughness and interface charge were fitted together to the two processes below, one parameter set for both:

| Device | Gate oxide | Measured $K = \mu C_{ox}$ | Simulated |
|---|---|---|---|
| UCB CMOS161 NMOS, $L = 0.4\,\mu$m (Table 8) | 8 nm | 68 µA/V² | 68.3 µA/V² |
| UCB CMOS161 PMOS, $L = 0.4\,\mu$m (Table 8) | 8 nm | 28 µA/V² | 28.5 µA/V² |
| RIT Sub-CMOS NMOS, $L = 2\,\mu$m (John Galt test chip) | 15 nm | 43.4 µA/V² | 45.8 µA/V² |

The UCB NMOS $I_D$–$V_G$ curves at $V_D = 0.05$ and $3.3$ V lie within ±10 % of the measured ones from $V_G = 1$ to $3.3$ V. These numbers belong to that fit.

**Since 23 December 2026** the roughness constants are the published ones and only the interface charge is fitted, per process (`nint=`). The old fit left the 1.3 µm UCB CMOS150 NMOS 45 % low, because its charge stood in for series resistance and lost channel width that the decks left out. These are fits, not predictions: the charge was fitted to these transistors, and for CMOS161 also the series resistance and the width. Linear current at 50 mV drain, simulated over measured at equal gate drive:

| Device | Charge (cm⁻²) | Old fit | Now |
|---|---|---|---|
| UCB CMOS150 NMOS, $L = 1.2\,\mu$m | 2e10 | −47 to −45 % | −1 to +3 % |
| UCB CMOS150 PMOS, $L = 1.2\,\mu$m | 2e10 | −3 to +6 % | +2 to +12 % |
| UCB CMOS161 PMOS, $L = 0.4\,\mu$m | 2e11 | −10 to +4 % | −7 to +3 % |
| UCB CMOS161 NMOS, $L = 0.4\,\mu$m | 2e11 | −12 to +8 % | −2 to +21 % |

The CMOS161 device files use 3e11 cm⁻² since 25 December 2026; the two CMOS161 rows above are with 2e11 and have not been rerun. The new value was fitted in 1D to three measurements together: the rising side of the gate C–V (taken as measured at 1 MHz) and the channel resistance per length of the NMOS and of the PMOS. In 2D at $L = 1\,\mu$m, with the calibration's working process deck, it brings the NMOS linear current from +4…+10 % to within 1 % of the measurement at equal gate voltage above threshold (0.6 to 2.4 V). The PMOS goes from −4…0 % to −9…−3 %. The simulated NMOS threshold there is still about 0.1 V low, so at a 1 V gate its current remains 30 % high.

On UCB CMOS180 ($L = 0.30\,\mu$m drawn), with nothing fitted, the new constants fail: the linear current is about twice the measured one (NMOS +91 to +98 %, PMOS +104 to +124 %; +25 to +33 % and +64 to +69 % with the old fit). The deck now has a 0.40 µm gate, inferred from UCB's SEM photos of the run, the drain shift and the body effect, the electrical width of CMOS161, and a series resistance made of CMOS180's own contacts plus an extra part fitted on CMOS161. In the run of 28 December 2026 (v0.48) that gives NMOS −7 to +4 %, PMOS +9 to +18 %; the output curves are on average within 5 % (NMOS) and 7 to 8 % too high (PMOS) from a 2 V gate on, and 16 % too high for both at 1 V. The PMOS threshold is within 7 mV of the measured curves at 0 to 3 V body bias and 18 mV below Table 6. The NMOS threshold is 76 mV below Table 6; against the curves of Fig. 5 it is 39 mV low without body bias and 94 mV low at 3 V, so the simulated body effect is too weak. It is not a blind test, because the measured curves helped to choose the gate length. No process is fully calibrated yet.

The CMOS161 NMOS got worse with it: its $K$ rose to 93 µA/V² against 68 in Table 8 (84 on the transistor of UCB's Appendix E). With the calibration of 25 December it is 81 µA/V², and at a 1 V gate its output curve is still 34 % too high. The PMOS has 29 µA/V² against 28. The account of the earlier fit is in `suprem4/doc/ucb161_calibration_findings_20261223.md`, section 14.

Thresholds (old fit): the UCB NMOS reproduces both threshold-implant splits at $L = 0.4\,\mu$m (0.683 / 0.883 V against 0.670 / 0.892 V) and the body effect at every length; at long channel both UCB transistors have $|V_t|$ about 60 mV above the measurement, which remains open.

## 9. How Repeatable the Numbers Are

One deck on one build gives the same numbers on every processor with AVX2 and FMA (nearly every PC since 2013; see [Settings](reference/settings.md)). A change to the engine that alters coordinates only in the last digits still leads to slightly different meshes, and the results move with them. In the night of 23 to 24 December 2026 the examples were run up to three times, before and after such changes. The table gives the largest difference between those runs. A difference between two splits that is smaller than this is noise.

| Example | $V_{T,\text{lin}}$ | Current at 50 mV drain | Current at full drain voltage |
|---|---|---|---|
| RIT Sub-CMOS, NMOS | 7 mV | 0.3 % | 0.6 % |
| RIT Sub-CMOS, PMOS (boron-doped buried channel) | **27 mV** (2 µm), **125 mV** (1 µm) | 2 % | 3 % |
| RIT Advanced CMOS | 16 mV | 3 % | 8 % |
| RIT Advanced CMOS 100 nm | 3 mV | **14 %** | **20 %** |
| UCB CMOS161 | 20 mV | 1 % | 3 % |
| UCB CMOS161, 2 µm cut of the 3D companion | 1 mV | 2 % | 2 % |
| UCB CMOS180 | 10 mV | 4 % | 6 % |
| UCB CMOS180 STI | 4 mV | 7 % | 2 % |

`pmos_l035` of RIT Advanced CMOS is left out: it does not turn off, so it has no usable threshold. RIT Advanced CMOS 100 nm was the least repeatable: under its 3 nm gate dielectric some points of the gate interface had no 1 nm silicon row beneath them.

**Since v0.45** every channel point has its row, and so has the poly gate. The table is from before that change. On two process meshes of the 100 nm transistors the currents now differ by at most 3 %. They are not converged into the depth: with a 0.5 nm first row the NMOS current is 7 to 9 % lower. In the examples that solve the poly gate (`poly_depletion=on`) the thresholds are 14 to 21 mV larger than before and the currents at full drain voltage 3 to 6 % smaller, because the depletion layer of the poly is now resolved. UCB CMOS161 and CMOS180 were not refitted for this.

The Sub-CMOS PMOS moves because of its threshold implant. Its boron forms a buried channel in which 1e11 cm⁻² shifts the threshold by at least 70 mV, and how much of it the oxides take up varies by a few percent with the mesh. Since v0.45 the deck keeps its grid and rebuilds it once, after the field oxide: on three lateral grids (0.47, 0.50 and 0.53 µm) its thresholds stay within 33 mV (1 µm) and 20 mV (2 µm), where the old deck gave 86 and 62 mV on the same grids. See [Meshing](meshing.md#keep-the-grid-method-keepgrid). In the RIT 1991 NPN the peak gain varied between 76 and 81 and the Early voltage between −53 and −59 V.
