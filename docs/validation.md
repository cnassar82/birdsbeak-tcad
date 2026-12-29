# Model Validation

Bird's Beak TCAD's physical model defaults (`suprem4/data/modelrc` and Genius IALM / van Dort QM) are shared by all decks. They come from published literature and were validated primarily on one measured silicon process, **UCB CMOS161** (Section 7), with published mobility roughness constants and one fitted interface-scattering charge (`nint=`) per process (Section 8). Individual example decks add process-specific overrides where noted.

## 1. Thin-Oxide Growth Kinetics (Massoud & Wet Oxidation)

**Dry oxidation (Massoud model).** SUPREM-IV's Deal–Grove model with the Massoud thin-oxide term was compared with Massoud's measured dry $\text{O}_2$ growth curves at 800–1000 °C (15 to 600 Å). The built-in constants give oxides that are too thin by 5 to 22 % rms (worst at 800 °C). The optional `suprem4/data/models/oxidation_massoud1985.mod` reduces this error to 3 to 5 %. In the example runs, the gate oxides of Sub-CMOS 2014 (147 Å vs. 150 Å target), Advanced CMOS 2014 (102 Å vs. 100 Å target), UCB CMOS161 (78 Å vs. 80 Å measured), and UCB CMOS180 (74 Å vs. 77 Å measured) agree within 3–4 %; PMOS150 is 5 % thin (664 Å vs. 700 Å target).

**Wet oxidation (since v0.48).** The default parabolic rate at 1000 and 1100 °C (`oxide wet par.l.0=172.3 par.h.0=58.83 par.h.e=1.057`) is fitted to wet oxides measured at RIT, which the previous defaults made 9 to 17 % too thick; they now agree within 2.5 %. Out-of-sample checks: RIT's 900 °C oxide is 3 % thin, and the as-grown field oxide of UCB CMOS161 is 560 nm against 520 nm measured (+8 %, down from +25 %). See [Diffusion and Oxidation Models](diffusion-oxidation-models.md).

## 2. Conserved Intrinsic Boron Diffusivity & Extrinsic Diffusion

To reconcile high-temperature P-well drives (1100 °C, intrinsic) with heavily doped P+ source/drain junctions (extrinsic), Bird's Beak TCAD uses:

- `boron silicon Dix.0=0.347 Dip.0=0.41 Dix.E=3.46 Dip.E=3.46`

This preserves the Fair / Haddara intrinsic diffusivity sum ($D_{\text{int},0} = D_{ix,0} + D_{ip,0} = 0.757\,\text{cm}^2/\text{s}$ at $E = 3.46\,\text{eV}$) while keeping the CMOS161-calibrated positive-charge-state contribution (`Dip.0=0.41`), matching measured UCB CMOS161 P+ S/D junction depth ($X_j = 0.286\,\mu\text{m}$ simulated vs. $0.29\,\mu\text{m}$ measured).

## 3. Phosphorus Diffusivity in $\text{SiO}_2$

Upstream SUPREM-IV's 1991 oxide phosphorus diffusivity (`Dix.0=7.6e-3, Dix.E=3.5 eV`) was $5.5\times$ too high at 1000 °C, causing unrealistic phosphorus penetration through thin gate oxides during n+ polysilicon S/D anneals. Bird's Beak TCAD uses the Ghezzo–Brown / TSUPREM-4 parameters (`phosphorus oxide Dix.0=7.23 Dix.E=4.44`) in `modelrc`.

## 4. Transient Enhanced Diffusion (`{311}` Defects & BCL)

The TED model is valid for boron in inert anneals **only with its fitted point-defect settings (`ted_boron.mod`), not with the OED defaults**. Those settings were fitted to four published experiments (Packan, Stolk, Cowern, and Lim) and predicted the boron depths of a fifth, Michel et al. (1987), within 22 nm rms over 14 anneals from 800 to 1000 °C. With the default OED point-defect values, boron moves several times too far.

TED is off unless a deck sets `plus.n` on its implants. The UCB CMOS161 and CMOS180 decks enable it; the other example decks do not. The optional reversible `{311}` model (`s311.*`) fitted the same data slightly less well (27 nm rms vs. 17.5 nm). See [Choosing Process Models](model-selection.md#diffusion-models) and [Diffusion and Oxidation Models](diffusion-oxidation-models.md#turning-on-ted).

## 5. Continuous Furnace Temperature Ramps

Native `diffuse t.final=... t.rate=... max.dtemp=...` integration matches analytical Arrhenius $D\cdot t$ integrals to within $0.22\%$ (`suprem4/tests/run_diffuse_ramp.py`) across heating and cooling ramps without manual staircase splitting.

## 6. Mesh Point-Budget Conservation (`method max.points=`)

Material-aware Mmg2d coarsening enforces strict dopant-inventory conservation ($\le 10^{-3}$ relative error across all active species) and silicon-area conservation ($\le 0.1\%$), accelerating long 2D CMOS anneals by up to $6\times$ with no measurable shift in $t_{\text{ox}}$, $X_j$, or $V_t$.

## 7. Measured Silicon End-to-End Benchmark (UCB CMOS 161)

The [UCB CMOS 161 example report](examples/ucbcmos161.html) compares the shipped deck, run end-to-end in the Wafer Fab with v0.5 (28 December 2026), against measured SRP profiles, sheet resistances ($R_s$), quasi-static gate $C$–$V$, $I_D$–$V_G$, $I_D$–$V_D$, $V_t(L)$, Table 8 parameters, and UCB's Appendix F BSIM3v3 SPICE card. See also `suprem4/doc/ucb161_key_findings_20261225.md` and `suprem4/doc/ucb_cmos161_benchmark.md`.

**What was fitted vs. checked:** The printed gate length (`0.43 µm` for `0.40 µm` drawn), interface scattering charge (`nint=3e11`), series resistance (`contact_res`), and electrical width (`2.29 / 2.07 µm`) were fitted to the linear curves; the phosphorus interface trap (`trap.max=1.4e14`) was fitted to the PMOS threshold; and the NMOS threshold was kept in view when selecting Fair & Tsai's published boron segregation (`Seg.0=89.7, Seg.E=0.64`). Output curves, saturation currents, subthreshold swing, and sheet resistances were **not** fitted, and nothing was refitted after the v0.48 wet oxidation rate or the v0.49 block-LU solver.

Current v0.5 results at $L = 0.4\,\mu\text{m}$ (plus $L = 1$ and $2\,\mu\text{m}$ roll-off):

| Metric | NMOS | PMOS |
|---|---|---|
| $\lvert V_t\rvert$ error at 0 / 1 / 2 / 3 V body bias (Fig. 15) | −45 / −36 / −46 / −50 mV | +12 / +29 / +20 / +39 mV |
| $\lvert V_t\rvert$ error vs. wide-device BSIM3 SPICE card (0 / 1 / 2 / 3 V body) | −14 / +9 / −14 / −8 mV | +1 / +10 / +20 / +49 mV |
| $\lvert V_t\rvert$ error at 0 V body bias (Table 8) | −78 mV (`0.592` vs. `0.67 V`) | −6 mV (`−0.564` vs. `−0.57 V`) |
| $I_D$–$V_D$ mean error at $\lvert V_G\rvert$ = 1 / 2 / 3 / 4 V (Fig. 17) | +37 / +2 / +1 / −1 % | −5 / −1 / +3 / +3 % |
| $I_D$ at 3.3 V drain and $\lvert V_G\rvert$ = 1 / 2 / 3.3 V (Figs. 11–12) | +78 / +7 / +6 % | −20 / −21 / −17 % |
| Subthreshold swing (Table 8) | 86 (85) mV/dec | 84 (90) mV/dec |
| $K = \mu C_{ox}$ (Table 8) | 81 (68) µA/V² | 28 (28) µA/V² |
| $\lvert V_t\rvert$ error at $L$ = 1 / 2 µm (Fig. 18) | −51 / −22 mV | +20 / +8 mV |

The NMOS thresholds in UCB's Fig. 15 and Table 8 belong to a 2.5 µm wide transistor. Per UCB's SPICE card, narrow-width LOCOS encroachment raises $V_t$ by 30 to 37 mV, which a 2D cut omits; removing `K3`/`K3b` gives the wide-device row above. Note also that UCB's own NMOS transistors across Figs. 12, 15, and Table 8 differ by up to 70 mV in $V_t$, and the measured PMOS currents in Fig. 11 and Fig. 17 disagree by more than 10 %.

**Remaining discrepancies:**
- The p-well holds **25 % more boron** than the measured SRP between 0.25 and 2.45 µm (UCB's own TSUPREM-4 profile holds 50 % more); the n-well agrees within **3 %** in dose.
- Sheet resistances remain high for N+ S/D (`58` vs. `40 Ω/sq`) and n-well (`989` vs. `770 Ω/sq`); P+ S/D is within 8 % (`74` vs. `80 Ω/sq`).
- NMOS $V_t$ rolls off by **57 mV** from $L = 2$ to $0.4\,\mu\text{m}$, whereas Berkeley's wafers stay nearly flat.
- Gate $C$–$V$ matches accumulation within 2 % (`4.22` vs. `4.14 fF/µm²`) and inversion within 2 % (`3.71` vs. `3.63 fF/µm²` at 2.8 V), but turns on **0.21–0.31 V early** on the rising inversion edge. In 1D checks with the same doping, a 1 MHz measurement frequency (unspecified in UCB's report) closes this shift to within 14 mV.
- Simulated off-state leakage (`~9e-14 A/µm`) omits defect-assisted junction leakage (`1.2e-11 A/µm` measured).

## 8. Device Mesh, Mobility & Cross-Process Transfer (UCB CMOS 180)

**Device mesh (`regrid device`).** Genius solves on a separate device mesh with a structured 1 nm first silicon row under thin gate dielectrics (and matching rows inside poly gates when `poly_depletion=on`; see [Device Simulation](device-simulation.md#the-device-mesh)). On four different process meshes of one 0.4 µm NMOS, linear transconductance varied by 114 % on raw process meshes vs. 2 % on the structured device mesh; halving the first row to 0.5 nm shifts $K$ by 1.3 % and $V_t$ by 4 mV.

**IALM mobility calibration.** Surface phonon and roughness terms keep their published Darwish et al. (1997) values (`DN.LUC=3.58e18`, `DP.LUC=4.1e15`), with published Canali (1975) high-field velocity saturation (`Si_mob_IALM.cc`) and restored Slotboom/Klaassen bandgap narrowing in `PolySi`. Only the interface scattering charge (`nint=`) is fitted per process (alongside series resistance `contact_res` and electrical width):

| Process | Fitted `nint` (cm⁻²) | Role |
|---|---|---|
| UCB CMOS150 ($L = 1.2\,\mu\text{m}$) | `2e10` | Linear current within −1 to +3 % (NMOS) and +2 to +12 % (PMOS) at equal gate drive |
| UCB CMOS161 ($L = 0.4$–$2.0\,\mu\text{m}$) | `3e11` | Fitted in 1D to gate $C$–$V$ + channel resistance; 2D $L = 1\,\mu\text{m}$ linear current within 1 % (NMOS) and −9 to −3 % (PMOS) at equal overdrive |
| RIT Sub-CMOS ($L = 2.0\,\mu\text{m}$) | `6e11` | Fitted alongside `qf=8.5e10`, `contact_res=3200`; NMOS $V_t = 0.743$ vs. `0.750 V`, linear RMS `0.6%` |

**Cross-process check on UCB CMOS 180.** The [UCB CMOS 180 report](examples/ucbcmos180.html) (run with v0.5 on 28 December 2026) carries over CMOS161's process settings, `nint=3e11`, and electrical width unchanged, adding CMOS180's measured contact resistance plus CMOS161's extra series resistance. Because simulating the drawn `0.30 µm` gate gave ~2× too much current—while UCB's SEM photos, DIBL, and body effect point to a `0.40 µm` printed gate—the deck uses `0.40 µm` (`grow=0.05` on `POLY`), so it is **not a blind test**:

- **Output curves (Fig. 7):** From $|V_G| = 2$ to $4\,\text{V}$, mean error is **−2 to −3 %** (NMOS) and **+6 to +9 %** (PMOS); at $|V_G| = 1\,\text{V}$ both are **+13 %** (NMOS) and **+21 %** (PMOS) high.
- **High-drain transfer (Fig. 6):** Within **0 to +2 %** (NMOS) and **+5 to +8 %** (PMOS) from 2 to 3.3 V gate; **+16 %** (NMOS) and **+22 %** (PMOS) high at 1 V gate.
- **Thresholds:** NMOS $V_t = 0.478\,\text{V}$ (−62 mV below Table 6's `0.54 V`; −26 mV below Fig. 5 at 0 V body, widening to −90 mV at 3 V body because the simulated body effect is too weak). PMOS $V_t = -0.530\,\text{V}$ (+20 mV vs. Table 6's `−0.55 V`).
- **Process checks:** Gate oxide `7.44 nm` (measured `7.7 nm`, −3 %), S/D sheet resistances `54` / `74 Ω/sq` (measured `52` / `64 Ω/sq`, +4 / +15 %).

No process in the suite is fully calibrated yet (matching SRP, $C$–$V$, $I_D$–$V_G$, and $I_D$–$V_D$ simultaneously without compromises).

## 9. How Repeatable the Numbers Are

One deck on one build gives the same numbers on every processor with AVX2 and FMA (nearly every PC since 2013; see [Settings](reference/settings.md)). Engine changes that alter floating-point rounding in the last digits can still lead to slightly different adaptive meshes after oxidation, moving results slightly (for example, moving from v0.48's UMFPACK solver to v0.49/v0.5's dense-block LU solver shifted UCB CMOS161 0.4 µm $V_t$ by 3 mV and UCB CMOS180 NMOS $V_t$ by 14 mV).

Historical mesh-sensitivity spread measured across runs before v0.45's structured channel/poly device mesh:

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

Since v0.45, every channel point and poly-gate interface gets a structured 1 nm first row: on `rit_advcmos100`, current spread across process meshes dropped from up to 20 % to ≤ 3 % (though halving the first row to 0.5 nm still lowers NMOS current by 7–9 %). For RIT Sub-CMOS PMOS (whose buried-channel threshold implant shifts $V_t$ by ≥ 70 mV per $10^{11}\,\text{cm}^{-2}$), switching to `method keep.grid` with one `regrid` after field oxidation cut PMOS $V_t$ grid spread from 86 / 62 mV down to 33 / 20 mV at 1 / 2 µm ([Meshing Strategy](meshing.md#keep-the-grid-method-keepgrid)).
