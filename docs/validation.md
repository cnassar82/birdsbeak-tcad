# Model Validation

This chapter documents how Bird's Beak TCAD's default physical models (`suprem4/data/modelrc` and Genius `IALM` / van Dort quantum correction) perform against published literature and measured silicon, what parameters were fitted versus checked blind, and where known discrepancies remain. Every deck inherits these defaults; individual example flows override specific parameters only where noted.

## 1. Thin-Oxide Growth Kinetics (Massoud & Wet Oxidation)

**Dry oxidation (Massoud model).** SUPREM-IV's Deal–Grove model with the Massoud thin-oxide term was benchmarked against Massoud's measured dry $\text{O}_2$ growth curves from 800 to 1000 °C (15 to 600 Å). The built-in constants produce oxides 5 to 22 % thin (rms), with the largest shortfall at 800 °C. Loading the optional `suprem4/data/models/oxidation_massoud1985.mod` cuts that error to 3 to 5 %. Across the example flows, the gate oxides of Sub-CMOS 2014 (147 Å vs. 150 Å target), Advanced CMOS 2014 (102 Å vs. 100 Å target), UCB CMOS161 (78 Å vs. 80 Å measured), and UCB CMOS180 (74 Å vs. 77 Å measured) agree within 3 to 4 %. On PMOS150, the nominal 90 min recipe is 5 % thin (664 Å vs. 700 Å target), so the shipped deck extends the dry soak to 97.5 min to match the 700 Å target.

**Wet oxidation (since v0.48).** The default wet parabolic rate at 1000 and 1100 °C (`oxide wet par.l.0=172.3 par.h.0=58.83 par.h.e=1.057`) is fitted to wet oxides measured at RIT. The earlier SUPREM-IV defaults grew oxides 9 to 17 % too thick at those temperatures; the updated rate agrees within 2.5 %. On out-of-sample checks, RIT's 900 °C wet oxide is 3 % thin, and the as-grown field oxide of UCB CMOS161 is 560 nm against 520 nm measured (+8 %, down from +25 %). See [Diffusion and Oxidation Models](diffusion-oxidation-models.md).

## 2. Conserved Intrinsic Boron Diffusivity & Extrinsic Diffusion

Reconciling high-temperature intrinsic P-well drives (1100 °C) with heavily doped extrinsic P+ source/drain junctions requires splitting boron's neutral and positively charged interstitialcy terms carefully. Bird's Beak TCAD sets:

```suprem
boron silicon Dix.0=0.347 Dip.0=0.41 Dix.E=3.46 Dip.E=3.46
```

This preserves the textbook Fair / Haddara intrinsic diffusivity sum ($D_{\text{int},0} = D_{ix,0} + D_{ip,0} = 0.757\,\text{cm}^2/\text{s}$ at $E = 3.46\,\text{eV}$) while keeping the CMOS161-calibrated positive-charge-state prefactor (`Dip.0=0.41`). The result matches the measured UCB CMOS161 P+ S/D junction depth ($X_j = 0.286\,\mu\text{m}$ simulated vs. $0.29\,\mu\text{m}$ measured).

## 3. Phosphorus Diffusivity in $\text{SiO}_2$

Upstream SUPREM-IV's 1991 oxide phosphorus diffusivity (`Dix.0=7.6e-3, Dix.E=3.5 eV`) is $5.5\times$ too fast at 1000 °C, allowing unrealistic phosphorus penetration from n+ polysilicon gates through thin gate oxides during S/D anneals. Bird's Beak TCAD uses the Ghezzo–Brown / TSUPREM-4 parameters (`phosphorus oxide Dix.0=7.23 Dix.E=4.44`) in `suprem4/data/modelrc`.

## 4. Transient Enhanced Diffusion (`{311}` Defects & BCL)

The transient enhanced diffusion (TED) model is calibrated for boron in inert anneals **only when paired with its fitted point-defect settings (`suprem4/data/models/ted_boron.mod`), not with the default OED point-defect parameters**. Those parameters were fitted to four published experiments (Packan, Stolk, Cowern, and Lim) and predicted boron junction depths in a fifth out-of-sample dataset (Michel et al., 1987) within 22 nm rms across 14 anneals from 800 to 1000 °C. Running TED with the default OED point-defect settings drives boron several times too far.

TED remains off unless a deck sets `plus.n` on its implants. All five decks in the UCB CMOS161 and CMOS180 families (`ucbcmos161_1d`, `ucbcmos161`, `ucbcmos161_3d`, `ucbcmos180`, and `ucbcmos180_sti`) enable it with `plus.n=1` and the `ted_boron.mod` point-defect parameters. The RIT and PoliTo decks do not use `ted_boron.mod` (`rit_advcmos100` sets `plus.n=0.05` on one 100 keV boron well implant to match Athena's default well damage). The optional reversible `{311}` model (`s311.*`) fitted the same experimental datasets slightly less accurately (27 nm rms vs. 17.5 nm). See [Choosing Process Models](model-selection.md#diffusion-models) and [Diffusion and Oxidation Models](diffusion-oxidation-models.md#turning-on-ted).

## 5. Continuous Furnace Temperature Ramps

Native continuous ramp integration (`diffuse t.final=... t.rate=... max.dtemp=...`) matches analytical Arrhenius $D\cdot t$ integrals within $0.22\%$ (`suprem4/tests/run_diffuse_ramp.py`) across both heating and cooling ramps, removing the need to approximate ramps as manual temperature staircases.

## 6. Mesh Point-Budget Conservation (`method max.points=`)

Material-aware Mmg2d coarsening enforces strict dopant-inventory conservation ($\le 10^{-3}$ relative error across all active species) and silicon-area conservation ($\le 0.1\%$). On long 2D CMOS anneals, setting a point budget speeds up execution by up to $6\times$ without shifting $t_{\text{ox}}$, $X_j$, or $V_t$.

## 7. Measured Silicon End-to-End Benchmark (UCB CMOS 161)

The [UCB CMOS 161 example report](examples/ucbcmos161.html) compares the shipped deck, run end to end in Wafer Fab with v0.5 (28 December 2026), against measured SRP profiles, sheet resistances ($R_s$), quasi-static gate $C$–$V$, $I_D$–$V_G$, $I_D$–$V_D$, $V_t(L)$, Table 8 parameters, and UCB's Appendix F BSIM3v3 SPICE card. For the full calibration history, see `suprem4/doc/ucb161_key_findings_20261225.md` and `suprem4/doc/ucb_cmos161_benchmark.md`.

**What was fitted versus checked:** The printed gate length (`0.43 µm` for `0.40 µm` drawn), interface scattering charge (`nint=3e11`), series resistance (`contact_res`), and electrical width (`2.29 / 2.07 µm`) were fitted to the linear transfer curves. The phosphorus interface trap capacity (`trap.max=1.4e14`) was fitted to the PMOS threshold, and the NMOS threshold was watched when selecting Fair & Tsai's published boron segregation (`Seg.0=89.7, Seg.E=0.64`). Output curves, saturation currents, subthreshold swing, and sheet resistances were **not** fitted, and nothing was refitted after introducing the v0.48 wet oxidation rate or the v0.49 dense-block LU solver.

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

The NMOS thresholds in UCB's Fig. 15 and Table 8 were measured on a 2.5 µm wide transistor. According to UCB's BSIM3 card, narrow-width LOCOS encroachment raises $V_t$ by 30 to 37 mV, an effect a 2D channel cross-section cannot capture; removing `K3`/`K3b` from the card yields the wide-device row above. Keep in mind that UCB's own NMOS wafers vary by up to 70 mV in $V_t$ across Figs. 12, 15, and Table 8, and the measured PMOS currents in Fig. 11 and Fig. 17 disagree by more than 10 %.

**Remaining discrepancies:**

- The p-well holds **25 % more boron** than the measured SRP between 0.25 and 2.45 µm (UCB's own TSUPREM-4 profile holds 50 % more). The n-well agrees within **3 %** in integrated dose.
- Sheet resistances remain high for N+ S/D (`58` vs. `40 Ω/sq`) and n-well (`989` vs. `770 Ω/sq`); P+ S/D is within 8 % (`74` vs. `80 Ω/sq`).
- NMOS $V_t$ rolls off by **57 mV** from $L = 2$ to $0.4\,\mu\text{m}$, whereas Berkeley's measured wafers remain nearly flat.
- Gate $C$–$V$ matches accumulation within 2 % (`4.22` vs. `4.14 fF/µm²`) and inversion within 2 % (`3.71` vs. `3.63 fF/µm²` at 2.8 V), but turns on **0.21–0.31 V early** on the rising inversion edge. The measured gate is 100 µm long, so its channel fills slowly from the source and drain. A 2D simulation of such a gate at 1 MHz (`test cv freq=1e6`) puts the edge within 14 mV of the measurement between 2.0 and 2.8 fF/µm². UCB's report does not state the measurement frequency, and the edge depends on it: 0.67 V at 300 kHz, 0.81 V at 1 MHz and 1.13 V at 3 MHz (measured 0.80 V, at 2.0 fF/µm²). Details: `suprem4/doc/genius_ac_20261231.md`.
- Simulated off-state leakage (`~9e-14 A/µm`) lies far below the measured junction leakage (`1.2e-11 A/µm`). The deck leaves trap-assisted tunneling off (`physics tat=on`), and it has not been rerun with it.

## 8. Device Mesh, Mobility & Cross-Process Transfer (UCB CMOS 180)

**Device mesh (`regrid device`).** Genius solves on a dedicated device mesh with a structured first silicon row of 0.2 to 1 nm (from the channel doping) beneath thin gate dielectrics (and matching rows inside polysilicon gates when `poly_depletion=on`; see [Device Simulation](device-simulation.md#the-device-mesh)). Across four different process meshes of the same 0.4 µm NMOS, linear transconductance varied by 114 % on raw process meshes versus 2 % on the structured device mesh. Halving the first row to 0.5 nm shifts $K$ by 1.3 % and $V_t$ by 4 mV.

**IALM mobility calibration.** Surface phonon and surface-roughness terms retain their published Darwish et al. (1997) values (`DN.LUC=3.58e18`, `DP.LUC=4.1e15`), paired with published Canali (1975) high-field velocity saturation (`Genius-TCAD-Open/src/material/Si/Si_mob_IALM.cc`: `BETAN=1.109`, `VSATN0=2.48e7`; `BETAP=1.213`, `VSATP0=1.94e7`) and Slotboom/Klaassen bandgap narrowing in `PolySi`. Rather than refitting bulk or roughness constants, only the interface scattering charge (`nint=`, default `2.0e11` cm⁻²) is fitted per process alongside series resistance (`contact_res`) and electrical width:

| Process | Fitted `nint` (cm⁻²) | Role |
|---|---|---|
| UCB CMOS150 ($L = 1.2\,\mu\text{m}$) | `2e10` | Linear current within −1 to +3 % (NMOS) and +2 to +12 % (PMOS) at equal gate drive |
| UCB CMOS161 ($L = 0.4$–$2.0\,\mu\text{m}$) | `3e11` | Fitted in 1D to gate $C$–$V$ + channel resistance; 2D $L = 1\,\mu\text{m}$ linear current within 1 % (NMOS) and −9 to −3 % (PMOS) at equal overdrive |
| RIT Sub-CMOS ($L = 2.0\,\mu\text{m}$) | `6e11` | Fitted alongside `qf=8.5e10`, `contact_res=3200`; NMOS $V_t = 0.743$ vs. `0.750 V`, linear RMS `0.6%` |

**Cross-process check on UCB CMOS 180.** The [UCB CMOS 180 report](examples/ucbcmos180.html) (run with v0.5 on 28 December 2026) carries over CMOS161's process settings, `nint=3e11`, and electrical width unchanged, adding CMOS180's measured contact resistance plus CMOS161's extra series resistance. Simulating the drawn `0.30 µm` gate yielded roughly $2\times$ too much current, while UCB's SEM photos, DIBL, and body effect point to a `0.40 µm` printed gate. Because the deck therefore sets `grow=0.05` on `POLY` to simulate `0.40 µm`, treat this comparison as a cross-process transfer check rather than a blind test:

- **Output curves (Fig. 7):** From $|V_G| = 2$ to $4\,\text{V}$, mean error is **−2 to −3 %** (NMOS) and **+6 to +9 %** (PMOS); at $|V_G| = 1\,\text{V}$, currents are **+13 %** (NMOS) and **+21 %** (PMOS) high.
- **High-drain transfer (Fig. 6):** Within **0 to +2 %** (NMOS) and **+5 to +8 %** (PMOS) from 2 to 3.3 V gate; **+16 %** (NMOS) and **+22 %** (PMOS) high at 1 V gate.
- **Thresholds:** NMOS $V_t = 0.478\,\text{V}$ (−62 mV below Table 6's `0.54 V`; −26 mV below Fig. 5 at 0 V body, widening to −90 mV at 3 V body because simulated body effect is too weak). PMOS $V_t = -0.530\,\text{V}$ (+20 mV vs. Table 6's `−0.55 V`).
- **Process checks:** Gate oxide `7.44 nm` (measured `7.7 nm`, −3 %); S/D sheet resistances `54` / `74 Ω/sq` (measured `52` / `64 Ω/sq`, +4 / +15 %).

!!! note "Calibration status"
    No process in the suite is fully calibrated yet (matching SRP, $C$–$V$, $I_D$–$V_G$, and $I_D$–$V_D$ simultaneously without compromises).

## 9. How Repeatable the Numbers Are

Running the same deck on the same build produces identical numbers on every CPU with AVX2 and FMA (nearly every PC since 2013; see [Settings](reference/settings.md)). Engine upgrades that change floating-point rounding in the last digits can still trigger slightly different adaptive meshes after oxidation, nudging electrical results slightly. For example, replacing v0.48's UMFPACK solver with v0.49/v0.5's dense-block LU solver shifted UCB CMOS161 0.4 µm $V_t$ by 3 mV and UCB CMOS180 NMOS $V_t$ by 14 mV.

For context, here is the historical mesh-sensitivity spread measured across lateral grid variations before v0.45 introduced the structured channel/poly device mesh:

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

Since v0.45, every channel interface and poly-gate boundary receives a structured 1 nm first row. On `rit_advcmos100`, current spread across process meshes dropped from up to 20 % down to $\le 3\%$ (though halving the first row to 0.5 nm still lowered NMOS current by 7 to 9 %; after v0.6.0 its first row is 0.2 nm, see [Meshing](meshing.md#the-first-row-follows-the-channel-doping)). On RIT Sub-CMOS PMOS (where a buried-channel boron threshold implant shifts $V_t$ by $\ge 70\,\text{mV}$ per $10^{11}\,\text{cm}^{-2}$), switching to `method keep.grid` with a single explicit `regrid` after field oxidation reduced PMOS $V_t$ grid spread from 86 / 62 mV down to 33 / 20 mV at 1 / 2 µm (see [Meshing Strategy](meshing.md#keep-the-grid-method-keepgrid)).

## 10. Silicides and Schottky Contacts

All five silicide materials ($\text{TiSi}_2$, $\text{CoSi}$, $\text{CoSi}_2$, $\text{NiSi}$, and $\text{NiSi}_2$) and Genius's unified Schottky-tunneling and resistive-silicide models were benchmarked against published growth kinetics, dopant redistribution, diode $I$–$V$/$C$–$V$, and specific contact-resistivity measurements (`suprem4/doc/silicide_literature_validation_20261230.md`, `suprem4/tests/run_silicide_cosi2_nisi2.py`, and `suprem4/tests/test_genius_silicides.py`).

| Domain | Benchmark | Literature | Bird's Beak TCAD | Status |
|---|---|---|---|---|
| **$\text{TiSi}_2$ growth** | Amorphous Si, 475–550 °C (Hung 1983, 11 pts) | 26–73 nm | 0.94–1.00× | Fitted (source of diffusivity) |
| **$\text{TiSi}_2$ stoichiometry** | Full reaction from 20 nm Ti (Ravindra 1993) | 48.8 nm | 48.5 nm | Good (blind) |
| **$\text{TiSi}_2$ sheet resistance** | UCB CMOS161 (30 nm Ti, 650 °C 15 s, 25.5 nm) | $<10\,\Omega/\text{sq}$ | $6.3\,\Omega/\text{sq}$ | Good (blind) |
| **$\text{CoSi}_2$ growth** | 2-step 550 °C + strip + 700 °C, 15 nm Co | ~53 nm (full) | 52.5 nm | Good |
| **$\text{CoSi}_2$ ramp** | 2 °C/min ramp: 10 / 50 / 90 % (Comrie 2013) | 532 / 548 / 578 °C | 522 / 551 / 575 °C | Nucleation onset fitted |
| **$\text{NiSi}$ ramp** | 2 °C/min ramp: 50 % grown (Demeulemeester 2013) | 366 °C | 366 °C | Rate fitted |
| **$\text{NiSi}_2$ thin-film & nucleation** | 3 nm Ni (500 °C 60 s) / 1 s at 800 °C | $\text{NiSi}_2$ / stays $\text{NiSi}$ | $\text{NiSi}_2$ / stays $\text{NiSi}$ | Nucleation fitted |
| **Dopants ($\text{CoSi}_2$, $\text{NiSi}$)** | B in Si under $\text{CoSi}_2$ (900 °C 30 s, ERL-96-36) / As push-out at $\text{NiSi}$ (Hoummada 2006) | $2.6\text{–}3.8\times 10^{14}\,\text{cm}^{-2}$ / SIMS | $1.3\times 10^{14}\,\text{cm}^{-2}$ / within 2× rms | B 2–3× low (implant tail); As push-out fitted |
| **$\text{CoSi}_2$/n-Si diode** | 0.1 V forward / 0.1 V reverse, 290 K (Spraggs 1993) | $2.65\times 10^{-3}$ / $6.3\text{–}7.2\times 10^{-5}\,\text{A/cm}^2$ | $2.60\times 10^{-3}$ / $5.4\times 10^{-5}\,\text{A/cm}^2$ | Good (−2 % fwd, blind) |
| **$\text{CoSi}_2$/n-Si $C$–$V$** | Built-in voltage from `ACSWEEP` ($\phi_{Bn}=0.64\,\text{eV}$) | 0.353–0.380 V | 0.363 V | Good (blind); AC KCL $<10^{-7}$ at $10^{19}\,\text{cm}^{-3}$ |
| **$\text{NiSi}$/p⁺ Si contact** | $6\times 10^{18}$ to $3\times 10^{20}\,\text{cm}^{-3}$ (Stavitski 2008) | $1.5\times 10^{-5}$ to $5\times 10^{-9}\,\Omega\cdot\text{cm}^2$ | Within 1.0–2.8× | Hole mass `0.16` chosen on these data |
| **$\text{NiSi}$/n⁺ Si contact** | $1.2\times 10^{19}$ to $1.9\times 10^{20}\,\text{cm}^{-3}$ (Stavitski 2008) | $4\times 10^{-6}$ to $2\times 10^{-9}\,\Omega\cdot\text{cm}^2$ | 5–83× high (uniform 0.65 eV) | Blind; ~80 meV offset (possible interface pile-up) |
| **$\text{TiSi}_2$ contact resistivity** | n⁺ $3\times 10^{20}$ (2025 CBKR) / n⁺, p⁺ $10^{20}$ (Taur 1987) | $1.1\text{–}1.5\times 10^{-8}$ / $3\times 10^{-7}$, $10^{-6}\,\Omega\cdot\text{cm}^2$ | $8.5\times 10^{-9}$ / $5.6\times 10^{-8}$, $7.8\times 10^{-8}\,\Omega\cdot\text{cm}^2$ | Good at $3\times 10^{20}$; 5× / 13× low at $10^{20}$ (blind) |

**End-to-end CMOS flow checks:** All shipped TiSi₂ CMOS flows (`ucbcmos161_1d`, `ucbcmos161`, `ucbcmos180`, `ucbcmos180_sti`, and `rit_advcmos100`) run cleanly with zero leftover Ti and unchanged calibrated thicknesses (25.5 nm for the 650 °C / 15 s UCB flows, 22.8 nm for the 700 °C / 5 s RIT flow). Enabling `silicide_resistive=on` matches the ideal-electrode $I$–$V$ and $C$–$V$ characteristics within $\le 0.3\%$ (reflecting the real ~6 Ω/sq silicide sheet resistance on `rit_advcmos100`) on both directly exposed silicide flows (`ucbcmos161`) and buried-gate ILD flows (`rit_advcmos100`).

**Known model limits:**

- $\text{TiSi}_2$ does not model the C49→C54 phase transformation (resistivity defaults to C54), high-temperature agglomeration above ~850 °C, or slower growth on heavily boron-doped silicon.
- $\text{NiSi}_2$ defaults to Si(111) (`WorkFunction=4.83`); on Si(100), set `WorkFunction=4.71` or simulated currents will be ~100× too low.
- $\text{CoSi}$'s growth prefactor is only lower-bounded and its 0.68 eV barrier is an unchecked handbook value; dopant diffusivities in $\text{CoSi}$, $\text{NiSi}$, and $\text{NiSi}_2$ are estimates.
- Snowplow push-out (7 nm decay length) was calibrated only on As in $\text{NiSi}$ and reused for other dopants and Co silicides.

## 11. Tunneling in Junctions

### Local models

`physics tat=hurkx` (Hurkx 1992) against published diode currents. "Fitted" values were adjusted to that data set; "predicted" ones were not. Details: `suprem4/doc/tat_leakage_20261231.md`; test: `suprem4/tests/test_genius_leakage.py`.

| Data | Simulated / measured | Status |
|---|---|---|
| Reverse diode, 295 K, 0.1–1.9 V (Klaassen 1991, Fig. 4) | 0.93–1.07 | Fitted (doping, lifetime) |
| Same diode, 311–392 K, 0.1–1.9 V | mean 0.96–1.02, range 0.66–1.22 | Predicted; too low at 0.1 V |
| Same diode, 295 K, 3.3 V, with `bbt=hurkx` / `bbt=local` | 0.28 / 0.96 | Predicted; `bbt=hurkx` too low |
| Reverse diode, 0.7–5 V, stated doping $2.5\times10^{17}$ (arXiv:1712.03011, AB5) | 0.34 at 5 V | Lifetime fitted; too low above 2 V |
| Same diode with doping $3.5\times10^{17}$, impact ionization on | 0.88–1.11 | Fitted (doping, lifetime) |
| Diodes at $1.5$ and $3.6\times10^{18}$ (same paper, AB3, AB1), with band-to-band tunneling | up to 2200 and 13 times (`bbt=hurkx`), 35000 and 8200 times (`bbt=local`) too high | **Fails**: default band-to-band constants with an abrupt junction |

Without tunneling, SRH alone is 10 to over 100 times too low on the 295 K diode.

### Tunneling along a path

`physics bbt=nonlocal tat=nonlocal`. No tunneling constant was fitted; the doping and lifetimes of the two Klaassen diodes were fitted earlier, with the local model (295 K below 1.9 V, 294 K below 0.4 V). Details: `suprem4/doc/nonlocal_tunneling_20261231.md`; test: `suprem4/tests/test_genius_nonlocal_tunneling.py`.

| Check | Simulated / measured (or theory) | Status |
|---|---|---|
| Kane's formula in a uniform field, 1–4 MV/cm | 0.993–1.004 | Theory |
| Reverse diode, 295–392 K, 1.1–3.3 V (Klaassen 1991, Fig. 4) | 0.57–1.26 | Predicted above 1.9 V |
| Same diode at 3.3 V, `bbt=local bbt_constants=indirect` | 1.11–1.26 | Predicted |
| Forward diode, 294 K, 0.1–0.6 V (Fig. 3) | 0.52–0.91 | Doping and lifetime fitted with the local model |
| Same diode at 96 K, 0.4–0.6 V | 0.05–0.21 | Predicted, **too low**; `tat=hurkx` does not solve |
| Reverse diode, 1–5 V, stated doping $2.5\times10^{17}$ (arXiv:1712.03011, AB5) | 1.1–0.25 | Lifetime fitted |
| Diodes at $1.5$ and $3.6\times10^{18}$ (same paper, AB3, AB1) | up to 1000 and 39 times too high | **Fails** with an abrupt junction; the real profile is not published |
| Silicon tunnel transistor: best swing | 46 mV/decade (thermal limit: 60) | No measurement compared |

## 12. Gate Tunneling

`physics gate_tunneling=direct` against published currents through $\text{SiO}_2$. One factor was fitted (0.46 on the hole current); the tunneling mass and gap were chosen once for all oxides with these data in view. Details: `suprem4/doc/gate_tunneling_validation.md`; test: `suprem4/tests/test_genius_gate_current.py`.

| Data | Oxide | Simulated / measured |
|---|---|---|
| Electrons, NMOS inversion, 1–2.4 V (N. Yang 1999) | 1.46–2.0 nm | 0.45–1.02 |
| Electrons, accumulation, 2–5 MV/cm (Wu 1999) | 2.5 nm | 0.95–1.75 |
| Electrons, 9 MV/cm (Nagano 1994) | 5.26 nm | 1.46 (`fn`: 1.44) |
| Holes, PMOS inversion, 1–2.5 V (K.-N. Yang 2000) | 1.85 and 2.16 nm | 0.48–1.96 |
| Valence electrons of the gate, 2–2.5 V (K.-N. Yang 2000) | 1.85 and 2.16 nm | 0.22–1.28 |
| Electrons, a second laboratory (Register 1999) | 2.2 and 2.5 nm | 0.18–0.94 |
| Electrons (Nagano 1994) | 3.25 nm | **0.013–0.1: fails** |
| Holes, PMOS inversion, below 1 V | 1.85 and 2.16 nm | **up to 25: fails** |
| Holes, 1–1.5 V, not used in the fit | 1.23 nm | **3.1–5.2: too high** |

v0.6.0 was 18 to 47 times too high on the first data set, and gave no current for polysilicon gates. Hot-carrier gate current, $\text{HfO}_2$, and nitride have not been compared with measurements.

## 13. Density Gradient

`physics quantum=on` in 2D MOS capacitors against a Schrödinger–Poisson solution, nothing fitted: the gate voltage needed beyond the classical solution at the same electron density. Details: `suprem4/doc/density_gradient_2d_20261231.md`; test: `suprem4/tests/test_genius_quantum_mos.py`.

| Channel doping, oxide | Electrons (cm⁻²) | Schrödinger–Poisson | `quantum=on` | `vandort=on` |
|---|---|---|---|---|
| $10^{17}$, 1.5 nm | $10^{12}$ / $10^{13}$ | 43 / 131 mV | 44 / 135 mV | 51 / 157 mV |
| $5\times10^{17}$, 3 nm | $10^{12}$ / $10^{13}$ | 75 / 148 mV | 73 / 151 mV | 88 / 189 mV |
| $2\times10^{18}$, 3 nm | $10^{12}$ / $10^{13}$ | 138 / 188 mV | 137 / 191 mV | 152 / 264 mV |

- These are values on 0.1 nm rows. On a 1 nm first row, the standard at light doping, the van Dort shift is smaller (92 instead of 189 mV at $10^{13}\,\text{cm}^{-2}$ in the second case), so devices with `quantum=` get 0.25 nm rows.
- Processed 0.4 µm (UCB CMOS 161) and 0.13 µm (RIT 100 nm) transistors, NMOS and PMOS, solve without step cuts. On 0.25 nm rows their currents are within 1 % of those on 0.1 nm rows. Classical and van Dort currents on the 0.13 µm NMOS still fall by 5 to 8 % with that last refinement.
- **Not verified:** the voltage shift of holes, and transistor currents against measurements. The shipped decks were calibrated with `vandort=on` or classical models; with `quantum=on` the 0.13 µm NMOS carries 0.4 times its calibrated classical saturation current.

## 14. Self-Heating and Tests in Time

`physics self_heating=`, `test transient`, `test see`, `test optical` and `test inverter` have **not been compared with measurements**. They were checked against conservation laws, analytic values, and other solutions. Details: `suprem4/doc/genius_thermal_transient_20261231.md`; test: `suprem4/tests/test_genius_thermal_transient.py`.

| Check | Expected | Simulated |
|---|---|---|
| Backside temperature rise, $P \cdot R_{th}$ | 17.369 K | 17.369 K |
| Current long after a voltage edge over the DC current | 1 | 1.00000 |
| Sum of all terminal currents over the largest, during a pulse / a strike | 0 | 5e-11 / 2e-8 |
| Charge created by a strike over LET · length / 3.6 eV | 1 | 1.0001 |
| Charge collected, two choices of time step | equal | 0.9708 / 0.9708 |
| Inverter output against its load line | equal | within 1 µV |
| The same transistor in 2D and 3D: temperature rise | equal | 29.8 K / 29.4 K |
| The same transistor in 2D and 3D: gate charge | equal | 5.231 / 5.227 fC/µm |

## 15. Traps, Hysteresis and Ageing

Traps and hysteresis agree with theory and have not been compared with measurements. The ageing laws were fitted to published samples, which differ widely from one laboratory to the next: use your own constants for a real process. Details: `suprem4/doc/traps_reliability_20261231.md`; test: `suprem4/tests/test_genius_traps_reliability.py`.

| Check | Expected | Simulated |
|---|---|---|
| Charge of a trap level, at equilibrium and forward bias | Fermi, Shockley–Read–Hall | within 0.12 % of the density |
| Rate of emptying / filling over theory | 1 | 1.0000 / 0.995–0.999 |
| Hysteresis window of $5\times10^{11}$ cm⁻² traps in 5 nm oxide: slow, middling, fast gate | 0, 116 mV, falling | 0.1, 115, 25 mV |
| $V_T$ shift of $1.34\times10^{11}$ cm⁻² fixed charge, negative stress | −31.1 mV | −30.9 mV |
| $V_T$ shift of $1.40\times10^{11}$ cm⁻² trapped electrons, positive stress | +32.4 mV | +32.2 mV |
| Oxide field of 6 nm equivalent oxide, as SiO2/HfO2 and as SiO2 | equal | 6.589 / 6.589 MV/cm |

| Comparison with measurements | Kind | Result |
|---|---|---|
| Negative bias stress, six sets on 2.2–2.7 nm oxide | fitted | rms factor 1.8; single sets 0.5 to 3.8 times the measurement |
| Hot-carrier loss of saturation current, 0.7 µm NMOS, 10 stresses | fitted | rms factor 1.19; growth from 5.5 to 7.5 V 3.6 times, as measured |
| Mobility lost to new interface traps, one NMOS (`IALM`) | fitted | within 3 % at five carrier densities, 18 % at the lowest |
| The same technology at 0.8 µm | blind | right on average, rms factor 1.22 |
| Another technology, 8 nm oxide | constants blind; the form of the law was chosen knowing it | **1.0 to 1.9 times the measurement** |
| A third technology, 17.5 nm oxide, 0.8 µm, 1000 s and more | blind | **0.2 to 0.4 of the measured loss** |
| Oxide life, 22 nm oxide at 125–400 °C | fitted | rms factor 1.8 (E model), 2.2 (1/E model) |
| Oxide life, second laboratory at 25–200 °C | blind | 6 times (E) and 4 times (1/E) shorter than measured; scatter factor 3 and 10 |
