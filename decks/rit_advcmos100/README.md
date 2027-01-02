# RIT 100 nm Advanced CMOS

One mask-driven process deck for the NMOS and PMOS of C. K. Amareshbabu, *Modeling, Simulation and Fabrication of 100 nm ($L_{\text{eff}}$) High Performance CMOS Devices* (RIT MS thesis, 2014; `process_flows/RIT/100nm-cmos/Modeling Simulation and Fabrication of 100 nm (Leff) High Perfor.pdf`).

**This example reproduces a simulation, not a measured wafer.** The thesis simulated the process with Athena and the transistors with Atlas; its fabricated wafers leaked too much through the gate to give transistor data. SUPREM-IV and Genius are therefore set to the models and default parameters of Athena and Atlas. These are not the calibrated settings of the other examples, so do not use this deck to predict a real wafer.

- **Technology:** 430 Å pad oxide, retrograde wells (p-well B 7e13 / 1e14, n-well P 2e13 / 7e13), 3 nm deposited oxynitride gate dielectric, 250 nm poly gate (125 nm drawn), 250 Å deposited re-oxidation oxide with 15 min at 1000 °C, As/BF₂ extensions, 250 nm nitride spacers, P/BF₂ source/drain, 1050 °C spike anneal, titanium salicide, 300 nm TEOS and 300 nm aluminum.
- **Devices in `layout/devices.json`:** `nmos`, `pmos` (125 nm drawn poly, the defaults) and the long-channel `nmos_l1`, `pmos_l1` (1 µm).
- **Reference data (`reference/rit_advcmos100.json`):** the items named `thesis_…` are the ones used here, at 1.2 V. The others come from RIT's slides of the same process (`RIT_100nm_AdvCmosProcessSimulation.pdf`: 1.5 V, other well doses, other thresholds) and are kept for information.

## Results against the thesis

Everything here is a comparison of two simulations: SUPREM-IV and Genius against Athena and Atlas, with the same process and the same model parameters. Nothing was adjusted to the thresholds or currents.

| At 1.2 V | NMOS, thesis | NMOS, here | PMOS, thesis | PMOS, here |
|---|---|---|---|---|
| Threshold (V) | 0.492 (text: 0.479) | 0.478 | −0.586 (text: −0.58) | −0.602 |
| Current at 0.1 V on the drain (µA/µm) | 77 | 79 | 17.5 | 23.2 |
| Drive current (µA/µm) | 299 | 288 | 62 | 73 |
| Subthreshold swing (mV/dec) | 80 | 78 | 80 | 80 |
| DIBL (mV/V) | 2.9 | 3.4 | 4.1 | 3.8 |
| Extension junction (nm) | 40 to 46 | 36 | 50 to 58 | 52 |
| Source/drain junction (nm) | 102 to 109 | 75 | 85 to 92 | 87 |

These values are from v0.6.0. After it, the surface mesh follows the channel doping (0.2 nm in place of 1 nm): the NMOS
drive current falls by 15 % and its threshold rises by 20 mV, the PMOS current falls by about 10 %. Not fitted again.

The thesis values are read from its curves. Its Table 2 gives swings of 108 and 96 mV/dec, which its own curves do not show. Its cross-sections show the junctions 6 to 8 nm deeper than its line plots, so both values are given.

- **NMOS: the threshold agrees and the drive current is 4 % low.** Our arsenic extensions end about 6 nm further from the middle of the gate on each side. With their edges where the thesis has them, this transistor gives 315 µA/µm, 5 % above the thesis.
- **PMOS: the threshold agrees, the drive current is 19 % high.** About half of that is the position of the boron extensions, which reach 3 nm further under the gate than the thesis' do: with their edges at the thesis' position it gives 68 µA/µm, 10 % high. The rest is not explained.
- **NMOS source/drain: too shallow,** 75 nm against 102 to 109 nm, cause not known. It does not change the current.
- **Channelling:** the thesis uses Athena's Monte Carlo implants in crystalline silicon, this deck implant tables. For the four well implants it sets `dechannel=false`, so the oxide above the silicon takes no ions out of the channels: SUPREM-IV's default estimate puts the 45 keV boron shallower than TRIM does for silicon without any channels. For the extensions and the source/drain the default is right: their junctions after the implant agree with the thesis' cross-sections (28 to 30 nm). The switch was chosen after looking at the thesis' profiles, so the better NMOS is not a blind prediction.
- **Mobility:** the deck uses Atlas' version of the Lombardi (CVT) model: the electric field at each point (`ESurface=false`; Genius' default is an average field at the gate dielectric) and Atlas' hole formula. It raised the drive current from 248 to 282 µA/µm (NMOS) and from 70 to 75 (PMOS). It follows the Atlas manual and was also chosen after a first comparison; it moves the PMOS away from the thesis.

The report shows all 17 line profiles of the thesis next to ours, and a section *What we learned* with the tests behind these statements.

## How to run in Bird's Beak TCAD Wafer Fab

1. Choose **Examples → RIT 100 nm Advanced CMOS**: `process.in` opens with `nmos` and `pmos` selected.
2. Click **▶ Run wafers**: each device runs the SUPREM-IV process and the Genius tests of `genius/<nmos|pmos>.inp`.
3. Click **📄 Report** for the HTML report (pre-built copy at `docs/examples/rit_advcmos100.html`).

## Model notes

- **Process, Athena's models:** `method full.cpl` with Athena's default coefficients (Athena User's Manual, Appendix B). SUPREM-IV's activation kinetics, polysilicon activation limits and interstitial traps are switched off, because Athena does not use them by default. There is no implant damage on the wells' retrograde implants, the extensions and the source/drain, as in the thesis appendix, so there is no transient enhanced diffusion.
- **Implants:** dual-Pearson tables, with `dechannel=false` on the four well implants (see *Channelling* above and `suprem4/doc/dual_pearson.md`). Athena treats silicon as crystalline in every implant unless told otherwise.
- **One number is read from the thesis results:** the boron solubility at 700 °C (1.4e19 cm⁻³), from the flat tops of its p⁺ profiles. The manual's table starts at 800 °C.
- **Implant beam:** the thesis simulates half a transistor with one tilted beam and mirrors it, so on both sides the beam points at the gate. The layout has the select windows cut at the gate centre (`NSEL_S`, `NSEL_D`, `PSEL_S`, `PSEL_D`), and the deck implants each half from its own side. These are a simulation aid, not masks of the process.
- **Re-oxidation anneal:** the thesis' PMOS deck ramps from and to 800 °C, its NMOS deck does not. The re-oxidation step has two splits, `no_ramps` and `ramps`, and the saved design (`process.fab.json`) prunes the other one, so each device runs its own thesis version. To try the other combination, put the pruned wafers back in the **DOE** panel.
- **Device, Atlas' models** (`models cvt srh`): Lombardi CVT mobility with Atlas' field and hole formula, Boltzmann statistics, SRH only, no band-gap narrowing, $Q_f = 3\times 10^{11}\text{ cm}^{-2}$, gates at 4.17 and 5.25 eV, and Atlas' silicon (1.08 eV, permittivity 11.8) and oxynitride (permittivity 7.5). The `MODEL` and `PMI` cards in `genius/*.inp` set these; they replace the exporter's 6.5 for oxynitride.

## Files

- `process.in` — the mask deck with `#|` report annotations.
- `process.fab.json` — the saved design: devices and the re-oxidation split of each.
- `genius/nmos.inp`, `genius/pmos.inp` — Genius input.
- `layout/rit_advcmos100.gds`, `layout/devices.json`, `layout/make_layout.py` — layout and device cuts.
- `reference/boron_implant_study.png`, `.csv` — the boron implant calculated five ways, against the thesis (figure and numbers of the report).
- `reference/junctions.png` — the junction lines of the thesis' cross-sections on top of ours, before and after the spike anneal.
- `reference/rit_advcmos100.json`, `reference/digitize_raster.json` — reference data and the digitizer spec that extracts it.
