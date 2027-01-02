# Example Flows

Bird's Beak TCAD ships with **thirteen mask-driven technology projects** under `decks/`. They are listed in `decks/examples.json` in the exact order shown in Wafer Fab's **Examples…** menu (other folders under `decks/` are internal working decks and do not ship). This chapter summarizes each project: its technology scope, device definitions, calibration status, and known discrepancies so you can pick the right starting point for your own process or benchmark.

The thirteen flows fall into two tiers:

- **Supported (4 flows):** `ucbcmos161_1d`, `ucbcmos161`, `rit_subcmos2014`, and `rit_pmos150`. These are maintained flows compared against measured wafer data. All four were run from start to end with v0.7. They are not re-run for every release, so a report can come from an earlier version.
- **Unsupported / Experimental (9 flows):** `ucbcmos180`, `rit_advcmos100`, `rit_siog_tft` (interface traps and charge are fitted to the measured PFET), `rit_advcmos2014` (lacks measured electrical data to compare with), `ucbcmos180_sti` (experimental STI split with no separate measured STI electrical curves), and all four 2.5D/3D decks (`ucbcmos161_3d`, `rit_finfet10nm`, `polito_finfet5nm`, `polito_nanosheet14nm`).

Every project uses the same layout: a single mask-driven `process.in` (SUPREM-IV or `process3d`), one or more Genius input files under `genius/` (see [Device Genius files](device-simulation.md#device-genius-files)), a GDS layout and device map under `layout/`, and provenance-labeled reference data in `reference/<flow>.json`.

## Running an Example in Wafer Fab

All thirteen flows run directly in **Bird's Beak TCAD Wafer Fab** (`tcad-fab`):

1. Launch **Bird's Beak TCAD Wafer Fab** (`tcad-fab`).
2. Click **Examples…** in the top bar and select a flow. Wafer Fab copies it into your projects folder and opens `process.in` with the layout's default devices selected.
3. Open the DOE panel (`⚙`) and inspect **Devices (mask sets)**. Toggle device chips on or off for a faster first run, or click **Devices…** to inspect the GDS cells and 1D/2D/2.5D/3D cut or window definitions.
4. Under **Runs in parallel**, set **Workers** to match your CPU cores and click **▶ Run wafers**. Shared upstream process steps run once, wafers branch where their masks differ, and each device's Genius tests run in parallel.
5. Click **📄 Report** in the top bar to regenerate the self-contained HTML engineering report.

Each HTML report follows the same structure: the purpose and source document of the flow, the process-flow summary table and model overrides, one section per process step (pairing the recipe specification and page number with simulated cross-sections), and finally the electrical curves and a scorecard against reference data. Because the narrative lives inside `process.in` as `#|` notes beside the cards, editing a deck and rebuilding the report keeps the documentation and simulation in sync.

!!! tip "Fast electrical iteration"
    To change an electrical sweep, mobility parameter, or contact resistance without rerunning SUPREM-IV, switch to the **Electrical** tab (or edit `genius/<device>.inp`) and click **▶ Run wafers**. Wafer Fab reuses the cached process structure and executes only the modified Genius tests.

---

## Supported Examples

### 1. UCB CMOS 161 1D (Calibration Columns)

- **Deck:** `decks/ucbcmos161_1d/process.in`; **Genius file:** `genius/nmos_cap.inp` (quasi-static $C$–$V$)
- **Source:** `process_flows/UCB/cmos161/baselinerptIV.pdf` (UCB/ERL M05/15)
- **Devices:** Four default 1D vertical columns: `nmos_cap` (NMOS channel SRP and MOS gate capacitor), `pmos_channel` (PMOS channel SRP and n-well sheet resistance), `nmos_sd` (NMOS source/drain SRP), and `pmos_sd` (PMOS source/drain SRP)
- **Highlights:** Fast 1D calibration companion to `ucbcmos161`. It runs in under a minute, letting you verify SRP doping profiles, sheet resistances, and gate $C$–$V$ before committing to 2D MOSFET runtimes. No pre-built HTML report ships with this flow; click **📄 Report** after a run to generate one.

### 2. UCB CMOS 161 (0.35 µm Measured CMOS Benchmark)

- **Step-by-step GUI Walkthrough:** [Building UCB CMOS161 (NMOS $L = 0.4\,\mu\text{m}$) from Scratch in `tcad-fab`](ucb161-gui-walkthrough.md)
- **Deck:** `decks/ucbcmos161/process.in`; **Genius files:** `genius/<device>.inp` for each transistor (contact resistance, body-effect potential `phi_b`, and constant-current $V_T$ criterion differ by type and length) and `genius/nmos_cap.inp` ($C$–$V$); the `*_sd` monitors are process-only
- **Source:** `process_flows/UCB/cmos161/baselinerptIV.pdf` (UCB/ERL M05/15, Appendix B run sheet and Appendix C masks)
- **Devices:** Nine default devices: 2D NMOS and PMOS transistors at $L = 0.4, 1.0, 2.0\,\mu\text{m}$ (`nmos_l04`/`l1`/`l2`, `pmos_l04`/`l1`/`l2`), the 1D MOS gate capacitor (`nmos_cap`), and 1D S/D monitor columns (`nmos_sd`, `pmos_sd`). Optional width cuts (`nmos_l2_zy`, `nmos_l2_sd_zy`), a 2.5D device (`nmos_l2_25d`), and a 3D window (`nmos_l2_3d`) are also defined in `layout/devices.json` (disabled by default).
- **Highlights:** Primary physical calibration benchmark comparing Bird's Beak TCAD against **measured** SRP doping profiles, quasi-static gate $C$–$V$, sheet resistances, multi-$V_{BS}$ $I_D$–$V_G$, $I_D$–$V_D$, $V_t(L)$ roll-off, Table 8 parameters, and UCB's Appendix F BSIM3v3 SPICE card, alongside UCB's own TSUPREM-4 and MEDICI reference curves. See [Model Validation](validation.md) for current v0.7 errors and what was fitted versus checked.
- **Shipped HTML Report:** [UCB CMOS 161 Report](examples/ucbcmos161.html)

### 3. RIT Sub-CMOS 2014 (1.0 µm Twin-Well LOCOS CMOS)

- **Deck:** `decks/rit_subcmos2014/process.in`; **Genius files:** `genius/nmos.inp`, `genius/pmos.inp` (shared across both gate lengths)
- **Source:** `process_flows/RIT/subu-cmos/SubCmos2014_0p5um.pdf` and `CMOSTestingJohnGalt1.pdf` (Prof. Lynn Fuller, RIT; $\lambda = 0.5\,\mu\text{m}$, $L_{\min} = 1.0\,\mu\text{m}$)
- **Devices:** `nmos_l2`, `pmos_l2` ($L = 2.0\,\mu\text{m}$, default, matching the measured John Galt test chip), plus optional `nmos`, `pmos` ($L = 1.0\,\mu\text{m}$). The compact 17 µm cut preserves the John Galt 4 µm contact-to-gate spacing with a backside body contact.
- **Highlights:** Self-aligned twin-well CMOS with LOCOS field oxidation (`oxide stress.dep=false`), channel-stop implant, n+ polysilicon gate for both NMOS and PMOS, LDD, oxide spacers, S/D anneal, and first aluminum (`contact_res=3200` Ω·µm per side for bare Al contacts without silicide). The deck runs the recipe of measured John Galt lot F080729 (the earlier 35 keV, $2\times 10^{13}\,\text{cm}^{-2}$ boron p-well implant and no PMOS threshold adjust), compared against its measured transistors (pp. 25–30) and RIT's process targets (p. 11). On NMOS, $V_T$ is 0.744 V against 0.75 V measured and drive current is 106.6 µA/µm against 111 µA/µm; interface charge (`qf=8.5e10`, `nint=6e11`) and series resistance are fitted to this device. **Not matched:** the PMOS is not fitted. Its threshold-adjust mask on the measured lot was fabricated incorrectly, so it serves only as a check ($V_T = -1.43$ V against $-2.0$ V measured; 49 µA/µm against 33 µA/µm).
- **Shipped HTML Report:** [RIT Sub-CMOS 2014 Report](examples/rit_subcmos2014.html)

### 4. RIT PMOS150 (Metal-Gate PMOS)

- **Deck:** `decks/rit_pmos150/process.in`; **Genius file:** `genius/pmos.inp`
- **Source:** `process_flows/RIT/metal-gate-pmos/PMOS150.pdf` and `SHORT_CAD_PMOS150.pdf` (Prof. Lynn Fuller, RIT)
- **Device:** `pmos_l20` (the measured $200 \times 20\,\mu\text{m}$ transistor)
- **Highlights:** Four-mask aluminum-gate PMOS flow demonstrating native continuous furnace ramps (recipes 406, 341, and 270), an aluminum gate work function (`4.25 eV`), digitized **measured** $I_D$–$V_D$ and $I_D$–$V_G$ curves (p. 76), furnace oxide thickness targets, and RIT's Athena S/D profile (p. 56). Calibrated to the measured transistor: $V_T$ is $-1.064$ V against $-1.079$ V measured, and the drain current is between 8 % below and 4 % above the measured curves (mean at each $V_G$ from $-2$ to $-10$ V). The gate oxide meets its 700 Å target after extending the recipe 270 dry oxidation soak from 90 to 97.5 min. Since v0.48 the wet oxidation rate is fitted to other RIT oxides, and the masking oxide is at its target (+0.4 %), the field oxide 6 % and the oxide over the source/drain 17 % below theirs. The deck retains its own OED parameters (`theta.0=0.35`, `theta.E=0.5481`) during the wet drive-in.
- **Shipped HTML Report:** [RIT PMOS150 Report](examples/rit_pmos150.html)

---

## Unsupported / Experimental Examples

### 5. UCB CMOS180 (0.35 µm LOCOS Baseline)

- **Deck:** `decks/ucbcmos180/process.in`; **Genius files:** `genius/nmos.inp`, `genius/pmos.inp` (`IALM`, `vandort=on`, `poly_depletion=on`)
- **Source:** `process_flows/UCB/cmos180/EECS-2008-168.pdf` (L. Petho, A. Pongracz, *0.35 µm CMOS Process on Six-Inch Wafers, Baseline Report VI (CMOS180)*, UCB/EECS-2008-168, Dec. 2008)
- **Devices:** `nmos_l03`, `pmos_l03` ($W/L = 2.5/0.30\,\mu\text{m}$ drawn, default, matching Table 6 and Figs. 5–8), plus optional `nmos_l1`, `pmos_l1` ($L = 1.0\,\mu\text{m}$)
- **Highlights:** Twin-well, dual-poly, Ti-silicided LOCOS CMOS flow carrying over CMOS161's process and mobility settings (`nint=3e11`, electrical width, and extra series resistance added to CMOS180's contact resistance: `contact_res=540` / `546` Ω·µm). The drawn 0.30 µm gate is simulated at 0.40 µm (`grow=0.05` on `POLY`), inferred from UCB's SEM photos and measured electrical curves rather than reported directly. Because the measured curves guided the gate-length choice, treat this as a cross-process transfer check rather than a blind test. See [Model Validation](validation.md) for current v0.5 numbers.
- **Shipped HTML Report:** [UCB CMOS180 LOCOS Report](examples/ucbcmos180.html)

### 6. RIT 100 nm Advanced CMOS (Retrograde-Well Oxynitride CMOS)

- **Deck:** `decks/rit_advcmos100/process.in`; **Genius files:** `genius/nmos.inp`, `genius/pmos.inp` ($V_{DD} = 1.2\text{ V}$, $Q_f = 3\times 10^{11}\text{ cm}^{-2}$, Lombardi CVT mobility)
- **Source:** `process_flows/RIT/100nm-cmos/Modeling Simulation and Fabrication of 100 nm (Leff) High Perfor.pdf` (C. K. Amareshbabu, *Modeling, Simulation and Fabrication of 100 nm ($L_{\text{eff}}$) High Performance CMOS Devices*, M.S. thesis, RIT, 2014)
- **Devices:** `nmos`, `pmos` ($L_{\text{poly}} = 125\text{ nm}$, default) and optional long-channel `nmos_l1`, `pmos_l1` ($1.0\,\mu\text{m}$)
- **Highlights:** Retrograde wells, 3 nm deposited oxynitride gate dielectric, 250 nm nitride spacers, a 1050 °C spike anneal, and titanium salicide. **This deck reproduces a simulation, not a measured wafer:** SUPREM-IV and Genius are configured to mirror the default models and parameters of Athena and Atlas, so do not copy these settings to predict real silicon. Only the boron solid solubility at 700 °C is read from the thesis plots. On NMOS, $V_T$ is $0.478$ V (thesis: 0.479 V in text, 0.492 V from its curve) and drive current is 288 µA/µm at 1.2 V (thesis: 299 µA/µm). On PMOS, $V_T$ is $-0.602$ V (thesis: $-0.58$ V, $-0.586$ V) and drive current is 73 µA/µm (thesis: 62 µA/µm). These values are from v0.6.0. The finer surface mesh that came after it lowers the NMOS drive current by 15 % and raises its $V_T$ by 20 mV, away from the thesis; the PMOS current falls by about 10 %, towards it. The example has not been fitted again. **Not matched:** PMOS drive current is 19 % high (roughly half due to boron extensions reaching 3 nm further under the gate), and NMOS source/drain junctions are too shallow (75 nm vs. 102–109 nm in the thesis). The report overlays all 17 thesis doping line profiles alongside simulation.
- **Shipped HTML Report:** [RIT 100 nm Advanced CMOS Report](examples/rit_advcmos100.html)

### 7. RIT SiOG (Silicon-on-Glass TFTs)

- **Deck:** `decks/rit_siog_tft/process.in`; **Genius files:** `genius/nfet.inp`, `genius/pfet.inp`
- **Source:** C. J. Nassar, *Compact modeling of thin-film silicon transistors fabricated on glass*, Ph.D. dissertation, RIT (2011), supplemented by R. D. Rettmann, M.S. thesis, RIT (2011), Lot 28 traveler for omitted process details
- **Devices:** Inversion-mode NFETs (`nfet_l4`–`nfet_l24`) and accumulation-mode PFETs (`pfet_l4`–`pfet_l24`, p+ source/drain in the p-type film) with $W = 24\,\mu\text{m}$ and $L = 4, 6, 12, 24\,\mu\text{m}$. Defaults are `nfet_l12` and `pfet_l12` ($L = 12\,\mu\text{m}$, matching the measured PFET). Kelvin force/sense fingers are tied together using Genius multi-label contact syntax (`Label=source+source_k`, `Label=drain+drain_k`).
- **Highlights:** 200 nm single-crystal silicon film bonded to glass with no thermal step above 600 °C: deposited 50 nm gate oxide, sputtered molybdenum gate (`4.6 eV`), and P / F + B source/drain implants activated by solid-phase epitaxial regrowth (SRIM implant damage tables and Olson–Roth regrowth). Interface traps (`dit=1e12`), fixed charge (`qf=-2.5e10`), and interface scattering charge (`nint=4e12`, with `ACC.COUL=1` and `ACC.SR=1`) are all fitted to the measured PFET at $V_D = -0.1$ V and compared against measured PFET $I_D$–$V_G$ at $V_D = -0.1$ and $-5$ V and $I_D$–$V_D$ at $V_G = -1 \ldots -5$ V (Figs. 4.13 and 4.14). Subthreshold turn-on aligns within $\pm 12$ mV at both $V_D = -0.1$ V and $V_D = -5$ V ($V_{T,gm} = -1.31$ V vs. $|V_{fb}| = 1.327$ V); linear current at $V_D = -0.1$ V spans +20 % at $V_G = -2$ V to −13 % at $V_G = -5$ V (0.25 µA RMS); and the unfitted $V_D = -5$ V transfer curve matches within +3.5 % at $V_G = -5$ V (3.8 µA RMS).
- **Shipped HTML Report:** [RIT SiOG Report](examples/rit_siog_tft.html)

### 8. RIT Advanced CMOS 2014 (0.50 µm Dual-Poly CMOS)

- **Deck:** `decks/rit_advcmos2014/process.in`; **Genius files:** `genius/nmos.inp`, `genius/pmos.inp` (shared across all lengths)
- **Source:** `process_flows/RIT/advanced-cmos/AdvCmos2014_0p25um.pdf` (Prof. Lynn Fuller, RIT; $\lambda = 0.25\,\mu\text{m}$, $L_{\text{poly}} = 0.50\,\mu\text{m}$)
- **Devices:** `nmos`, `pmos` ($L = 0.50\,\mu\text{m}$, default), plus optional shorter re-oxidized lengths `nmos_l040`, `pmos_l040` ($0.40\,\mu\text{m}$) and `nmos_l035`, `pmos_l035` ($0.35\,\mu\text{m}$)
- **Highlights:** Dual-poly (n+ poly NMOS at `4.17 eV`, p+ poly PMOS at `5.29 eV`) twin-well CMOS with recessed field oxide, 100 Å gate oxide, LDD, nitride spacers, planarized resist patterning (`resist_top.dat`), and digitized RIT Athena/Atlas reference profiles and $I_D$–$V_G$ curves (pp. 47–49; the fabricated wafers did not yield working devices). The PMOS threshold matches RIT's simulation ($-0.72$ V against $-0.74$ V), but **the NMOS threshold is 0.57 V too high** (1.30 V against 0.73 V), and the PMOS fails to turn off cleanly at 0.40 and 0.35 µm.
- **Shipped HTML Report:** [RIT Advanced CMOS 2014 Report](examples/rit_advcmos2014.html)

### 9. UCB CMOS180 STI (Shallow Trench Isolation Split)

- **Deck:** `decks/ucbcmos180_sti/process.in`; **Genius files:** `genius/nmos.inp`, `genius/pmos.inp`
- **Source:** `process_flows/UCB/cmos180/EECS-2008-168.pdf` (UCB/EECS-2008-168, Section 2.2, Table 1, and Appendix B STI split)
- **Devices:** `nmos_l03`, `pmos_l03` ($W/L = 2.5/0.30\,\mu\text{m}$, default), plus optional `nmos_l1`, `pmos_l1` ($L = 1.0\,\mu\text{m}$)
- **Highlights:** Swaps LOCOS for `1.5 µm` deep dry Si trenches, `250 Å` thermal liner oxidation, `2.0 µm` TEOS fill, and native nitride-stop CMP (`etch nitride cmp`), using Table 1's shallower STI wells and adjusted NMOS $V_T$ implant. **Both thresholds are too low:** $0.488$ V and $-0.418$ V against the $0.54$ V and $-0.55$ V measured on the LOCOS baseline wafers (UCB published no electrical curves for the STI split). Unlike `ucbcmos180`, this deck simulates the drawn 0.30 µm gate without `ucbcmos180`'s extra series resistance (`contact_res` is only `3` / `2.3` Ω·µm).
- **Shipped HTML Report:** [UCB CMOS180 STI Report](examples/ucbcmos180_sti.html)

### 10. UCB CMOS 161 3D (1D / 2D / 2.5D / 3D Companion, experimental)

- **Deck:** `decks/ucbcmos161_3d/process.in`; **Genius files:** `genius/nmos_2x2_1d.inp`, `genius/nmos_2x2_xy.inp`, `genius/nmos_2x2_25d.inp`, `genius/nmos_2x2_3d.inp`
- **Source:** `process_flows/UCB/cmos161/baselinerptIV.pdf` (UCB/ERL M05/15)
- **Devices:** Builds the same $2 \times 2\,\mu\text{m}$ NMOS cell (`NMOS_2X2`) across all four dimensions. Defaults are the 1D mid-channel column (`nmos_2x2_1d`), 2D channel cut (`nmos_2x2_xy`), and 2D gate width cut (`nmos_2x2_zy`). Optional devices (off by default) add the 1D S/D column (`nmos_2x2_sd_1d`), 2D S/D width cut (`nmos_2x2_sd_zy`), joined 2.5D device (`nmos_2x2_25d`), and full 3D window (`nmos_2x2_3d`).
- **Highlights:** Demonstrates how one deck and one GDS cell drive 1D, 2D, 2.5D, and 3D simulation, capturing the narrow-width LOCOS bird's beak, channel-stop doping, and poly over field oxide. UCB published no electrical curves for a $2 \times 2\,\mu\text{m}$ transistor. In the 2.5D assembly, strong-inversion current is ~3.9 µA/µm compared with 5.3 µA/µm in the 2D cut (reflecting width lost to the bird's beak), but the device turns on ~0.16 V early because coarse Z-layer meshing leaves thin gate oxide over lightly doped beak silicon (see [Known Limitations](troubleshooting.md)).
- **Shipped HTML Report:** [UCB CMOS 161 3D Report](examples/ucbcmos161_3d.html)

### 11. RIT 10 nm FinFET (3D, experimental)

- **Deck:** `decks/rit_finfet10nm/process.in` (3D windows, run by `process3d`); **Genius file:** `genius/finfet.inp`
- **Source:** `process_flows/Design Strategies for Ultralow Power 10nm FinFETs.pdf` (A. M. Walke, M.S. thesis, RIT, 2017)
- **Devices:** `fin_t6` (fin 6 nm wide and 40 nm tall, $L_g = 20\text{ nm}$, default); `fin_t8` and `fin_t12` are wider fins; `fin_t14` is defined in `layout/devices.json` but has not been run through the electrical test
- **Highlights:** Bulk n-FinFET with a boron punch-through stop, 0.5 nm SiO₂ + 1.9 nm HfO₂ high-k stack, and a 4.6 eV metal gate, solved with density-gradient quantum correction (`quantum=on`) and local band-to-band tunneling (`bbt=local`). Compared against the thesis's **simulated** curves (Victory Device; no measured silicon): subthreshold swing is 67 vs. 70.9 mV/dec, DIBL is 46 vs. 57.5 mV/V, and on-current is 504 vs. ~475 µA/µm. The $V_D = 0.75\text{ V}$ curve sits 47–51 mV right of Fig. 5.7 and 16–24 mV left of Fig. 3.4, which themselves disagree in the thesis. A 12 nm fin loses less electrostatic control here than in the thesis (swing 85 vs. 113 mV/dec); see `decks/rit_finfet10nm/README.md`.
- **Run time:** About 1 hour on one core, ~0.7 GB RAM.
- **Shipped HTML Report:** [RIT 10 nm FinFET Report](examples/rit_finfet10nm.html)

### 12. PoliTo FinFET with a 5 nm fin (3D, experimental)

- **Deck:** `decks/polito_finfet5nm/process.in` (3D windows, run by `process3d`); **Genius files:** `genius/nfin.inp`, `genius/pfin.inp`
- **Source:** `process_flows/FINFET_GAA_SPROCESS.pdf` (M. Pelosi, M.S. thesis, Politecnico di Torino, 2021), Chapters 2 and 3
- **Devices:** `nfin`, `pfin` (fin 5 nm wide and 8 nm tall, $L_g = 25\text{ nm}$)
- **Highlights:** Sidewall image transfer fins, selective-epitaxy source/drain, and replacement metal gate on 1 nm SiO₂ + 1 nm HfO₂. **On-current is roughly 3× too low** relative to the thesis's **simulated** Sentaurus curves (3.8 vs. 11.2 µA for `nfin`; 3.4 vs. 11.4 µA for `pfin`), while subthreshold swing is 67–68 vs. 63–64 mV/dec. Gate work functions (`4.70 eV` n, `4.91 eV` p) are fitted. Use this deck to study the 3D process flow rather than to predict FinFET drive current; `decks/polito_finfet5nm/README.md` documents the causes already investigated and ruled out.
- **Run time:** 41 minutes for both devices on a 4-core GitHub runner; ~0.9 GB RAM per device.
- **Shipped HTML Report:** [PoliTo FinFET Report](examples/polito_finfet5nm.html)

### 13. PoliTo 14 nm gate-all-around nanosheet (3D, experimental)

- **Deck:** `decks/polito_nanosheet14nm/process.in` (3D windows, run by `process3d`); **Genius files:** `genius/ngaa.inp`, `genius/pgaa.inp`
- **Source:** `process_flows/FINFET_GAA_SPROCESS.pdf` (same thesis, Chapters 4–6, which print the Sentaurus process deck)
- **Devices:** `ngaa`, `pgaa` (three stacked silicon sheets, $22 \times 7\text{ nm}$, $L_g = 14\text{ nm}$)
- **Highlights:** Epitaxial Si/SiGe superlattice, 5 nm nitride inner spacers, selective S/D epitaxy, channel release, and wrap-around replacement metal gate. On-current is 103 µA (`ngaa`) and 73 µA (`pgaa`), close to the thesis's **simulated** values *with* substrate isolation (102–104 µA and 65 µA) and below those without isolation (157 µA and 95 µA). Because this deck omits substrate isolation, the parasitic bottom-channel leakage reported in the thesis is absent here; see `decks/polito_nanosheet14nm/README.md`. Gate work functions (`4.69 eV` n, `4.82 eV` p) are fitted.
- **Run time:** About 1 hour 40 minutes on a 4-core GitHub runner with both devices running concurrently (**3D jobs, all decks** set to `2`), or roughly twice that at the default limit of `1`; up to 2.6 GB RAM per device.
- **Shipped HTML Report:** [PoliTo Nanosheet Report](examples/polito_nanosheet14nm.html)
