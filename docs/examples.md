# Example Flows

Bird's Beak TCAD ships with **thirteen mask-driven technology projects** under `decks/`, listed in `decks/examples.json` in the same order as the **Examples…** menu (other folders under `decks/` are working decks and do not ship). They are divided into two tiers:

- **Supported (4 flows):** `ucbcmos161_1d`, `ucbcmos161`, `rit_subcmos2014`, and `rit_pmos150`. These are the flows we maintain and compare against measured wafer data. They are not re-run from start to end for every release, so individual reports can come from an earlier version.
- **Unsupported / Experimental (9 flows):** `ucbcmos180`, `rit_advcmos100`, `rit_siog_tft` (interface traps and charge are fitted to the measured PFET), `rit_advcmos2014` (lacks measured electrical data to compare with), `ucbcmos180_sti` (experimental STI split without separate measured STI electrical curves), and all four 2.5D/3D decks (`ucbcmos161_3d`, `rit_finfet10nm`, `polito_finfet5nm`, `polito_nanosheet14nm`).

Each project contains a single `process.in` (SUPREM-IV), one Genius input file per device in `genius/` (see [Device Genius files](device-simulation.md#device-genius-files)), a GDS layout (`layout/`), and provenance-labeled reference data (`reference/<flow>.json`).

All thirteen run directly inside **Bird's Beak TCAD Wafer Fab** (`tcad-fab`):

1. Launch **Bird's Beak TCAD Wafer Fab** (`tcad-fab`).
2. Click **Examples…** and select a flow. Its `process.in` opens with the layout's default devices selected.
3. Click **Devices…** to inspect the GDS cells and 1D/2D/2.5D/3D device definitions, or to enable/disable devices.
4. Set **Workers** for your CPU cores and click **▶ Run wafers**. Shared process steps run once, devices branch where their masks differ, and each device's Genius tests run in parallel.
5. Click **📄 Report** to regenerate the self-contained HTML engineering report.

Each report follows the same outline: the purpose and source of the flow, the process-flow table and the models used, then **one section per process step**—what the process document specifies (recipe, dose and energy, film thickness, with its page) next to the simulated cross-section of the devices after that step—and finally the electrical results and a scorecard against the reference data. The text lives in the deck as `#|` notes beside the cards, so editing the deck and rebuilding the report keeps the two in step.

In Wafer Fab, devices run in parallel across your configured **Workers** and share common upstream segments. Toggle off devices in **Devices** for a faster first look. To change an electrical test, switch to the **Electrical** tab (or open `genius/<device>.inp`), edit it, and re-run: only the Genius tests run, reusing the cached process structure.

---

## Supported Examples

### 1. UCB CMOS 161 1D (Calibration Columns)

- **Deck:** `decks/ucbcmos161_1d/process.in`; **Genius file:** `genius/nmos_cap.inp` (quasi-static $C$–$V$)
- **Source:** `process_flows/UCB/cmos161/baselinerptIV.pdf` (UCB/ERL M05/15)
- **Devices:** 1D columns for NMOS and PMOS channel SRP, NMOS and PMOS source/drain SRP, and the NMOS gate capacitor (`nmos_cap`)
- **Highlights:** Fast 1D calibration companion to `ucbcmos161`. Runs in under a minute to check SRP doping profiles, sheet resistances, and gate $C$–$V$ without 2D MOSFET runtimes. It has no shipped HTML report; click **📄 Report** after a run to generate one.

### 2. UCB CMOS 161 (0.35 µm Measured CMOS Benchmark)

- **Step-by-step GUI Walkthrough:** [Building UCB CMOS161 (NMOS $L = 0.4\,\mu\text{m}$) from Scratch in `tcad-fab`](ucb161-gui-walkthrough.md)
- **Deck:** `decks/ucbcmos161/process.in`; **Genius files:** `genius/<device>.inp` for each transistor (contact resistance, body-effect potential `phi_b`, and $V_T$ criterion differ) and `genius/nmos_cap.inp` ($C$–$V$); the `*_sd` monitors are process-only
- **Source:** `process_flows/UCB/cmos161/baselinerptIV.pdf` (UCB/ERL M05/15, Appendix B run sheet & Appendix C masks)
- **Devices:** NMOS and PMOS transistors at $L = 0.4, 1.0, 2.0\,\mu\text{m}$, the MOS gate capacitor (`nmos_cap`), and S/D monitor columns (`nmos_sd`, `pmos_sd`)
- **Highlights:** Primary physical calibration benchmark comparing Bird's Beak TCAD against **measured** SRP doping profiles, quasi-static gate $C$–$V$, sheet resistances, multi-$V_{BS}$ $I_D$–$V_G$, $I_D$–$V_D$, $V_t(L)$ roll-off, Table 8 parameters, and UCB's Appendix F BSIM3v3 SPICE card — alongside UCB's own TSUPREM-4 and MEDICI reference curves.
- **Shipped HTML Report:** [UCB CMOS 161 Report](examples/ucbcmos161.html)

### 3. RIT Sub-CMOS 2014 (1.0 µm Twin-Well LOCOS CMOS)

- **Deck:** `decks/rit_subcmos2014/process.in`; **Genius files:** `genius/nmos.inp`, `genius/pmos.inp` (both lengths)
- **Source:** `process_flows/RIT/subu-cmos/SubCmos2014_0p5um.pdf` (Prof. Lynn Fuller, RIT; $\lambda = 0.5\,\mu\text{m}$, $L_{\min} = 1.0\,\mu\text{m}$)
- **Devices:** `nmos_l2`, `pmos_l2` ($L = 2.0\,\mu\text{m}$, default — matching the John Galt test chip), plus optional `nmos`, `pmos` ($L = 1.0\,\mu\text{m}$); compact 17 µm cut keeping the John Galt 4 µm contact-to-gate spacing and backside body contact
- **Highlights:** Self-aligned twin-well CMOS with LOCOS field oxidation (`oxide stress.dep=false`), channel-stop implant, n+ polysilicon gate for both NMOS and PMOS, LDD, oxide spacers, S/D anneal, and first aluminum (`contact_res=3200` Ω·µm per side for bare Al contacts without silicide). The deck runs the flow of the measured John Galt lot F080729 (old p-well implant, boron 2e13 at 35 keV, and no PMOS threshold adjust), compared with its transistors (pp. 25–30) and with RIT's process targets (p. 11). NMOS: $V_T$ 0.743 V against 0.75 V measured and 106.5 µA/µm against 111; interface charge and series resistance are fitted to this transistor. **Not matched:** the PMOS, which is not fitted. Its threshold-adjust mask was made incorrectly, so it serves only as a check: $V_T$ −1.43 V against −2.0 V and 49 µA/µm against 33.
- **Shipped HTML Report:** [RIT Sub-CMOS 2014 Report](examples/rit_subcmos2014.html)

### 4. RIT PMOS150 (Metal-Gate PMOS)

- **Deck:** `decks/rit_pmos150/process.in`; **Genius file:** `genius/pmos.inp`
- **Source:** `process_flows/RIT/metal-gate-pmos/PMOS150.pdf` and `SHORT_CAD_PMOS150.pdf` (Prof. Lynn Fuller, RIT)
- **Device:** `pmos_l20` (the measured 200 × 20 µm transistor)
- **Highlights:** Four-mask metal-gate PMOS flow using native continuous furnace ramps (recipes 406, 341, 270), aluminum gate work function, digitized **measured** $I_D$–$V_D$ / $I_D$–$V_G$ curves (p. 76), the recipes' oxide thicknesses, and RIT's Athena S/D profile (p. 56). Calibrated to the measured transistor: $V_T$ is −1.067 V against −1.079 V, and the current is within 2 to 12 % of the measured curves from $V_G = -2$ to $-10$ V. The gate oxide meets its 700 Å target (the dry oxidation is tuned from 90 to 97.5 min); the other oxides are within about 10 % of theirs. The deck keeps its own values for oxidation-enhanced diffusion in the wet drive-in.
- **Shipped HTML Report:** [RIT PMOS150 Report](examples/rit_pmos150.html)

---

## Unsupported / Experimental Examples

### 5. UCB CMOS180 (0.35 µm LOCOS Baseline)

- **Deck:** `decks/ucbcmos180/process.in`; **Genius files:** `genius/nmos.inp`, `genius/pmos.inp` (`IALM`, `vandort=on`, `poly_depletion=on`)
- **Source:** L. Petho, A. Pongracz, *0.35 µm CMOS Process on Six-Inch Wafers, Baseline Report VI (CMOS180)*, UCB/EECS-2008-168 (Dec. 2008)
- **Devices:** `nmos_l03`, `pmos_l03` ($W/L = 2.5/0.30\,\mu\text{m}$, default — matching Table 6 & Figs. 5–8), plus `nmos_l1`, `pmos_l1` ($L = 1.0\,\mu\text{m}$)
- **Highlights:** Twin-well, dual-poly, Ti-silicided LOCOS CMOS flow sharing CMOS161's process and mobility settings. The gate drawn 0.30 µm is simulated at 0.40 µm (inferred from UCB's SEM photos and curves, not reported), with the electrical width of CMOS161 and CMOS180's own contact resistance plus the extra series resistance fitted on CMOS161. Not a blind test, because the measured curves helped choose the gate length. See [Model Validation](validation.md) for current numbers.
- **Shipped HTML Report:** [UCB CMOS180 LOCOS Report](examples/ucbcmos180.html)

### 6. RIT 100 nm Advanced CMOS (Retrograde-Well Oxynitride CMOS)

- **Deck:** `decks/rit_advcmos100/process.in`; **Genius files:** `genius/nmos.inp`, `genius/pmos.inp` ($V_{DD} = 1.2\text{ V}$, $Q_f = 3\times 10^{11}\text{ cm}^{-2}$)
- **Source:** C. K. Amareshbabu, *Modeling, Simulation and Fabrication of 100 nm ($L_{\text{eff}}$) High Performance CMOS Devices*, M.S. thesis, RIT (2014)
- **Devices:** `nmos`, `pmos` ($L_{\text{poly}} = 125\text{ nm}$, default) and long-channel `nmos_l1`, `pmos_l1` ($1.0\,\mu\text{m}$)
- **Highlights:** Retrograde wells, 3 nm deposited oxynitride gate dielectric, 250 nm nitride spacers, a 1050 °C spike anneal, and titanium salicide. **It reproduces a simulation, not a measured wafer:** SUPREM-IV and Genius run with the models and default parameters of Athena and Atlas, so do not use its settings to predict a real wafer. Only the boron solubility at 700 °C is read from the thesis results. NMOS: $V_T$ $0.478$ V (thesis 0.479 in the text, 0.492 from its curve) and 288 µA/µm at 1.2 V (299). PMOS: $V_T$ $-0.602$ V ($-0.58$, $-0.586$) and 73 µA/µm (62). **Not matched:** the PMOS drive current, 19 % high, about half of it because the boron extensions reach 3 nm further under the gate; and the NMOS junctions, which are too shallow (source/drain 75 nm, thesis 102 to 109). The report shows all 17 line profiles of the thesis next to ours.
- **Shipped HTML Report:** [RIT 100 nm Advanced CMOS Report](examples/rit_advcmos100.html)

### 7. RIT SiOG (Silicon-on-Glass TFTs)

- **Deck:** `decks/rit_siog_tft/process.in`; **Genius files:** `genius/nfet.inp`, `genius/pfet.inp`
- **Source:** C. J. Nassar, *Compact modeling of thin-film silicon transistors fabricated on glass*, Ph.D. dissertation, RIT (2011); steps it leaves out from R. D. Rettmann, M.S. thesis, RIT (2011), Lot 28 traveler
- **Devices:** inversion-mode NFETs and accumulation-mode PFETs (p+ source/drain in the p-type film), $W = 24\,\mu\text{m}$, $L = 4, 6, 12, 24\,\mu\text{m}$; Kelvin force/sense fingers tied with `Label=a+b`
- **Highlights:** 200 nm silicon film on glass with no step above 600 °C: deposited 50 nm gate oxide, molybdenum gate, P and F + B source/drain implants activated by solid-phase epitaxial regrowth (implant damage from SRIM, Olson–Roth regrowth), interface traps (`dit=1e12`), a fixed charge (`qf=-2.5e10`), and an interface charge that scatters the carriers (`nint=4e12`), all fitted to the PFET at $V_D = -0.1$ V. Compared against the dissertation's **measured** PFET $I_D$–$V_G$ at $V_D = -0.1$ and $-5$ V and $I_D$–$V_D$ at $V_G = -1 \ldots -5$ V (Figs. 4.13, 4.14). Fitted curve: the turn-on is within 16 mV from 1 to 100 nA, and the current +20 % at $V_G = -2$ V to −13 % at $-5$ V. Not fitted: +3.5 % at $V_D = -5$ V and +3.8 % in the output curves, both at $V_G = -5$ V.
- **Shipped HTML Report:** [RIT SiOG Report](examples/rit_siog_tft.html)

### 8. RIT Advanced CMOS 2014 (0.50 µm Dual-Poly CMOS)

- **Deck:** `decks/rit_advcmos2014/process.in`; **Genius files:** `genius/nmos.inp`, `genius/pmos.inp` (p+ poly gate, all lengths)
- **Source:** `process_flows/RIT/advanced-cmos/AdvCmos2014_0p25um.pdf` (Prof. Lynn Fuller, RIT; $\lambda = 0.25\,\mu\text{m}$, $L_{\text{poly}} = 0.50\,\mu\text{m}$)
- **Devices:** `nmos`, `pmos` ($L = 0.50\,\mu\text{m}$), `nmos_l040`, `pmos_l040` ($0.40\,\mu\text{m}$), `nmos_l035`, `pmos_l035` ($0.35\,\mu\text{m}$)
- **Highlights:** Dual-poly (n+ poly NMOS `4.17 eV`, p+ poly PMOS `5.29 eV`) twin-well CMOS with recessed field oxide, 100 Å gate oxide, LDD, nitride spacers, planarized resist patterning (`resist_top.dat`), and digitized RIT Athena/Atlas reference profiles and $I_D$–$V_G$ curves (pp. 47–49). The PMOS threshold agrees with RIT's simulation (−0.72 against −0.74 V); **the NMOS threshold is 0.57 V too high** (1.30 against 0.73 V), and the PMOS does not switch off at 0.40 and 0.35 µm.
- **Shipped HTML Report:** [RIT Advanced CMOS 2014 Report](examples/rit_advcmos2014.html)

### 9. UCB CMOS180 STI (Shallow Trench Isolation Split)

- **Deck:** `decks/ucbcmos180_sti/process.in`; **Genius files:** `genius/nmos.inp`, `genius/pmos.inp`
- **Source:** UCB/EECS-2008-168, Section 2.2, Table 1, and Appendix B STI split
- **Devices:** `nmos_l03`, `pmos_l03` ($W/L = 2.5/0.30\,\mu\text{m}$, default), plus `nmos_l1`, `pmos_l1` ($L = 1.0\,\mu\text{m}$)
- **Highlights:** Replaces LOCOS with `1.5 µm` deep dry Si trenches, `250 Å` thermal liner oxidation, `2.0 µm` TEOS fill, and native nitride-stop CMP (`etch nitride cmp`), with Table 1's shallower STI wells and adjusted NMOS $V_T$ implant. **The thresholds are too low:** $0.488$ and $-0.418$ V, against $0.54$ and $-0.55$ V measured on the LOCOS wafers (UCB published no curves of the STI wafers). Unlike `ucbcmos180`, this deck still simulates the drawn 0.30 µm gate without series resistance.
- **Shipped HTML Report:** [UCB CMOS180 STI Report](examples/ucbcmos180_sti.html)

### 10. UCB CMOS 161 3D (1D / 2D / 2.5D / 3D Companion, experimental)

- **Deck:** `decks/ucbcmos161_3d/process.in`; **Genius files:** `genius/nmos_2x2.inp`, `genius/nmos_2x2_1d.inp`
- **Source:** `process_flows/UCB/cmos161/baselinerptIV.pdf` (UCB/ERL M05/15)
- **Devices:** Builds the same $2 \times 2\,\mu\text{m}$ NMOS cell (`NMOS_2X2`) four ways: 1D mid-channel column (`nmos_2x2_1d`), 2D channel cut (`nmos_2x2_xy`) and orthogonal width cuts (`nmos_2x2_zy`, `nmos_2x2_sd_zy`), joined 2.5D device (`nmos_2x2_25d`, off by default), and full 3D window (`nmos_2x2_3d`, off by default)
- **Highlights:** Demonstrates how one deck and one GDS cell drive 1D, 2D, 2.5D, and 3D simulation, showing narrow-width LOCOS bird's beak, channel-stop doping, and poly over field oxide. UCB published no electrical curves for a $2 \times 2\,\mu\text{m}$ transistor. The 2.5D device carries ~3.9 µA/µm where its 2D cut carries 5.3 µA/µm, but turns on ~0.16 V early due to coarse meshing across the bird's beak (see [Known Limitations](troubleshooting.md)).
- **Shipped HTML Report:** [UCB CMOS 161 3D Report](examples/ucbcmos161_3d.html)

### 11. RIT 10 nm FinFET (3D, experimental)

- **Deck:** `decks/rit_finfet10nm/process.in` (3D windows, run by `process3d`); **Genius file:** `genius/finfet.inp`
- **Source:** `process_flows/Design Strategies for Ultralow Power 10nm FinFETs.pdf` (A. M. Walke, M.S. thesis, RIT 2017)
- **Devices:** `fin_t6` (fin 6 nm wide and 40 nm tall, $L_g = 20\text{ nm}$, default); `fin_t8` and `fin_t12` are wider fins; `fin_t14` is defined but has not been run through the electrical test
- **Highlights:** Bulk n-FinFET with a punch-through stop, 0.5 nm SiO₂ + 1.9 nm HfO₂ and a 4.6 eV metal gate, solved with density-gradient quantum correction and band-to-band tunneling. Compared with the thesis's **simulated** curves (Victory Device; no measured data): swing 67 against 70.9 mV/dec, DIBL 46 against 57.5 mV/V, on current 504 against about 475 µA/µm. The $V_D = 0.75\text{ V}$ curve lies 47–51 mV to the right of the thesis's Fig. 5.7 and 16–24 mV to the left of its Fig. 3.4, which themselves disagree. A 12 nm fin loses less gate control here than in the thesis (swing 85 against 113 mV/dec); see `decks/rit_finfet10nm/README.md`.
- **Run time:** about an hour on one core, 0.7 GB.
- **Shipped HTML Report:** [RIT 10 nm FinFET Report](examples/rit_finfet10nm.html)

### 12. PoliTo FinFET with a 5 nm fin (3D, experimental)

- **Deck:** `decks/polito_finfet5nm/process.in` (3D windows, run by `process3d`); **Genius files:** `genius/nfin.inp`, `genius/pfin.inp`
- **Source:** `process_flows/FINFET_GAA_SPROCESS.pdf` (M. Pelosi, M.S. thesis, Politecnico di Torino 2021), Chapters 2 and 3
- **Devices:** `nfin`, `pfin` (fin 5 nm wide and 8 nm tall, $L_g = 25\text{ nm}$)
- **Highlights:** Fins by sidewall image transfer, source/drain regrown by selective epitaxy, replacement metal gate on 1 nm SiO₂ + 1 nm HfO₂. **The on-current is about 3 times too low** against the thesis's **simulated** curves (3.8 against 11.2 µA for n, 3.4 against 11.4 µA for p); the swing is 67–68 against 63–64 mV/dec. The gate work function is fitted. Use it to learn the 3D flow, not to predict drive current; `decks/polito_finfet5nm/README.md` lists what was ruled out.
- **Run time:** 41 minutes for both devices on a four-core GitHub runner; about 0.9 GB per device.
- **Shipped HTML Report:** [PoliTo FinFET Report](examples/polito_finfet5nm.html)

### 13. PoliTo 14 nm gate-all-around nanosheet (3D, experimental)

- **Deck:** `decks/polito_nanosheet14nm/process.in` (3D windows, run by `process3d`); **Genius files:** `genius/ngaa.inp`, `genius/pgaa.inp`
- **Source:** the same thesis, Chapters 4 to 6 (it prints its process deck)
- **Devices:** `ngaa`, `pgaa` (three sheets, 22 × 7 nm, $L_g = 14\text{ nm}$)
- **Highlights:** Si/SiGe stack, inner spacers, source/drain epitaxy, sheets released and wrapped by the gate. On current 103 µA (n) and 73 µA (p), against 102–104 and 65 µA in the thesis's **simulated** devices with substrate isolation, and 157 and 95 µA in those without it. This deck has no isolation, so the substrate leakage the thesis finds there is missing; see `decks/polito_nanosheet14nm/README.md`. The gate work function is fitted.
- **Run time:** about 1 hour 40 minutes on a 4-core GitHub runner with both devices solved at once (**3D jobs, all decks** set to 2), about twice that with the default limit of 1; up to 2.6 GB per device.
- **Shipped HTML Report:** [PoliTo Nanosheet Report](examples/polito_nanosheet14nm.html)
