---
title: "TiSi₂, CoSi₂, NiSi and NiSi₂ modules against literature"
date: "2026-12-30"
---

The first version of this report listed ten findings. All ten have been worked on, tunnelling through Schottky barriers has been added and is on by
default, and a subsequent physics and solver audit replaced the shifted-parabola WKB approximation with the exact image-rounded parabolic barrier,
changed the hole tunnelling mass to the silicon light-hole mass, fixed AC and transient Schottky carrier-storage signs, and closed
2D push-out and restart edge cases in SUPREM-IV. This version compares the modules before and after. "Before" is v0.5.1 with the first version of the silicide modules.

**Second review, the same evening:** TiSi₂ was missing from this report. It is now tested like the others (section "TiSi₂" below), and the test found errors in SUPREM-IV and Genius. Two more errors turned up in the Schottky contacts of all silicides, and one in resistive silicide regions. All are corrected, and the contact rows and Fig. 5 were computed again.

## Result

**The CoSi₂ diode on n-type silicon, NiSi contacts on p⁺ silicon, and the usual two-step cobalt process now agree with
the literature.** The electron mass is not fitted. The hole mass is a textbook value, but it was chosen after 0.49 and 0.25 had been tried on the same NiSi data, so the p⁺ agreement is not a blind test. Diodes on p-type silicon now behave as theory requires; I had no measured p-type curve to compare with. What is still off:

- **Boron leaving CoSi₂ is 1.6 to 4 times too low** (before: about 40 to 170 times).
- **NiSi on uniform n⁺ silicon (0.65 eV) is 5 to 90 times more resistive than Stavitski's As/P-implanted TLM data** (an effective barrier 70–90 meV lower would explain it). Dopant piled up at the interface is a possible reason; I have not tested it. An earlier shifted-parabola WKB approximation accidentally hid this offset by subtracting the peak image lowering across the entire barrier width while degrading low-doping diodes and forcing a fitted hole mass of `0.49`.
- **The CoSi₂/n-Si forward current is within 2 % at 0.1 V** (`2.60×10⁻³` vs `2.65×10⁻³ A/cm²`) and 29 % high at 0.15 V (improved from +17 % and +54 % after fixing the image-rounded WKB barrier).
- **TiSi₂ contacts at 10²⁰ cm⁻³ are 5 times (n⁺) and 13 times (p⁺) less resistive than measured in 1987.** At 3×10²⁰ cm⁻³ (n⁺) the model is within a factor of 0.6–0.8 of a 2025 measurement.
- **CoSi₂ from 14.3 nm Co is 11 % too thick**, as before. The model uses full stoichiometric thickness.
- **NiSi₂ on (100) silicon needs `WorkFunction=4.71`.** The default is for (111) silicon, and would give a current about 100 times too low.
- **CoSi has two unverified values:** the growth prefactor is only bounded from below, and the 0.68 eV barrier has no source I could check.

### Every comparison

"Fitted" means the model was adjusted to that measurement, so agreement there proves nothing. The others are blind unless the last column says otherwise.

| # | Quantity | Literature | Before | Now | |
|---|---|---|---|---|---|
| 1 | CoSi₂/n-Si current, 0.1 V forward, 290 K (A/cm²) | 2.65×10⁻³ | 2.72×10⁻³ | 2.60×10⁻³ | **good** (−2 %) |
| 2 | CoSi₂/n-Si current, 0.1 V reverse, 290 K (A/cm²) | 6.3–7.2×10⁻⁵ | 5.3×10⁻⁵ | 5.4×10⁻⁵ | good |
| 3 | CoSi₂/n-Si reverse current, 10 V / 0.1 V | 3.7–6.9 | 1.8 | 2.2 | fair (edge leakage not modelled) |
| 4 | CoSi₂/n-Si reverse current, 400 K / 280 K | 3100 | 4800 | 4100 | fair |
| 5 | CoSi₂/n-Si ideality | 1.04–1.07 | 1.02–1.04 | 1.02–1.03 | good |
| 6 | CoSi₂/n-Si built-in voltage from C-V (0.64 eV set) | 0.353–0.380 V | `ACSWEEP` aborted | 0.363 V | **good** |
| 7 | p-Si Schottky current at 0 V, 10¹⁶ cm⁻³ (A/cm²) | 0 (theory) | −0.042 | 10⁻¹⁵ | **fixed** |
| 8 | NiSi contact on n⁺, 1.2×10¹⁹ to 1.9×10²⁰ cm⁻³ | 4×10⁻⁶ to 2×10⁻⁹ Ω·cm² | 10⁵–10⁶ times too high | 5 to 83 times high (uniform 0.65 eV) | blind; ~80 meV offset |
| 9 | NiSi contact on p⁺, 10¹⁹ to 3×10²⁰ cm⁻³ | 1.5×10⁻⁵ to 5×10⁻⁹ Ω·cm² | 10⁴–10⁵ times too high | 1.7 to 2.8 times (1.0× at 6×10¹⁸, 0.24× at 1.7×10¹⁸) | good; mass chosen on these data |
| 10 | NiSi₂/n-Si(111), 0.62 and 0.69 eV set | I-V curves | 2.2 and 2.4 times too high | 2.0 and 2.5 times too high | fair (18–24 meV) |
| 11 | CoSi₂ after 550 °C 30 s + strip + 700 °C 30 s, 15 nm Co | about 53 nm (full reaction) | 7.5 nm | 52.5 nm | **fixed** |
| 12 | CoSi₂ from 14.3 nm Co, 900 °C 30 s | 44.9–45.3 nm | 50.3 nm | 50.1 nm | good (+11 %) |
| 13 | CoSi₂ on a 2 °C/min ramp: 10, 50, 90 % grown | 532, 548, 578 °C | 481, 546, 574 °C | 522, 551, 575 °C | onset **fitted** |
| 14 | NiSi half grown, 2 °C/min ramp | 366 °C | 429 °C | 366 °C | rate **fitted** |
| 15 | 3 nm Ni on Si, 500 °C 60 s | NiSi₂ | NiSi | NiSi₂ | **fixed** |
| 16 | NiSi after 1 s at 800 °C | stays NiSi | 85 % NiSi₂ | stays NiSi | nucleation **fitted** |
| 17 | Boron spreads evenly in 800 nm CoSi₂, 800 °C 30 min | yes | no | yes | **fixed** |
| 18 | Boron dose in Si under CoSi₂, 900 °C 30 s (cm⁻²) | 2.6–3.8×10¹⁴ | 2.2×10¹² | 1.3×10¹⁴ | 2–3 times low |
| 19 | Arsenic ahead of NiSi, 400 and 450 °C | SIMS profiles | no push-out | within a factor of 2 (rms) in the silicon | **fitted** |
| 20 | TiSi₂ growth on amorphous Si, 475–550 °C, 11 points | 26–73 nm | 0.94–1.00 of it | 0.94–1.00 of it | source of the diffusivity, so **fitted** |
| 21 | TiSi₂ from 20 nm Ti, full reaction | 48.8 nm (molar volumes) | not tested | 48.5 nm | good |
| 22 | TiSi₂, 650 °C 15 s in 1, 20 and 50 steps | the same thickness | 25.5, 17.5, 3.0 nm | 25.5, 24.3, 24.2 nm | **fixed** |
| 23 | TiSi₂ from 30 nm Ti, restart in mid-anneal | 72.9 nm at most | 94.7 nm | 73.2 nm | **fixed** |
| 24 | TiSi₂ sheet resistance, UCB CMOS161 (30 nm Ti, 650 °C 15 s) | below 10 Ω/sq | 14.5 Ω/sq | 6.3 Ω/sq | good |
| 25 | TiSi₂ resistance, 400 K / 300 K | 1.38 (from 0.38 %/K, 200–297 K) | 1.00 | 1.38 | input, extrapolated |
| 26 | TiSi₂ contact on n⁺, 3×10²⁰ cm⁻³ | 1.1–1.5×10⁻⁸ Ω·cm² | not tested | 8.5×10⁻⁹ Ω·cm² | **good** (blind) |
| 27 | TiSi₂ contact on n⁺, 10²⁰ cm⁻³ | 3×10⁻⁷ Ω·cm² | not tested | 5.6×10⁻⁸ Ω·cm² | 5 times low (blind) |
| 28 | TiSi₂ contact on p⁺, 10²⁰ cm⁻³ | 1×10⁻⁶ Ω·cm² | not tested | 7.8×10⁻⁸ Ω·cm² | 13 times low (blind) |

## Schottky contacts

![](silicide_literature_validation_20261230/fig3_diode_n.png)

*Left: CoSi₂ against a University of Surrey thesis. Right: NiSi₂ against Hauenstein 1986. With the exact image-rounded WKB barrier, CoSi₂ matches 0.1 V forward within 2 % and NiSi₂ is 2.0–2.5 times high (18–24 meV, about 10 meV of which is the image-force lowering already contained in an I-V barrier height).*

![](silicide_literature_validation_20261230/fig4_diode_p.png)

*Expected curve: an n-type diode with the same 0.47 eV barrier, scaled by the ratio of Richardson constants (30/110).*

![](silicide_literature_validation_20261230/fig5_contact_resistivity.png)

*Contact resistivity of NiSi (Stavitski 2008), masses 0.19 (electrons) and 0.16 (holes), uniform doping, 1 nm rows below the contact; rows of 0.5 nm give the same within 12 %. Right: p⁺ Si agrees within a factor of 1.0–2.8 from 6×10¹⁸ to 3.3×10²⁰ cm⁻³, but the hole mass was chosen on these data. Left: n⁺ Si lies 5 to 90 times above the measurement.*

What changed in Genius:

- **Tunnelling.** All energies through the exact image-rounded parabolic barrier *V*(*x*) = φ − *Ex* + *ax*² − *c*<sub>im</sub>/*x* are added up (WKB with closed-form cubic turning points and 8-point Gauss-Chebyshev quadrature, with *c*<sub>im</sub> smoothly screened toward flat-band). Thermionic, thermionic-field and field emission are one model. It is on by default; `physics schottky_tunneling=off` switches it off. The masses are silicon band masses: electron transverse mass `0.19`, light-hole mass `0.16` (see the remark on the hole mass above).
- **p-type silicon.** The image force now lowers the barrier in the right direction. No current flows at 0 V.
- **High doping.** The emission terms use the same band-gap narrowing and Fermi statistics as the rest of the solver.
- **Resistive silicide.** The wrong boundary name is corrected, and results equal the plain Schottky contact. Resistivity uses the local lattice temperature *T*<sub>l</sub> (with full AD derivatives for electro-thermal solvers) and rises with temperature: TiSi₂ +38 %, CoSi₂ +37 %, NiSi +22 %, NiSi₂ +13 % at 400 K.
- **Convergence on source/drain doping.** With tunnelling, solves at 3×10¹⁹ cm⁻³ and above first failed when started the way the workbench does it. Three causes were found and fixed: the Poisson starting solution kept the full barrier, the barrier followed the nodal carrier density in a loop, and coarse or wedge-shaped 2D Voronoi cells (`vol/S` much larger than the depletion width) amplified the surface charge field by orders of magnitude. Bounding the Gauss-law space-charge depth smoothly by the 1D depletion/Debye screening depth removes the 2D Voronoi oscillation. All test cases up to 2×10²⁰ cm⁻³ (both Fermi and Boltzmann) now converge.
- **The current depends far less on the mesh** (second review). Two errors in the surface field: the end nodes of a contact counted the silicide's side wall as contact area, and on rows thicker than the depletion layer the barrier lowering went in twice. Contact resistivity of TiSi₂ on n-type silicon with 10¹⁹ cm⁻³, in Ω·cm², in a test structure eight rows wide:

  | Rows below the contact | 0.5 nm | 1 nm | 4 nm | 16 nm | 40 nm |
  |---|---|---|---|---|---|
  | Before the second review | 1.2×10⁻² | 1.8×10⁻³ | 3.5×10⁻⁴ | 8.6×10⁻⁶ | 4.0×10⁻⁶ |
  | Now | 2.1×10⁻⁴ | 2.1×10⁻⁴ | 2.5×10⁻⁴ | 6.1×10⁻⁵ | 1.0×10⁻⁴ |

  A separate one-dimensional tunnelling integral gives 1.3×10⁻⁴. The first error is small for contacts much wider than the silicide is thick, so the diodes above change by 0.2 % at most.
- **Resistive silicide with ohmic contacts** (second review). The interface between the film and silicon left out the band-gap narrowing when Fermi statistics are on. Silicon with 10²⁰ cm⁻³ sat 52 mV too high, and the threshold voltage of a test transistor was up to 50 mV off. The export also stopped at every silicided poly gate. A resistive film now gives the current of the ideal contact within 0.1 % at all gate voltages.
- **`ACSWEEP` and transient KCL.** `ACSWEEP` no longer aborts and now includes the boundary control-volume carrier storage term ±*j*ω*e*(δ*n* − δ*p*)·vol in both `SchottkyContact` and `MetalSchottkyInterface`, preserving positive capacitance and AC KCL to < 10⁻⁷ even at 10¹⁹ cm⁻³ with tunnelling enabled (previously negative capacitance and 2700 % KCL error). The pre-existing transient hole-storage sign error was also fixed across all DDM, EBM, and MIX Schottky boundaries.

One `SchottkyContact` card now covers diodes and source/drain silicide. Do not add `contact_res` to the same contact.

## TiSi₂

![](silicide_literature_validation_20261230/fig7_tisi2.png)

*Left: TiSi₂ on amorphous silicon (Hung 1983); the model takes its diffusivity from this work. Middle and right: contact resistivity; between the two n⁺ measurements the resistivity falls by a factor of about 23, in the model by 6.5.*

**Corrected in SUPREM-IV:**

- **Split anneals and restarts.** Each short step lost the growth that was too thin for the mesh, and a restart in the middle of an anneal could make more silicide than the titanium allows. TiSi₂ now uses the same bookkeeping as the cobalt and nickel silicides.
- **Dopant exchange with silicon.** The transport coefficient was 1.7 million times too low, because a value in µm/min was entered as cm/s. The interface was closed. At 1000 °C for 30 s the silicide now takes up 20 % more boron and 3 % more arsenic than it had. Whether this amount is right is not tested: I found no measurement for TiSi₂.
- **Dose.** The reaction no longer adds 0.03 to 0.2 % to the total dose.

**Corrected in Genius:** electron affinity 4.77 eV (0.60 eV barrier on n-type silicon) in place of a placeholder of 0.97 eV, with which a resistive TiSi₂ contact did not converge; resistivity 16 µΩ·cm in place of 37, rising by 0.38 %/K; heat capacity in place of aluminium's.

**The calibrated decks are not affected.** Their step (30 nm Ti, 650 °C for 15 s, strip) gives the same 25.5 nm in the old and new version. In a two-dimensional gate structure the dopant dose in silicon changes by 0.0015 % at most. They skip diffusion at that temperature and do not use resistive silicide. No complete example flow was run again.

**Not modelled:** the change from the C49 to the C54 phase (60–80 to about 16 µΩ·cm, near 700–850 °C), so the resistivity is that of a film after its second anneal; agglomeration above about 850 °C; the slower reaction on heavily boron-doped silicon.

## Silicide growth

![](silicide_literature_validation_20261230/fig1_growth.png)

*Left: real-time RBS, Comrie 2013. Right: real-time RBS, Demeulemeester 2013.*

- **CoSi is a new material.** Cobalt first forms CoSi, then CoSi₂ above about 520 °C. The strip between the anneals no longer removes the silicide. The first anneal may be 450 to 550 °C.
- **NiSi grows 17 times faster**, fitted to one experiment. A second, independent one is still missing.
- **CoSi₂ and NiSi₂ must nucleate first.** The NiSi₂ time comes from the abstract of one paper (700 °C for 60 s, 800 °C for 1 s).
- **Nickel films up to 4.8 nm** form NiSi₂ directly with parabolic Ni-diffusion kinetics (rather than an instantaneous jump on short/cold anneals).
- **Splitting an anneal** into 1, 20 or 50 steps changes the thickness by 6 % at most (before: more than half was lost).
- **Masked 2D `.str` restarts** estimate the film metal budget from the metal's full solid footprint rather than only the open silicon window (agreeing within 6 % of a continuous run on a 25 % open window).

## Dopants

![](silicide_literature_validation_20261230/fig2_boron_outdiffusion.png)

*Boron implanted into 42 nm CoSi₂, annealed for 30 s, against Berkeley ERL-96-36.*

- **Boron and arsenic** in CoSi₂ have the published diffusivities, and the silicide interface no longer blocks them.
- **The missing boron is partly the implant.** The measured tail puts about 7×10¹³ cm⁻² in the silicon before the anneal, the model 3×10¹².
- **CoSi₂ and anneals from 500 to 700 °C.** SUPREM skips dopant diffusion below 700 °C. With CoSi₂ in the structure it now solves these anneals and keeps the active doping of the silicon. A ramp that crosses 700 °C is solved in two parts; until the second review, a cool-down from 900 to 500 °C lost half of the active arsenic. At 600 °C this gives 3.4×10¹³ cm⁻² instead of 2.9×10¹² (measured 0.85–1.5×10¹⁴).

![](silicide_literature_validation_20261230/fig6_arsenic_push_out.png)

*Arsenic before and after NiSi formation (SIMS, Hoummada 2006, as shown in SISPAD 2013). Inside the NiSi the model is flat where the measurement dips.*

- **Push-out.** A growing Co or Ni silicide pushes dopants ahead of it. Two values were fitted to arsenic in NiSi: 1/10 stays in the silicide, and the rest spreads over 7 nm. The dose is conserved per reacting semiconductor region, and oxide-isolated polysilicon gates are completely untouched (`0.0000 %` change during adjacent S/D silicidation).

## What did not change

- **TiSi₂ growth rates**, and the thickness of the one-step anneal in the calibrated decks.
- **Devices without Schottky contacts or resistive silicide:** currents of a test transistor are identical in the previous and the new Genius.

## Tests

`run_silicide_cosi2_nisi2.py` (including TiSi₂ growth, split anneals, restarts and dopants, 2D cross-oxide poly-gate isolation and masked `.str` restart) and `test_genius_silicides.py` (including TiSi₂ bars, diodes and a transistor, contact current against the mesh, high-doping 10¹⁹ cm⁻³ AC KCL and positive capacitance, plus source/drain convergence up to 2×10²⁰ cm⁻³) check many of the rows above against the literature and conservation laws. All SUPREM-IV and Genius parts of `tests/run_all.sh --quick` pass on the installed programs. No complete example flow was run again.

## Limits to know

- **Contact mesh:** use rows of 1–2 nm under a source/drain contact. Up to 40 nm the contact resistivity stays within a factor of 4 of the fine-mesh value for 3×10¹⁸ to 10²⁰ cm⁻³ (4.3 at 3×10²⁰). SUPREM-IV makes the rows below a growing silicide coarser when the columns are wide: 0.25 µm columns left a first row of 126 nm. Keep columns under a contact at 20 nm or less. Below 0.5 nm at 10²⁰ cm⁻³ or more, add `toler.relax=1e6` to the `METHOD` card.
- **Restart from a `.str` file** preserves the masked metal budget, but still loses growth below 1 nm and the nucleation progress. Save before the metal deposit or after the last silicide anneal when nucleation timing matters.
- **Density-gradient solver** (`quantum=on`): it puts silicon with 10²⁰ cm⁻³ 46 mV higher than the standard solver, with any contact. This is older than the silicide work; the FinFET and nanosheet examples were set up with it, so it was left alone.
- **Implant into silicide:** no range tables; use `montecarlo`.
- **Dopants in CoSi, NiSi and NiSi₂:** no usable diffusion data found; the values are copies or assumptions.
- **Push-out** was measured only for arsenic in NiSi. The other dopants, and CoSi and CoSi₂, use the same 7 nm.
- **Reading errors:** growth, contact resistivity and thesis curves were read from published figures. Expect a few °C, a few nm, 10–20 % in current, and a factor of 1.5 in contact resistivity.
- **Known from abstracts only:** Taur, Aboelfotoh, the TiSi₂ resistance ratio and heat capacity, Gas, Thomas, Pisch, Lien, d'Heurle, Lemang, Hensel and the 1 s NiSi anneals.

## Sources

| Used for | Source |
|---|---|
| TiSi₂ growth | [Hung et al., J. Appl. Phys. 54, 5076 (1983)](https://authors.library.caltech.edu/records/jkzvk-e8h39/files/HUNjap83.pdf); [TSUPREM-4 manual](https://sites.ecse.rpi.edu/courses/S23/ECSE-6300/supplements/TSuprem4_Manual.pdf) (rates, transport coefficient); [Ravindra et al., phys. stat. sol. (a) 140, 283 (1993)](https://web.njit.edu/~sirenko/PapersNJIT/PSS_283.pdf) (thickness ratio) |
| TiSi₂ contact resistivity | [Taur et al., IEEE Trans. Electron Devices (1987)](https://doi.org/10.1109/t-ed.1987.22965); [CBKR study, Electronics 14, 762 (2025)](https://doi.org/10.3390/electronics14040762) |
| TiSi₂ barrier | [Aboelfotoh & Tu, Phys. Rev. B 34, 2311 (1986)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.34.2311), 0.6 eV as quoted by the CBKR study |
| TiSi₂ resistivity, heat capacity | [arXiv:2012.13679](https://arxiv.org/pdf/2012.13679), Fig. S4A; [Bell Labs](https://www.nokia.com/bell-labs/publications-and-media/publications/electrical-transport-and-in-situ-x-ray-studies-of-the-formation-of-tisi-sub-2-thin-films-on-si); [C49 and C54 phases](https://nemanich.physics.asu.edu/sites/default/files/2022-01/1.360479.pdf); [heat capacity (1994)](https://doi.org/10.1063/1.358507) |
| TiSi₂ sheet resistance | UCB CMOS161 baseline report, section 2.2 |
| CoSi₂ growth | [Comrie et al., J. Appl. Phys. 113, 234902 (2013)](https://doi.org/10.1063/1.4811352) |
| NiSi growth | [Demeulemeester et al., J. Appl. Phys. 113, 163504 (2013)](https://doi.org/10.1063/1.4802738); [d'Heurle et al., J. Appl. Phys. 55, 4208 (1984)](https://doi.org/10.1063/1.333021); [Pilipenko (2021)](https://doklady.belnauka.by/jour/article/download/952/949) |
| NiSi₂ formation | [Lien, Nicolet, Lau, phys. stat. sol. (a) 81, 123 (1984)](https://doi.org/10.1002/pssa.2210810111); [thin-film limit, OSTI 1499543](https://www.osti.gov/servlets/purl/1499543) |
| Two-step cobalt recipe | [US 5,780,362](https://patents.google.com/patent/US5780362) |
| CoSi₂ diode | [Spraggs, thesis, University of Surrey (1993)](https://openresearch.surrey.ac.uk/view/delivery/44SUR_INST/12139360180002346/13140286530002346) |
| NiSi₂ diodes | [Hauenstein et al., J. Vac. Sci. Technol. A 4, 860 (1986)](https://authors.library.caltech.edu/records/12193/files/HAUjvsta86.pdf); [Tamura et al., J. Phys. Conf. Ser. 417, 012015 (2013)](https://doi.org/10.1088/1742-6596/417/1/012015) |
| Contact resistivity | [Stavitski et al., IEEE Electron Device Lett. 29, 378 (2008)](https://ris.utwente.nl/ws/files/6873332/stavitski_edl.pdf) |
| Boron from CoSi₂, silicide thickness | [Berkeley ERL-96-36 (1996)](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1996/ERL-96-36.pdf) |
| Dopants in CoSi₂ | [Gas et al., MRS Proc. 187, 131 (1990)](https://doi.org/10.1557/proc-187-131); [Thomas et al., J. Appl. Phys. 64, 2973 (1988)](https://doi.org/10.1063/1.341560); Pisch, MRS Proc. 402, 51 (1995) |
| Phosphorus at NiSi | Lemang et al., J. Appl. Phys. 123, 085106 (2018) |
| Resistivity | Hensel et al., Appl. Phys. Lett. 44, 913 (1984) |
| Tunnelling mass of electrons at CoSi₂/Si | [arXiv:2403.13986](https://arxiv.org/pdf/2403.13986) |
| Arsenic push-out at NiSi | Hoummada (2006), as shown in [SISPAD 2013, P14](https://in4.iue.tuwien.ac.at/pdfs/sispad2013/P14.pdf) |
| NiSi to NiSi₂ in short anneals | [MRS Proc., abstract](https://resolve.cambridge.org/core/journals/mrs-online-proceedings-library-archive/article/abs/suppression-of-nisitonisi2-transition-using-very-shorttime-rta-silicidation/54D0B928631A2ACCA58BB87031D11224) |
| CoSi | resistivity: [scite.ai record](https://scite.ai/authors/giancarlo-aprilesi-xReWPJ); thermal conductivity: [arXiv:2111.02189](https://arxiv.org/pdf/2111.02189); activation energy: Lau, Mayer, Tu, J. Appl. Phys. 49, 4005 (1978) |
