---
title: "CoSi₂, NiSi and NiSi₂ modules against literature"
date: "2026-12-30"
---

The first version of this report listed ten findings. All ten have been worked on, tunnelling through Schottky barriers has been added and is on by
default, and a subsequent physics and solver audit replaced the shifted-parabola WKB approximation with the exact image-rounded parabolic barrier,
removed the fitted hole tunnelling mass in favour of the silicon light-hole mass, fixed AC and transient Schottky carrier-storage signs, and closed
2D push-out and restart edge cases in SUPREM-IV. This version compares the modules before and after. "Before" is v0.5.1 with the first version of the silicide modules.

## Result

**The CoSi₂ diode on n-type silicon, NiSi contacts on p⁺ silicon, and the usual two-step cobalt process now agree with
the literature without fitted tunnelling masses.** Diodes on p-type silicon now behave as theory requires; I had no measured p-type curve to compare with. What is still off:

- **Boron leaving CoSi₂ is 1.6 to 4 times too low** (before: about 40 to 170 times).
- **NiSi on uniform abrupt n⁺ silicon (`0.65 eV`) is 7 to 65 times more resistive than Stavitski's As/P-implanted TLM data** (~70–90 meV effective barrier offset, consistent with interfacial dopant snowplow and barrier lowering not present in a uniform abrupt 0.65 eV contact). An earlier shifted-parabola WKB approximation accidentally hid this offset by subtracting the peak image lowering across the entire barrier width while degrading low-doping diodes and forcing a fitted hole mass of `0.49`.
- **The CoSi₂/n-Si forward current is within 2 % at 0.1 V** (`2.60×10⁻³` vs `2.65×10⁻³ A/cm²`) and 29 % high at 0.15 V (improved from +17 % and +54 % after fixing the image-rounded WKB barrier).
- **CoSi₂ from 14.3 nm Co is 11 % too thick**, as before. The model uses full stoichiometric thickness.
- **NiSi₂ on (100) silicon needs `WorkFunction=4.71`.** The default is for (111) silicon, and would give a current about 100 times too low.
- **CoSi has two unverified values:** the growth prefactor is only bounded from below, and the 0.68 eV barrier has no source I could check.

### Every comparison

"Fitted" means the model was adjusted to that measurement, so agreement there proves nothing. All others are blind.

| # | Quantity | Literature | Before | Now | |
|---|---|---|---|---|---|
| 1 | CoSi₂/n-Si current, 0.1 V forward, 290 K (A/cm²) | 2.65×10⁻³ | 2.72×10⁻³ | 2.60×10⁻³ | **good** (−2 %) |
| 2 | CoSi₂/n-Si current, 0.1 V reverse, 290 K (A/cm²) | 6.3–7.2×10⁻⁵ | 5.3×10⁻⁵ | 5.4×10⁻⁵ | good |
| 3 | CoSi₂/n-Si reverse current, 10 V / 0.1 V | 3.7–6.9 | 1.8 | 2.2 | fair (edge leakage not modelled) |
| 4 | CoSi₂/n-Si reverse current, 400 K / 280 K | 3100 | 4800 | 4100 | fair |
| 5 | CoSi₂/n-Si ideality | 1.04–1.07 | 1.02–1.04 | 1.02–1.03 | good |
| 6 | CoSi₂/n-Si built-in voltage from C-V (0.64 eV set) | 0.353–0.380 V | `ACSWEEP` aborted | 0.363 V | **good** |
| 7 | p-Si Schottky current at 0 V, 10¹⁶ cm⁻³ (A/cm²) | 0 (theory) | −0.042 | 10⁻¹⁵ | **fixed** |
| 8 | NiSi contact on n⁺, 1.2×10¹⁹ to 1.9×10²⁰ cm⁻³ | 4×10⁻⁶ to 2×10⁻⁹ Ω·cm² | 10⁵–10⁶ times too high | 7 to 65 times high (uniform 0.65 eV) | blind; ~80 meV offset (no snowplow) |
| 9 | NiSi contact on p⁺, 10¹⁹ to 3×10²⁰ cm⁻³ | 1.5×10⁻⁵ to 5×10⁻⁹ Ω·cm² | 10⁴–10⁵ times too high | 1.6 to 3.0 times (0.95× at 6×10¹⁸) | **good** (blind, <i>m</i><sub>lh</sub> = 0.16) |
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

## Schottky contacts

![](silicide_literature_validation_20261230/fig3_diode_n.png)

*Left: CoSi₂ against a University of Surrey thesis. Right: NiSi₂ against Hauenstein 1986. With the exact image-rounded WKB barrier, CoSi₂ matches 0.1 V forward within 2 % and NiSi₂ is 2.0–2.5 times high (18–24 meV, about 10 meV of which is the image-force lowering already contained in an I-V barrier height).*

![](silicide_literature_validation_20261230/fig4_diode_p.png)

*Expected curve: an n-type diode with the same 0.47 eV barrier, scaled by the ratio of Richardson constants (30/110).*

![](silicide_literature_validation_20261230/fig5_contact_resistivity.png)

*Contact resistivity of NiSi (Stavitski 2008) with exact image-rounded WKB and unadjusted silicon band masses (m_t = 0.19, m_lh = 0.16). Right: p⁺ Si agrees within a factor of 1.0–3.0 from 6×10¹⁸ to 3.1×10²⁰ cm⁻³. Left: uniform abrupt 0.65 eV n⁺ Si sits parallel above the As/P-implanted TLM data by ~70–90 meV (interfacial dopant snowplow / barrier lowering is not included in the uniform contact simulation).*

What changed in Genius:

- **Tunnelling.** All energies through the exact image-rounded parabolic barrier *V*(*x*) = φ − *Ex* + *ax*² − *c*<sub>im</sub>/*x* are added up (WKB with closed-form cubic turning points and 8-point Gauss-Chebyshev quadrature, with *c*<sub>im</sub> smoothly screened toward flat-band so d*D*/d*V*<sub>bend</sub> < 1 everywhere). Thermionic, thermionic-field and field emission are one model. It is on by default; `physics schottky_tunneling=off` switches it off. Neither mass is fitted: electron transverse mass `0.19`, light-hole mass `0.16`.
- **p-type silicon.** The image force now lowers the barrier in the right direction. No current flows at 0 V.
- **High doping.** The emission terms use the same band-gap narrowing and Fermi statistics as the rest of the solver.
- **Resistive silicide.** The wrong boundary name is corrected, and results equal the plain Schottky contact. Resistivity uses the local lattice temperature *T*<sub>l</sub> (with full AD derivatives for electro-thermal solvers) and rises with temperature: CoSi₂ +37 %, NiSi +22 %, NiSi₂ +13 % at 400 K.
- **Convergence on source/drain doping.** With tunnelling, solves at 3×10¹⁹ cm⁻³ and above first failed when started the way the workbench does it. Three causes were found and fixed: the Poisson starting solution kept the full barrier, the barrier followed the nodal carrier density in a loop, and coarse or wedge-shaped 2D Voronoi cells (`vol/S` much larger than the depletion width) amplified the surface charge field by orders of magnitude. Bounding the Gauss-law space-charge depth smoothly by the 1D depletion/Debye screening depth keeps resolved fine-mesh nodes exact while eliminating the 2D Voronoi oscillation. All test cases up to 2×10²⁰ cm⁻³ (both Fermi and Boltzmann) now converge.
- **`ACSWEEP` and transient KCL.** `ACSWEEP` no longer aborts and now includes the boundary control-volume carrier storage term ±*j*ω*e*(δ*n* − δ*p*)·vol in both `SchottkyContact` and `MetalSchottkyInterface`, preserving positive capacitance and AC KCL to < 10⁻⁷ even at 10¹⁹ cm⁻³ with tunnelling enabled (previously negative capacitance and 2700 % KCL error). The pre-existing transient hole-storage sign error was also fixed across all DDM, EBM, and MIX Schottky boundaries.

One `SchottkyContact` card now covers diodes and source/drain silicide. Do not add `contact_res` to the same contact.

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
- **CoSi₂ and anneals from 500 to 700 °C.** SUPREM skips dopant diffusion below 700 °C. With CoSi₂ in the structure it now solves these anneals (including ramps crossing 700 °C), and the active doping of the silicon is kept on sub-700 °C holds. At 600 °C this gives 3.4×10¹³ cm⁻² instead of 2.9×10¹² (measured 0.85–1.5×10¹⁴).

![](silicide_literature_validation_20261230/fig6_arsenic_push_out.png)

*Arsenic before and after NiSi formation (SIMS, Hoummada 2006, as shown in SISPAD 2013). Inside the NiSi the model is flat where the measurement dips.*

- **Push-out.** A growing Co or Ni silicide pushes dopants ahead of it. Two values were fitted to arsenic in NiSi: 1/10 stays in the silicide, and the rest spreads over 7 nm. The dose is conserved per reacting semiconductor region, and oxide-isolated polysilicon gates are completely untouched (`0.0000 %` change during adjacent S/D silicidation).

## What did not change

- **TiSi₂:** output is identical to the previous build, line for line. The calibrated decks use it, so its model was left alone, although its interface also lets almost no dopant through.
- **Devices without Schottky contacts:** currents of a test transistor are identical in the previous and the new Genius.

## Tests

`run_silicide_cosi2_nisi2.py` (13 checks, including 2D cross-oxide poly-gate isolation and masked `.str` restart) and `test_genius_silicides.py` (including high-doping 10¹⁹ cm⁻³ AC KCL and positive capacitance, plus source/drain convergence up to 2×10²⁰ cm⁻³) check many of the rows above against the literature and conservation laws. All SUPREM-IV and Genius parts of `tests/run_all.sh --quick` pass on the installed programs. No complete example flow was run again.

## Limits to know

- **Contact mesh:** use 1–2 nm rows under a source/drain contact to resolve the potential profile (the Gauss-law space-charge depth is now bounded by the 1D screening depth, preventing runaway fields on coarse or skewed cells). Below 0.5 nm at 10²⁰ cm⁻³ or more, add `toler.relax=1e6` to the `METHOD` card.
- **Restart from a `.str` file** preserves the masked metal budget, but still loses growth below 1 nm and the nucleation progress. Save before the metal deposit or after the last silicide anneal when nucleation timing matters.
- **Implant into silicide:** no range tables; use `montecarlo`.
- **Dopants in CoSi, NiSi and NiSi₂:** no usable diffusion data found; the values are copies or assumptions.
- **Push-out** was measured only for arsenic in NiSi. The other dopants, and CoSi and CoSi₂, use the same 7 nm.
- **Reading errors:** growth, contact resistivity and thesis curves were read from published figures. Expect a few °C, a few nm, 10–20 % in current, and a factor of 1.5 in contact resistivity.
- **Known from abstracts only:** Gas, Thomas, Pisch, Lien, d'Heurle, Lemang, Hensel and the 1 s NiSi anneals.

## Sources

| Used for | Source |
|---|---|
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
