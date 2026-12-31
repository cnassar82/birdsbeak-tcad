# Literature

This is the list of published sources the code, data and decks depend on. The
`literature/` folder (local, excluded from git) holds personal copies of some papers,
their extracted text (`literature/text/`) and figure crops (`literature/img/`). The PDFs
are not committed; this list says where to get them. The process-flow documents the
decks are built from are in git, in `process_flows/`.

Each entry gives what it is used for and where; "local" means a copy is in
`literature/`.

## Implant tables and models

| Reference | Used for | Where |
|---|---|---|
| A. F. Tasch, H. Shin, C. Park, J. Alvis, S. Novak, "An improved approach to accurately model shallow B and BF2 implants in silicon", J. Electrochem. Soc. 136, 810–814 (1989). Local: `8903_JECS_DualPearson.pdf` | B and BF2 dual-Pearson moments (Tables I–II) and dose ratios (Figs. 5, 7); Fig. 4 SIMS for validation | `data/sup4gs.dual`, `tools/build_dual_table.py`, `doc/dual_pearson.md` |
| University of Texas at Austin dual-Pearson implant tables (Tasch group; SIMS fits in (100) Si over energy, tilt 0–10°, rotation 0–45° and dose) | P and As dual-Pearson data | `data/sup4gs.dual` (converted with `tools/build_dual_table.py --ut`) |
| K. Suzuki, R. Sudo, Y. Tada, M. Tomotani, T. Feudel, W. Fichtner, "Comprehensive analytical expression for dose dependent ion-implanted impurity concentration profiles", Solid-State Electron. 42, 1671–1678 (1998). Local: `suzuki1998.pdf` | Planned cross-check for the P, As and Sb channeling tails | `doc/dual_pearson.md` |
| C. Park et al., J. Electron. Mater. (1994): As dual Pearson | Data plan (not yet used) | `doc/dual_pearson.md` |
| Parab et al. (1995–96): B, BF2 and As at 1–15 keV, 0–10° tilt | Data plan (not yet used) | `doc/dual_pearson.md` |
| J. F. Ziegler, J. P. Biersack, M. D. Ziegler, SRIM-2013 / TRIM (srim.org) | Single-Pearson moments, lateral straggle, and the tilt table (TRIM at 0, 7, 10 and 30°) | `tools/srim_tables.py`, `data/sup4gs.tilt`, `tools/build_tilt_table.py` |

## Amorphization and solid-phase epitaxial regrowth

| Reference | Used for | Where |
|---|---|---|
| G. L. Olson, J. A. Roth, "Kinetics of solid phase crystallization in amorphous silicon", Mater. Sci. Rep. 3, 1–78 (1988) | Intrinsic Si(100) SPER velocity 3.07e8 cm/s × exp(−2.68 eV/kT) | `src/diffuse/sper.c`, `data/modelrc` (`sper.v0`, `sper.E`) |
| K. S. Jones, S. Prussin, E. R. Weber, "A systematic analysis of defects in ion-implanted silicon", Appl. Phys. A 45, 1–34 (1988). Local: `jones1988.pdf` | Effective threshold damage density for amorphization at room temperature; dynamic annealing of light ions | `src/implant/imp_damage.c`, `tools/srim_tables.py` (`CRITICAL_DOSE`) |
| Synopsys, Sentaurus Process User Guide (see below), implantation chapter | Amorphization threshold ≈ 25 % of the lattice density (1.15e22 cm⁻³) | `data/modelrc` (`amorph.thr`) |
| R. D. Rettmann, "Development of low temperature oxidation for crystalline silicon thin film transistor applications", M.S. thesis, Rochester Institute of Technology (2011), open access at RIT Scholar Works (scholarworks.rit.edu/theses). Local: `development-of-low-temperature-oxidation-for-crystalline.pdf` | Silicon-on-glass TFT process traveler (Appendix A, Lot 28): implant energies, Mo, ILD and metal thicknesses not given in the dissertation below | `decks/rit_siog_tft/` |
| C. J. Nassar, "Compact modeling of thin-film silicon transistors fabricated on glass", Ph.D. dissertation, Rochester Institute of Technology (2011). Local: `nassar2011_compact_modeling_siog_dissertation.pdf` | SiOG device process (Section 1.2: 50 nm LPCVD gate oxide, 200 nm film, implants, 600 °C 2 h anneal); measured W/L = 24/12 µm accumulation PFET transfer and output curves (Figs. 4.12–4.14, vector-extracted); fixed charge at the silicon–glass interface (Ch. 4); fringing-field barrier lowering through the glass (Ch. 5) | `decks/rit_siog_tft/` |

## Process simulators (manuals)

| Reference | Used for | Where |
|---|---|---|
| Synopsys, Taurus TSUPREM-4 User Guide, Z-2007.03 (2007); online copy at [RPI](https://sites.ecse.rpi.edu/courses/S23/ECSE-6300/supplements/TSuprem4_Manual.pdf) | TiSi2 silicide model and defaults (pp. 3-109–3-114, Tables A-3, A-9, A-42); default coefficients | `doc/ucb_cmos180_sti_plan.md` |
| S. P. Murarka, *Mater. Sci. Eng. R* **19**, 87–151 (1997); K. Maex & M. Van Rossum (eds.), *Properties of Metal Silicides* (INSPEC/EMIS Datareviews No. 14, 1995) | CoSi2, NiSi, and NiSi2 densities, molar volume/silicon consumption ratios (CoSi2: 3.64/3.52; NiSi: 1.83/2.22; NiSi2: 3.66/3.63), resistivities (15 / 15 / 45 µΩ·cm), Schottky barriers (0.65 / 0.65 / 0.66 eV), thermal and elastic constants | `core/src/capi.cpp`, `data/modelrc`, `Genius-TCAD-Open/src/material/{CoSi2,NiSi,NiSi2}/` |
| G. J. van Gurp & C. Langereis, *J. Appl. Phys.* **46**, 4301 (1975); A. Appelbaum, R. V. Knoell, S. P. Murarka, *J. Appl. Phys.* **57**, 1880 (1985); T. Barge, P. Gas, F. M. d'Heurle, *J. Mater. Res.* **10**, 1134 (1995) | CoSi2 parabolic growth kinetics ($K_0 = 2.0\,\text{cm}^2/\text{s}$, $E_a = 2.30\,\text{eV}$) | `core/src/capi.cpp` |
| C.-D. Lien, M.-A. Nicolet, S. S. Lau, *Phys. Status Solidi A* **81**, 123 (1984); F. M. d'Heurle et al., *J. Appl. Phys.* **55**, 4208 (1984); C. Lavoie et al., *Microelectron. Eng.* **70**, 144 (2003) | NiSi parabolic growth ($K_0 = 1.5\times 10^{-2}\,\text{cm}^2/\text{s}$, $E_a = 1.55\,\text{eV}$) and NiSi → NiSi2 transformation ($K_0 = 5\times 10^{-4}\,\text{cm}^2/\text{s}$, $E_a = 1.65\,\text{eV}$, $T_{\text{nuc}} = 700\,^\circ\text{C}$ c-Si / $350\,^\circ\text{C}$ a-Si) | `core/src/capi.cpp`, `src/oxide/geometry_core.c` |
| O. Thomas, P. Gas, F. M. d'Heurle et al., *J. Vac. Sci. Technol. A* **6**, 1736 (1988); V. Probst et al., *J. Electrochem. Soc.* **135**, 671 (1988); H. Jiang et al., *J. Appl. Phys.* **72**, 3802 (1992) | B/P/As/Sb diffusivities and segregation/snowplow across Si/CoSi2 and Si/NiSi/NiSi2 | `data/modelrc` |
| TSUPREM-4 2002.4, Appendix A (P in SiO2 from Ghezzo & Brown, J. Electrochem. Soc. 120, 146 (1973)) | Phosphorus diffusivity in oxide | docs on diffusion parameters |
| Synopsys, Sentaurus Process User Guide Y-2006.06, Mesh Generation chapter ([copy](https://dunham.ece.uw.edu/protected/PDFManual/data/sprocess_ug.pdf)) | Conservative field transfer and mesh smoothing | mesh docs |
| Silvaco, ATLAS User's Manual ([RIT copy](https://ridl.cfd.rit.edu/products/Manuals/Silvaco/atlas_users.pdf)) | Max-gm threshold extraction | electrical docs |

## Oxidation, point defects and diffusion

- **Oxidation:** H. Z. Massoud, J. D. Plummer, E. A. Irene, J. Electrochem. Soc. 132,
  2685 (1985). The thin-oxide growth regime.
- **Oxidation rate constants:** H. Z. Massoud, J. D. Plummer, E. A. Irene, J. Electrochem. Soc. 132,
  1745 (1985) (`literature/massoud1985.pdf`). Dry O2, (100)/(111)/(110), 800-1000 C, Table III and
  Fig. 2 (thickness vs time down to ~15 A); digitized for `decks/validation/oxidation_massoud1985`.
- **Oxidation-enhanced diffusion (OED):** M. Uematsu, H. Kageshima, K. Shiraishi,
  J. Appl. Phys. 89, 1948 (2001). The Si emission model and interstitial injection.
- **Self-diffusion and interstitialcy:**
  - A. Ural et al., Phys. Rev. Lett. 83, 3454 (1999);
  - A. Ural et al., Appl. Phys. Lett. 73, 1706 (1998).
- **Defect kinetics:** J. S. Jeng and S. T. Dunham, J. Appl. Phys. 72, 2049 (1992).
- **Five-stream diffusion (`method five.stream`):** S. T. Dunham, J. Electrochem. Soc. 139, 2628 (1992), as written in
  C. Hollauer, "Modeling of Thermal Oxidation and Stress Effects", Ph.D. thesis, TU Wien (2007), Ch. 4
  ([web](https://www.iue.tuwien.ac.at/phd/hollauer/); `literature/hollauer2007_thesis_ch4/node24.html`).
- **Phosphorus diffusion mechanism:**
  - H. H. Silvestri, H. A. Bracht, I. D. Sharp, J. Hansen, A. Nylandsted Larsen, E. E. Haller, "Simultaneous phosphorus and Si
    self-diffusion in extrinsic, isotopically controlled silicon heterostructures", MRS proceedings paper, OSTI 826112
    (`literature/silvestri2004_phosphorus_si_self_diffusion.pdf`): 950-1100 C, no implant damage; interstitials carry
    phosphorus up to 2e20 cm-3, no vacancy mechanism needed; the tail needs a positively charged mobile species.
  - X.-Y. Liu, W. Windl et al., "Ab-initio pseudopotential calculations of phosphorus diffusion in silicon", MRS proceedings
    ([abstract](https://www.cambridge.org/core/journals/mrs-online-proceedings-library-archive/article/abs/abinitio-pseudopotential-calculations-of-phosphorus-diffusion-in-silicon/D01254561C9CFEEADDC2E9A2F255DEAD);
    only the abstract read): 3.1 eV for the neutral, 3.4 eV for the positive P-I pair; at least 3.8 eV for (PV)0, 3.4 eV for (PV)-.
- **Phosphorus-interstitial clusters:** P. H. Keys, "Phosphorus-defect interactions during thermal annealing of ion implanted
  silicon", Ph.D. dissertation, University of Florida (2001) (`literature/keys2001_phosphorus_defect_interactions_dissertation.pdf`):
  40 keV P 1e14, 650-800 C; inactive, immobile clusters above a kink concentration, they take up interstitials. Not in SUPREM.
- **Damage after an amorphizing implant:** P. Fastenko, S. T. Dunham, B. Murphy (2000)
  (`literature/Fastenko_2000_amorphizing_arsenic_anneal.pdf`), and Sentaurus Process User Guide, Ch. 4 (`literature/sprocess_ug.pdf`):
  point defects in the regrown layer are at equilibrium, the "+1" interstitials remain only below the amorphous layer.
- **{311} defects as the TED source:** D. J. Eaglesham, P. A. Stolk, H.-J. Gossmann, J. M. Poate,
  Appl. Phys. Lett. 65, 2305 (1994) (`literature/eaglesham1994.pdf`). B delta-spike SIMS after a
  40 keV 5e13 Si implant, 815 C (Fig. 1); {311} interstitial content 5e13 exp(-0.024 t/s) (Fig. 4b);
  digitized for `decks/validation/ted_eaglesham1994`.
- **TED mechanisms (reference dataset):** P. A. Stolk et al., J. Appl. Phys. 81, 6031 (1997)
  (`literature/stolk1997.pdf`): {311} decay vs T (3.8 eV), +1.4 dose rule, trap-limited I diffusion in
  MBE Si, B clustering, C suppression; superlattice SIMS at 550-790 C.
- **Point-defect / B reactions:** N. E. B. Cowern et al., Phys. Rev. Lett. 69, 116 (1992)
  (`literature/cowern1992.pdf`): diffusion-limited I+B, B_i+V, I+V; vacancy-like traps ~2e16 in MBE Si.
- **TED interstitial budget:** P. A. Packan, J. D. Plummer, Appl. Phys. Lett. 56, 1787 (1990)
  (`literature/packan1990.pdf`): low-concentration B motion vs 29Si dose and temperature (Fig. 4).
- **TED of implanted B, static inactive peak:** N. E. B. Cowern, K. T. F. Janssen, H. F. F. Jos, J. Appl.
  Phys. 68, 6191 (1990) (`literature/cowern1990.pdf`): C_enh ~ n_i (Fig. 6), dose / time series at 800-900 C.
- **Surface as interstitial sink:** D. R. Lim, C. S. Rafferty, F. P. Klemens, Appl. Phys. Lett. 67, 2302 (1995),
  doi:10.1063/1.115133 (`literature/lim1995.pdf`): B-marker TED vs surface etch-back over 180 keV Si damage,
  800 C 2 h; lambda = D_I / k_I ~ 0.1 um (Fig. 2, digitized for `decks/validation/ted_lim1995`).
- **B TED vs anneal temperature, RTA:** A. E. Michel, W. Rausch, P. A. Ronsheim, R. H. Kastl, Appl. Phys. Lett.
  50, 416 (1987), doi:10.1063/1.98160 (`literature/michel1987.pdf`): 60 keV B 2e14, 800 C furnace and 900-1000 C
  RTA time series, RTA pre-anneals (Figs. 1-4, digitized for `decks/validation/ted_michel1987`, blind set).
- **Boron-interstitial clusters as interstitial buffer:** G. Mannino, N. E. B. Cowern, F. Roozeboom, J. G. M. van
  Berkum, Appl. Phys. Lett. 76, 855 (2000), doi:10.1063/1.125607 (`literature/mannino2000.pdf`): BICs gain ~1
  interstitial per clustered B during TED (sink at S > 1e4, weak source later); D_I C_I* = 0.014 cm-1 s-1 at
  600 C (from Cowern et al., PRL 82, 4460 (1999)).
- **Phosphorus trapping at Si/SiO2 (three-phase segregation):** F. Lau, L. Mader, C. Mazure, Ch. Werner,
  M. Orlowski, Appl. Phys. A 49, 671 (1989) (`literature/lau1989.pdf`): T_d = T X/(X + beta), T 7e14 cm-2,
  alpha 1/10, beta 2.1e19 cm-3; Y.-S. Oh, D. E. Ward, IEDM 1998, 509 (`literature/ohward1998.pdf`): kinetic flux,
  Table 1 (P: h 0.715 exp(-1.75/kT) cm/s, e/a 4e-3 exp(0.37/kT), 6.8e14 cm-2).  Used by the phosphorus trap model
  (suprem4/src/diffuse/Phosphorus.c P_trap_time; experiments/m50).
- **Implant damage classes (amorphizing implants, EOR loops):** K. S. Jones, S. Prussin, E. R. Weber, Appl. Phys.
  A 45, 1 (1988) (`literature/jones1988.pdf`): categories I-V (sub-threshold, end-of-range, SPE, clamshell,
  solubility); for the future S/D-implant (>= 1e15) scope, not used in the {311} calibration.
- **Transient-enhanced diffusion (TED):**
  - P. A. Stolk et al., J. Appl. Phys. 81, 6031 (1997): TED physics;
  - C. S. Rafferty et al.: the {311} defect model.
- **Boron–interstitial clusters:** L. Pelaz et al. and Aboy, Pelaz et al.
- **End-of-range loops:**
  - Zographos et al.;
  - I. Avci et al., J. Appl. Phys. 95, 2452 (2004).
- **Dopant activation:** Dunham et al.

## Silicides and Schottky contacts

Comparison of the models with these sources: `doc/silicide_literature_validation_20261230.md`.

| Reference | Used for | Where |
|---|---|---|
| L. S. Hung et al., J. Appl. Phys. 54, 5076 (1983), [PDF](https://authors.library.caltech.edu/records/jkzvk-e8h39/files/HUNjap83.pdf) | TiSi2 growth on amorphous silicon, source of TSUPREM-4's diffusivity | validation |
| N. M. Ravindra et al., Phys. Status Solidi A 140, 283 (1993), [PDF](https://web.njit.edu/~sirenko/PapersNJIT/PSS_283.pdf) | TiSi2 thickness per titanium thickness | validation |
| M. O. Aboelfotoh, K. N. Tu, Phys. Rev. B 34, 2311 (1986), [abstract](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.34.2311) | Barrier of TiSi2 on n-type silicon (0.6 eV, as quoted in Electronics 14, 762) | `Genius-TCAD-Open/src/material/TiSi2/` |
| Y. Taur et al., IEEE Trans. Electron Devices (1987), [doi](https://doi.org/10.1109/t-ed.1987.22965) (abstract); CBKR study, Electronics 14, 762 (2025), [doi](https://doi.org/10.3390/electronics14040762) | Contact resistivity of TiSi2 on n- and p-type silicon | validation |
| [arXiv:2012.13679](https://arxiv.org/pdf/2012.13679), Fig. S4A | Resistivity of C54 TiSi2 against temperature | `Genius-TCAD-Open/src/material/TiSi2/` |
| C. M. Comrie et al., J. Appl. Phys. 113, 234902 (2013), [doi](https://doi.org/10.1063/1.4811352) | CoSi2 growth on a 2 °C/min ramp; the nucleation delay of CoSi2 is fitted to its onset | `core/src/silicide.cpp` |
| J. Demeulemeester et al., J. Appl. Phys. 113, 163504 (2013), [doi](https://doi.org/10.1063/1.4802738) | NiSi growth on a 2 °C/min ramp; the NiSi prefactor is fitted to it | `core/src/silicide.cpp` |
| F. d'Heurle et al., J. Appl. Phys. 55, 4208 (1984), [doi](https://doi.org/10.1063/1.333021) (abstract) | Activation energy of NiSi growth | `core/src/silicide.cpp` |
| C.-D. Lien, M.-A. Nicolet, S. S. Lau, Phys. Status Solidi A 81, 123 (1984), [doi](https://doi.org/10.1002/pssa.2210810111) (abstract) | NiSi2: growth rate, and nucleation control on crystalline silicon | `core/src/silicide.cpp` |
| P. Gas et al., MRS Proc. 187, 131 (1990), [doi](https://doi.org/10.1557/proc-187-131) (abstract) | Boron diffusivity in CoSi2 | `data/modelrc` |
| Pisch, MRS Proc. 402, 51 (1995) (abstract) | Arsenic diffusivity in CoSi2 | `data/modelrc` |
| Hoummada (2006), as shown in [SISPAD 2013, P14](https://in4.iue.tuwien.ac.at/pdfs/sispad2013/P14.pdf) | Arsenic pushed ahead of NiSi (SIMS); segregation and range fitted to it | `data/modelrc`, `src/oxide/geometry_core.c` |
| Berkeley ERL-96-36 (1996), [PDF](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1996/ERL-96-36.pdf) | Boron out-diffusion from CoSi2; CoSi2 thickness | validation |
| N. Stavitski et al., IEEE Electron Device Lett. 29, 378 (2008), [PDF](https://ris.utwente.nl/ws/files/6873332/stavitski_edl.pdf) | Contact resistivity of NiSi on n- and p-type silicon (WKB with $m_t=0.19$ and $m_{lh}=0.16$; the hole mass was chosen with these data) | `Genius-TCAD-Open/include/bc/schottky_barrier.h` |
| Spraggs, thesis, University of Surrey (1993), [PDF](https://openresearch.surrey.ac.uk/view/delivery/44SUR_INST/12139360180002346/13140286530002346) | CoSi2/n-Si diode: I-V, temperature dependence, C-V | validation |
| R. J. Hauenstein et al., J. Vac. Sci. Technol. A 4, 860 (1986), [PDF](https://authors.library.caltech.edu/records/12193/files/HAUjvsta86.pdf) | NiSi2/n-Si(111) diodes, type A and type B | validation |
| J. C. Hensel et al., Appl. Phys. Lett. 44, 913 (1984) | Resistivity of CoSi2 and NiSi2 against temperature | `Genius-TCAD-Open/src/material/` |

## Numerics and meshing

- **Robustness of the original code:** Oda et al., IEICE Trans. Electron. E75-C, 150
  (1992). SUPREM robustness (incompressibility).
- **Anisotropic mesh metric:** Wessner et al., IEEE Trans. CAD (2006).
- **Conservative interpolation:**
  - Farrell et al., conservative interpolation via supermesh construction, Comput.
    Methods Appl. Mech. Eng. (2009);
  - Alauzet et al., mesh adaptation and P1-conservative interpolation.
- **Triangle quadrature:** D. A. Dunavant, Int. J. Numer. Methods Eng. 21, 1129 (1985).
- **Libraries:** CGAL (Mesh_2, Polygon Mesh Processing), Clipper2, PETSc (SNES, TS).
  These are software, cited in the code where used.

## Process flows (in git, `process_flows/`)

**RIT** (L. Fuller):
- `SubCmos2014_0p5um.pdf`;
- `AdvCmos2014_0p25um.pdf`;
- `PMOS150.pdf` and `SHORT_CAD_PMOS150.pdf`;
- the two 100 nm (Leff) CMOS theses.

**UCB:**
- `ERL-00-61.pdf`: L. Voros, UCB/ERL M00/61 (2000), 1 µm baseline;
- `baselinerptIV.pdf`: A. Horvath, S. Parsa, H.-Y. Wong, UCB/ERL M05/15 (2005), 0.35 µm
  with TSUPREM4 and MEDICI decks;
- `EECS-2008-168.pdf`: L. Petho, A. Pongracz, UCB/EECS-2008-168 (2008), CMOS180 with
  the STI split.

**RPI:** `FinalProjectReport.pdf`: S. Thayaaparan, "CMOS Process Flow at 180nm, a
Sentaurus TCAD Study" (2025).
