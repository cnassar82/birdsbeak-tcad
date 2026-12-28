# Five-stream dopant diffusion and implant-damage physics (Bird's Beak TCAD, fitted 2026-12-27 and -28).
# Use in a deck after 'initialize' and after any other model file:
#     source <birdsbeak-tcad>/suprem4/data/models/five_stream.mod
# Uses physical plus.n=1 for all implants (no per-implant plus.n=0.058 or plus.n=0 hacks).
#
# Opt-in: nothing loads this file by itself, and the two.dim and fermi flows are byte-identical
# to release/v0.47.  Do not switch back to two.dim later in the same deck: the cards below stay
# in force for subsequent diffuse steps.
#
# Experimental, not calibrated: on UCB CMOS161 the PMOS threshold and current are worse than with two.dim.
# Fitted jointly to UCB CMOS161 & CMOS180 1D SRP (all 8 columns: nch, pch, nsd, psd,
# both surface 50-130 nm and deep tail/well 130-2000 nm), Keys 2001 (P 1e14 40 keV, 750 C), and
# Michel 1987 (14 boron TED anneals, 800-1000 C):
#   - Reversible {311} clusters (s311, Stolk 1997) + connected-pocket Type-I / Type-II EOR
#     dislocation loops with Gibbs-Thomson stability scaling (sloop, loop.dmin, loop.cmin;
#     Sentaurus LoopEvolution Eqs. 327, 330, 331).
#   - Realistic vacancy D_V and C_V* preserving SUPREM's D_V*C_V* self-diffusion product, with
#     SPER regrown-layer defect equilibration (Sentaurus diffPreProcess Eqs. 381-382).
#   - Pure interstitial-mediated phosphorus diffusion (Dix, Dim, Dimm; Dvm = Dvmm = 0,
#     Silvestri & Bracht 2004) with finite pair-formation barrier (pair.bar) and
#     phosphorus-interstitial clusters (PICs, Keys 2001 C_enh).
#   - Boron-interstitial clusters (BICs) with simultaneous formation and thermal dissolution
#     (cl.ac, cl.fac, cl.tau; Pelaz 1999 / Mirabella 2004).
#   - Interstitial surface recombination preserving modelrc's oxidizing Ksurf * Krat * Cstar
#     product at every temperature, so OED is that of method two.dim (Carroll & Sturm theta).

method five.stream

# Point defects: interstitials (Keys/Michel Cstar & inert Ksurf; Krat keeps modelrc's Ksurf * Krat * Cstar at every
# temperature, so theta gives the same OED as with method two.dim)
interst silicon Cstar.0=5.45005e17 Cstar.E=1.11691
interst silicon /oxide Ksurf.0=2.5000e-3 Ksurf.E=0.0 Krat.0=1.8671e10 Krat.E=2.4153
interst silicon /gas   Ksurf.0=2.5000e-3 Ksurf.E=0.0 Krat.0=1.8671e10 Krat.E=2.4153

# Vacancies: realistic D_V and C_V* conserving SUPREM's D_V * C_V* = 3.025e22 exp(-4.003/kT)
vacancy silicon D.0=1.0 D.E=1.80 Cstar.0=3.025e22 Cstar.E=2.203

# Reversible {311} clusters (S_311(900 C) = 240, E = 1.10 eV) + Type-II EOR / Type-I dislocation loops
# (S_EOR(900 C) = 78, E = 0.65 eV; loop.dmin = 8.2e21 cm-3 below amorph.thr=1.15e22; loop.cmin = 4.5e19 cm-3)
interst silicon s311.0=4.5142e-3 s311.E=1.10 s311.rc=5.0e-8
interst silicon sloop.0=1.2584e-1 sloop.E=0.65 loop.dmin=8.2e21 loop.cmin=4.5e19

# Phosphorus: pure P-I diffusion (Silvestri & Bracht 2004) + pair barrier
phosphorus silicon Dix.0=0.01265 Dix.E=2.983 Dvx.0=0.0 Dvx.E=0.0
phosphorus silicon Dim.0=4.44    Dim.E=4.00  Dvm.0=0.0 Dvm.E=4.00
phosphorus silicon Dimm.0=44.2   Dimm.E=4.37 Dvmm.0=0.0 Dvmm.E=4.37
interst silicon phosphorus pair.bar=0.75

# Phosphorus activation (metastable SPER ceiling, solid solubility, transient kinetics)
phosphorus silicon spe.max=1.75e20 act.tau.0=1.2e-15 act.tau.E=4.0 act.thresh=5.0e19
phosphorus ss.temp=800  ss.conc=7.2e19  ss.clear
phosphorus ss.temp=900  ss.conc=1.0e20
phosphorus ss.temp=1000 ss.conc=1.40e20
phosphorus ss.temp=1100 ss.conc=1.82e20

# Phosphorus interface trapping (Oh & Ward, IEDM 1998)
phosphorus silicon trap.max=1.4e14 trap.h.0=0.715 trap.h.E=1.75 trap.r.0=4.0e-3 trap.r.E=0.37

# Phosphorus-interstitial clusters (PICs; Keys 2001 C_enh with Ea = 0.90 eV, tau(1050 C) = 25 s)
phosphorus silicon pcl.ac=4.5e-8 pcl.fac=1.0 pcl.c0=1.8e23 pcl.cE=0.90 pcl.tau.0=1.4665e-14 pcl.tau.E=4.0 pcl.n=0.5 pcl.mmax=0.0

# Boron: fitted diffusivity, transient activation, and BICs with high-T dissolution (tau(1050 C) = 0.55 s, Ea = 4.5 eV).
# act.tau.0 was fitted 2026-12-28 to the CMOS180 P+ SRP alone (3e15 20 keV, 1050 C 5 s); the CMOS161 P+ SRP is a blind check.
# With this act.tau.0 the P+ SRP no longer depends on the cl.* values, so it does not test them.
boron silicon Dix.0=0.347 Dix.E=3.46 Dip.0=0.41 Dip.E=3.46
boron silicon act.tau.0=7.2e-15 act.tau.E=4.0 act.thresh=1.0e19
boron silicon cl.ac=1.1e-8 cl.fac=4.5 cl.tau.0=4.0079e-18 cl.tau.E=4.5 cl.n=0.0 cl.mmax=0.0
