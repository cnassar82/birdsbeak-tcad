# Five-stream dopant diffusion with its own phosphorus values (Open_TCAD, 2026-12-27).  EXPERIMENTAL, NOT CALIBRATED.
# Use in a deck after 'initialize' and after any other model file:
#     source <Open_TCAD>/suprem4/data/models/five_stream.mod
# and give the amorphizing phosphorus source/drain implant (3e15 cm-2, 40 keV) its fitted damage: plus.n=0.058
#
# Opt-in: nothing loads this file by itself, and the two.dim and fermi decks do not use these values.  Do not switch back
# to two.dim later in the same deck: Dix and act.* below are read by every model and would stay in force.
#
# Fitted 2026-12-27 to the N+ source/drain of UCB CMOS161 and CMOS180 (same recipe): SRP below 2e19 cm-3 within a factor
# 1.53 (rms) and 44 ohm/sq (measured 40 and 52); two.dim refitted the same way: 1.87 and 62-68 ohm/sq.
# Known limits (suprem4/doc/srp_old_vs_new_diffusion_20261227.md, section 8):
#   - needs high-concentration phosphorus to move on vacancies (the defaults Dvm, Dvmm); the literature says interstitials;
#   - not better than two.dim on data outside the fit: phosphorus 1e14 at 750 C (Keys 2001), boron TED (Michel 1987);
#   - plus.n=0.058 is wrong for implants that do not amorphize (about 1).
method five.stream

# Phosphorus diffusivity on neutral interstitials.  Constructed, not published: SUPREM's value at 1100 C (n-well drive-in)
# and 7 times SUPREM's at 750 C, as Christensen et al., MRS Proc. 669 (2001) and Keys' SIMS require.
phosphorus silicon Dix.0=0.01265 Dix.E=2.983
# Barrier of P + I -> PI for interstitials the P+ ion does not attract (I0, I+).
interst silicon phosphorus pair.bar=0.69
# Activation after the source/drain RTA.
phosphorus silicon act.thresh=4.41e18 act.tau.0=2.163e-13 act.tau.E=4.0
