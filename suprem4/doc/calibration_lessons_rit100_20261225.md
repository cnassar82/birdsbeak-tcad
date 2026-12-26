# Calibrating a deck: lessons from RIT 100 nm

25 December 2026. Source: `decks/rit_advcmos100`, its report `docs/examples/rit_advcmos100.html`, and the one-column runs named below.

## What carries over

Match the doping step by step before you look at currents. In RIT 100 nm, two wrong settings that cancelled gave the right drive current twice.

- **An implant damage factor belongs to a dose.** `plus.n=1` was fitted at 5e13 cm⁻² and is far too strong at 5e15.
- **Check implants that pass an oxide right after the implant.** SUPREM's channelling rule was wrong for the wells and right for the extensions of the same deck.
- **A current error with the right threshold points to the junction edge or the mobility.** An error in both points to the channel doping or the mesh.
- **Compare cuts at the same depth.** A cut 15 nm too shallow turned a 3 nm difference into 8 nm.
- **Know the mesh error before you judge the match.** Here the grid alone moved the drive current by 10 to 20 %.

**Do not copy this deck's settings to a deck that is compared with measured wafers.** RIT 100 nm reproduces another simulation, Athena and Atlas with their defaults. That includes no damage-enhanced diffusion, Atlas' version of the mobility, and a boron solubility at 700 °C read from the thesis.

## Order of work

This order finds a wrong step before its error reaches the currents.

1. **Pin down the reference.** Write down the device, the supply voltage and the doses, and whether each number is measured or simulated. The RIT slides and the RIT thesis describe the same transistor with different well doses (1.5 V and 1.2 V, thresholds 0.567 and 0.479 V).
2. **List the settings the deck does not show.** SUPREM's `modelrc` switches on calibrated values that a deck never mentions, see *Diffusion*.
3. **Compare the profiles in process order.** Look at each implant before its anneal. The first step that differs is the one to fix.
4. **Test one column first.** A one-dimensional run takes seconds and answers most implant and diffusion questions.
5. **Put the reference doping into your finished transistor,** one region at a time: channel, extensions, source/drain. This shows which difference matters for the currents.
6. **Then set the mobility,** at the longest gate first.
7. **Repeat the final run on another mesh.** The change is the smallest difference you can still interpret.
8. **Label every number as fitted or blind,** also a switch that you chose after seeing the comparison.

## What moves the threshold, what moves the current

The threshold tells the causes apart. The junction edge and the source/drain leave it alone; the channel doping and the mesh move it together with the current.

| One change in RIT 100 nm (125 nm drawn gate, 1.2 V) | Threshold (magnitude) | Drive current |
|---|---|---|
| NMOS extension edges 6 nm further under the gate, each side | −1 mV | +9 % |
| PMOS extension edges 3 nm less far under the gate, each side | 0 mV | −8 % |
| NMOS channel boron from the thesis, about 10 % lower at the surface | −36 mV | +13 % |
| NMOS source/drain from the thesis, about 25 nm deeper | 0 mV | 0 % |
| NMOS mobility: local field instead of the average field at the gate dielectric | +7 mV | +14 % |
| NMOS solved on the thesis' coarse grid instead of our refined mesh | −65 mV | +20 % |
| PMOS solved on the thesis' coarse grid instead of our refined mesh | −32 mV | +10 % |

**For longer gates:** the edge effect is roughly twice the shift divided by the channel length. A 6 nm shift per side is then worth about 3 % at 0.35 µm. This is an estimate from the two edge tests above, not a simulation.

## Reading the reference

Most of our wrong turns were reading errors, not model errors.

- **Read junctions from cross-sections when the source prints them.** The thesis' cross-sections have 2.3 nm per pixel sideways, its plots along the surface 6 nm.
- **Find out how deep a cut along the surface lies.** The thesis does not say. We found it by comparing its values with our profile at several depths: 14 to 22 nm.
- **Check the depth zero of line plots.** The thesis' plots put all four junctions 6 to 8 nm shallower than its cross-sections. Give both numbers as a range.
- **Look for contradictions inside the source.** The thesis' table gives subthreshold swings of 108 and 96 mV/dec, its own curves 80. Its text and its appendix differ in some doses and energies. Choose one, and write down which.
- **Know the defaults of the other program.** We took the keyword `crystal` on some implants for a clue. It is Athena's default everywhere.
- **Check its grid.** The thesis' transistor decks have 10 nm between grid lines at the junction edges and only 0.5 µm of silicon. A smaller difference than that spacing means little.

## Implants through an oxide

SUPREM assumes that an oxide scatters part of the ions out of the crystal channels. The rule is an estimate and was never fitted to profiles measured through an oxide. `dechannel=false` on the implant card switches it off. Details: [dual_pearson.md](dual_pearson.md).

Boron 1e14 cm⁻² at 45 keV through 43 nm of oxide, the channel implant of RIT 100 nm:

| Method | Mean depth in silicon (nm) |
|---|---|
| SUPREM, default rule | 117 |
| TRIM, no crystal channels | 123 |
| SUPREM, `dechannel=false` | 133 |
| Thesis (Athena, Fig. 35, p-well subtracted) | 136 |
| MDRANGE, crystal Monte Carlo | 156 |

For the wells of RIT 100 nm the default was wrong. For the extensions, 20 keV through 25 nm of oxide, it was right: the junctions were 28 nm (arsenic) and 27 to 30 nm (BF₂) deep after the implant, against 28 and 30 nm in the thesis. With the switch they were 36 to 37 nm deep.

- **Decide per implant, not per deck.** Compare the junction or the mean depth right after the implant with the reference.
- **Without a reference profile, run TRIM through the same oxide.** TRIM has no channels, so a mean depth clearly below TRIM's is suspicious.
- **MDRANGE is a check, not a target.** On bare silicon it is 7 % deeper than the measured tables.
- **The switch also narrows the sideways spread behind an oxide,** for 20 keV arsenic from 7.8 to 6.3 nm (TRIM: 5.6 ± 0.3 nm). That moves the junction edge under the gate.
- **It only affects `dualpearson` implants.**

## Diffusion

Check the damage factor and the hidden defaults before you touch a diffusivity.

- **Damage factor:** the UCB CMOS161 fits give `plus.n=1` at 5e13 cm⁻², and 0.05 (boron) to 0.065 (phosphorus) at 3e15. Using 1 on this deck's 5e15 extension shortened the channel and gave 316 µA/µm, near the thesis' 299 by accident. With the high-dose factor it was 189, which exposed the other errors.
- **Hidden defaults:** `modelrc` switches on activation kinetics (`act.tau`), activation limits in poly (`act.poly`) and interstitial traps. Deleting such a card from a deck restores the default; it does not switch the model off. To switch them off, write `act.tau.0=0`, `act.poly=0` and `trap silicon enable=false`.
- **Silicon depth:** with `method full.cpl` use the real depth, at least a few micrometres. The boron extension junction lies at 54 nm in 0.5 µm of silicon and at 48 nm in 4 µm, because interstitials cannot escape from the thin layer. With `method fermi` and `two.dim` it stays at 52 nm.
- **Interfaces:** also with `full.cpl`, the rate at which an interface absorbs interstitials moves the junctions. On the thesis' grid, a gate oxynitride as slow as oxide moved the boron edge 7 nm further under the gate and the junction 13 nm deeper. A faster oxide above the extension also made it deeper, so the direction depends on the interface.
- **Published interface rates are model inputs.** Change them only with a profile that shows it, not to repair a current.

## Mobility and mesh

### Mobility

Choose the mobility model by what the deck is compared with.

- **Compared with Atlas' `cvt`:** use Lombardi with the field at each point (`ESurface=false`) and Atlas' hole formula. This raised the drive current by 14 % (NMOS) and 8 % (PMOS). The cards are in [device-simulation.md](../../docs/device-simulation.md).
- **Compared with measured wafers:** keep the IALM mobility that the measured decks share. The Atlas cards say nothing about real silicon.
- **Copy the material constants too.** For this comparison they were the oxynitride permittivity (7.5, our exporter writes 6.5), the silicon band gap (1.08 eV) and no band-gap narrowing.

### Mesh

- **Repeat the final run on a coarser or finer mesh,** once in SUPREM and once in Genius. They act separately.
- **SUPREM refines a coarse deck grid by itself.** Set `SUPREM4_AUTO_REGRID=0` when you want to test a grid as written.

### Setup errors that look like model errors

- **Floating body:** a changed select mask doped the well tap, and DIBL rose from 3 to 22 mV/V. Check that the source metal touches both the source and the well.
- **Beam direction:** a reference that mirrors half a transistor has the tilted beam pointing at the gate on both sides. A normal implant with four rotations does not.

## Where to look first in the other decks

Check the boron implants first. In all six boron cases we ran, SUPREM's default is shallower than TRIM, by 4 to 21 %. Phosphorus is mixed (−10 to +9 %), and arsenic is not too shallow.

| Implant, oxide it passes | Deck and purpose | TRIM (nm) | SUPREM default (nm) | `dechannel=false` (nm) |
|---|---|---|---|---|
| Boron 35 keV, 100 nm | RIT Sub-CMOS, PMOS channel | 55 | 43 | 56 |
| Boron 60 keV, 100 nm | RIT Sub-CMOS, both channels | 122 | 112 | 125 |
| Boron 30 keV, 48 nm | RIT 0.25 µm, NMOS channel | 74 | 64 | 82 |
| BF₂ 50 keV, 25 nm | UCB CMOS161 and 180, NMOS channel | 28 | 25 | 29 |
| Boron 60 keV, 25 nm | UCB CMOS161 and 180, p-well | 182 | 176 | 190 |
| Phosphorus 60 keV, 48 nm | RIT 0.25 µm, PMOS channel | 45 | 41 | 50 |
| Phosphorus 30 keV, 25 nm | UCB CMOS161 and 180, PMOS channel | 23 | 22 | 32 |
| Arsenic 30 keV, 8 nm | UCB CMOS161 and 180, NMOS LDD | 19 | 19 | 32 |

The numbers are mean depths in silicon right after the implant, from one-column runs with nominal oxide thicknesses. TRIM (about 1500 ions each) is not a measurement; in a real crystal the mean lies deeper.

1. **RIT 0.25 µm Advanced CMOS is the best next candidate.** Its reference is also Athena and Atlas, with profiles both with and without the threshold implant. It uses the IALM mobility for measured wafers, so decide first whether it should follow Atlas instead.
2. **RIT Sub-CMOS has the largest boron difference,** in the 35 keV implant that adjusts the PMOS threshold. The measured lot left that implant out, so its curves cannot decide this case. For the measured NMOS, try the switch on the 60 keV implant; expect a lower threshold.
3. **UCB CMOS161 and CMOS180: keep the default.** Its arsenic and phosphorus agree with TRIM, and the BF₂ channel implant would move by only 4 nm. These decks were fitted with the default, so a change means a new fit.
4. **FinFET and nanosheet decks:** they also compare with simulations and use the Lombardi mobility. Check which electric field the reference simulator takes.
5. **RIT PMOS 150, NPN and SiOG TFT:** the switch changes nothing there.

## Still open

Do not calibrate another deck to these points; their causes are unknown.

- In the spike anneal our boron ends 3 nm too far under the gate, and our arsenic moves 6 nm sideways instead of 12.
- With the thesis' junction edges our currents are still 5 % (NMOS) and 10 % (PMOS) too high.
- The NMOS source/drain junction is 75 nm deep, in the thesis 102 to 109 nm.
- SUPREM's channelling rule needs profiles measured through an oxide. Until then, the choice between the default and `dechannel=false` is a judgement for each implant.
