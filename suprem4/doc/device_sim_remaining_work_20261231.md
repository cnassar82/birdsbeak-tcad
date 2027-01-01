# What remains after the device-simulation plan

2026-12-31, branch `genius-traps-reliability`. All seven parts of the plan are finished and the device mesh follows the channel doping. This
list is ordered by what blocks a release, then by what makes results better.

## 1. Before a release

| # | What | Why | Needs |
|---|---|---|---|
| 1 | Review and merge the branch | 9 commits of code on top of v0.6.0, plus this list; GitHub runs no checks on a branch of this name | a pull request to `main` or a `release/*` branch starts them |
| 2 | Rerun the examples and their reports | Genius changed (gate corners: +0.6 to +1.2 % on-current on the RIT 100 nm transistors; gate current; heat), and so did the mesh. The reports show v0.6.0 | your decision: full flows take hours |
| 3 | RIT 100 nm example | Its NMOS current falls by about 15 % and no longer matches the thesis as well. Part of the match came from the coarse mesh | fit again, or state the difference (done in the manual and the deck's README) |
| 4 | Run the 3D and 2.5D tests | Not run since the decision to leave 3D alone. Shared code changed: assembly, density gradient, heat, traps, and the mesh of the 2.5D cuts | your go-ahead |
| 5 | Version number, release notes, tag | The changes are under "Unreleased" | after 1 to 4 |
| 6 | Full `./install.sh` on every installation | SUPREM-IV and Genius both changed; `--update` is not enough | |

Commit 71ae0cb7 contains 3D parts that were finished before that decision: particle strikes in 3D, a 3D check in the thermal test, and an error for
light in 3D. They have not been rerun since.

## 2. Compare with measurements

Most new tests agree with theory or with a second solver, but not yet with a wafer.

| Feature | Compared with | Missing |
|---|---|---|
| Traps, hysteresis | theory | a measured transistor with known traps |
| Self-heating, `temps=`, transient, strike, light | conservation laws, analytic values | any measurement |
| fT, fmax | the DC solver | S-parameters of a transistor with a known process |
| C-V at a frequency | UCB CMOS161 | the frequency UCB used (assumed: 1 MHz) |
| Gate current from hot carriers | nothing | substrate and gate current of one transistor |
| Density gradient | Schrödinger-Poisson, electrons only | the threshold shift of holes; a transistor with a refitted mobility |
| Tunneling along a path | one published diode, 0.57 to 1.26 of the measurement | diodes with a measured doping profile |
| Ageing | published samples, a spread of 2 to 6 times | the same wafer simulated from its process and stressed |

## 3. Known errors and gaps

**Ageing**

1. `test hci` (updated 2027-01-01): loss of current within a factor of 1.4 on the technology of the law, with the measured growth from 5.5 to 7.5 V. On a second one (8 nm oxide)
   1.0 to 1.9 times the measurement, on a third (17.5 nm) 0.2 to 0.4 of it. The loss rises too much with the gate voltage. Next step: trapped electrons in the oxide, the fast
   growth with time of the third technology, and a mechanism for supplies below 3.7 V.
2. No recovery after stress, no constants for positive bias stress, no measured mobility loss of a PMOS. One oxide in `test tddb` lives 6 times longer than predicted.

**Tunneling**

3. Two published diodes doped above 1e18 cm⁻³ come out up to 39 and 1000 times too high, most likely because their real junctions are graded. At 96 K
   the good diode is 5 to 20 times too low.
4. `bbt=nonlocal` and `tat=nonlocal` do not work with self-heating. There is no SiGe material, so no Si/SiGe tunnel transistors.
5. `tat=hurkx` does not use the discrete traps of a `trap` card.

**Density gradient**

6. `test ac` and `test cv freq=` are refused with `quantum=`. No self-heating with it either.
7. No constants of its own for nitride and HfO2. A gate on an oxide/HfO2 stack gives no gate current (Genius warns); its oxide field is right since 2027-01-01.

**Mesh**

8. About a quarter of gate-edge meshes have one surface point beside the gate without a row under it.
9. At 4e18 cm⁻³, classical and van Dort currents fall another 5 to 8 % from 0.25 to 0.1 nm rows. `quantum=` is converged.
10. CMOS161 and CMOS180 were calibrated on 1 nm rows, which still give 1 to 2.5 % too much current. Worth correcting only together with a new fit.

**Speed and circuits**

11. `self_heating=energy` is slow (4 to 6.5 minutes for a drain sweep on a small device); a PMOS did not finish in 400 s.
12. `quantum=` takes 3 to 12 times as long as a classical run, because it does not use the fast assembly.
13. `test inverter` has a load resistor. A CMOS inverter needs Cogenda's SPICE library (`spice.so`), which is not available.

## 4. Tests that nothing runs

`tests/run_all.sh` and GitHub leave these out. They were run by hand, or not at all since the no-3D decision:

- `test_viewer_web.py` and `test_maskdeck.py`: no main part, so as scripts they do nothing. Run them with pytest.
- `test_genius_tet4_fvm.py` (3D), also pytest only.
- `test_genius_dopant_export.py`.

Adding the first two to the `gui` part of `run_all.sh` is a small job and worth doing before the merge.

## 5. Suggested order

1. Add the missing tests to `run_all.sh`, open the pull request, let GitHub check it.
2. Decide on the RIT 100 nm example, then rerun the examples whose results move.
3. Dependence of the loss on the gate voltage in `test hci`, and its error on the third technology.
4. One measured transistor for hysteresis, C-V frequency and temperature. This turns five "agrees with theory" entries into tested ones.
