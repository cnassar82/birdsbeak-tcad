# Self-heating, temperature, and tests in time (2026-12-31)

Wafer Fab can now heat a device, repeat a test at several temperatures, and run four tests in time: a voltage pulse, a particle strike, a
light pulse and an inverter with a load resistor. Most of the work was in Genius, whose heat and transient solvers had errors that made
these results wrong. Workstream 5 of the device-simulation plan.

**No result here has been compared with a measurement.** The checks are conservation laws, analytic values, and one solver against another.

## What is new

| Card | What it does |
|---|---|
| `physics self_heating=lattice rth=2e4` | The heat equation is solved with the device (`DDML2`). Heat leaves through the wafer backside, through `rth` (K um/W) |
| `physics self_heating=energy` | Also electron and hole temperatures (`EBML3`). Slow |
| `physics temp=350` | Ambient temperature of every test |
| `test transfer ... temps=250,300,350` | The test at each temperature, then VT, Ioff and the activation energy against T. Also `test diode` |
| `test transient` | Voltage pulse: delays, gate charge, energy. On one contact of a diode: reverse recovery |
| `test see` | Particle strike: current spike and collected charge |
| `test optical` | Photocurrent, quantum efficiency, light pulse (2D only) |
| `test inverter` | Transfer curve, noise margins and delays with a load resistor and a capacitor |

All of them have forms in the Electrical view, columns in the Results table and curves in the viewer.

## Checks

From `suprem4/tests/test_genius_thermal_transient.py` (about 40 s), on small devices:

| Check | Result |
|---|---|
| Heat leaving = electrical power: backside temperature against P x Rth | 17.369 K and 17.369 K |
| The same with electron and hole temperatures | 0.770 K and 0.770 K |
| Off-current of a transistor at 300 and 400 K | activation energy 0.87 eV |
| Current long after a pulse edge against the DC current | 1.00000 |
| Gate charge left after the pulse | 0.26 % |
| Sum of all terminal currents in time, over the largest | 5e-11 (pulse), 2e-8 (strike) |
| Charge a strike creates, against LET x length / 3.6 eV | 1.0001 |
| Charge collected, for two choices of time step | 0.9708 and 0.9708 |
| Inverter output against the crossing of the load line with the transistor's own curve | within 1 uV |
| Light at 0.5 um, absorbed part and quantum efficiency | 0.61 and 0.51 |
| 2D against the same device 0.4 um wide in 3D | temperature rise 29.8 and 29.4 K, gate charge 5.231 and 5.227 fC/um |

By hand, not in the test:

- **Derivatives.** The Jacobian of each solver agrees with finite differences to 7e-6 or better, in DC and in time.
- **Processor count.** Self-heating (2D, 3D) gives the same temperature on 1, 2 and 4 processes to all printed digits; the current of a
  strike agrees within 3e-6.
- **Light, 10 um deep photodiode.** Absorbed 0.51, 0.61, 0.64 and 0.43 at 0.4, 0.5, 0.633 and 0.8 um. Quantum efficiency 0.146, 0.512,
  0.609 and 0.411. The rest is reflected, passes through, or recombines near the surface.
- **UCB CMOS161 NMOS, 0.4 um.** `rth=2e4` heats it by 32.5 K at the highest bias (73 s). VT is 0.699, 0.642, 0.577 and 0.520 V at 250,
  300, 350 and 400 K: -1.20 mV/K. Activation energy of the off-current 0.69 eV.
- **1D diode through the whole Wafer Fab.** All tests run. Vf falls by 1.35 mV/K from 300 to 400 K.

## What was wrong in Genius

These also affect input files written by hand for v0.6.0 or earlier.

**Heat (`DDML2`, `EBML3`):**

- **Recombination heat was missing.** A forward diode missed about 85 % of its heat. A pair that recombines now gives its energy to the
  lattice, and carriers crossing an ohmic contact give theirs there.
- **The energy balance with carrier temperatures** did not conserve energy and often did not converge. Heat now equals I x V within 0.3 %.
- **Cooled area.** Heat left through the wrong area at corners of a cooled boundary.
- **Impact ionization on transistors** read derivatives that had never been set (also `QDDM`).
- **Trap-assisted and Hurkx band-to-band tunneling** were refused by these two solvers. They now work with self-heating.
- **Metal next to an insulator** took up the insulator's electric flux and had up to 0.15 V inside it.

**Time:**

- **Source and drain currents left out the displacement current through the oxide**, up to 0.4 % of the peak. On the 100 nm transistor the
  terminal currents missed zero by 2.9 % of the largest; now by about 1e-12.
- **Particle strikes.** `dedx=` was ignored, the charge created depended on the time steps, and every strike on a 3D mesh crashed.
- **Light and particle generation stayed on** in later solves that did not ask for it. Long steps on the edge of a light pulse let the
  photocurrent overshoot.

**DC and AC (they change results without any of the new tests):**

- **A metal gate between two insulators**, such as oxide below and a nitride spacer beside it: the corner nodes floated, up to 0.5 V from
  the gate. On the RIT 100 nm NMOS the fix gives VT -0.1 mV, linear current +1.2 %, saturation current +0.6 %; on the PMOS the currents
  rise by 0.7 and 0.6 %.
- **Gate capacitance in AC** counted only one of the insulators of such a gate, and 1.6 % of the current of the source and drain metal was
  missing.
- **The curve tracer** put a load on the contact at currents below 1e-13 A, where it only amplified rounding.

In Wafer Fab, a `MODEL` card in a device's own file dropped the `physics` settings of its region. Both are now used. The shipped file that
has one (`rit_advcmos100`) gives the same deck as before.

## What does not work, or only partly

- **The value of `rth` is yours to supply.** It sets the temperature almost alone. It stands for the wafer, package and heat spreading
  below the simulated part. Everything else is adiabatic: no heat leaves through the wiring, or sideways.
- **`self_heating=energy` is slow.** Transistor drain sweeps take 4 to 6.5 minutes with 0.1 V steps on a small device. Two cases did not
  finish in 400 s: PMOS, and all three temperatures together. Near avalanche breakdown the solver stalls (20.4 V in the test diode). Use
  `lattice` unless carrier heating is the question.
- **Heat model:** no Peltier or Thomson terms. Contact heat only at ohmic contacts, not at Schottky or resistive silicide contacts. `DDML2`
  counts light emitted by recombination as heat (negligible in silicon).
- **Refused with a message:** self-heating with `quantum=`, and with a contact inside the silicon (`Label=internal`).
- **Strikes in 2D** spread the charge evenly over 1 um of width, so only the 3D result has a real track. No density effects: the pairs do
  not screen the field differently from other carriers, and the track radius is an input.
- **Collected charge is a lower limit** if the current has not decayed at `t.stop`. The result says so (71 % in 2 ns in the 1D diode).
- **Light:** 2D only, from straight above, one wavelength. No interference in thin films: rays, not waves. A contact that covers the whole
  surface keeps all light out, and the result says so.
- **The inverter has a resistor, not a PMOS load.** Circuits with several devices need Cogenda's SPICE library (`spice.so`), which is not
  part of the open-source Genius. The load capacitor sits at the contact, behind `contact_res`.
- **Time integration.** Strikes use the first-order method, because the second-order one gives 0.98 to 1.00 of the right charge depending
  on the steps. The load capacitor is always first order.
- **Coarse 3D meshes:** the DC current of the extruded test transistor is 1.6 % below 2D.

Tests: `suprem4/tests/test_genius_thermal_transient.py`, `test_device_deck.py`.
