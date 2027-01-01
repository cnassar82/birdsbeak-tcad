# Trap-assisted tunneling and the leakage switches (2026-12-31)

Genius now has trap-assisted tunneling (`MODEL TAT=hurkx`, `physics tat=hurkx` or `tat=on`), and every leakage mechanism has a switch on the
`physics` card. Test: `suprem4/tests/test_genius_leakage.py`. Nothing here changes the terminal currents of a deck that does not use it.

## What does not work

Band-to-band constants, low temperature and the current limit are treated in `nonlocal_tunneling_20261231.md` (`BBT=nonlocal`, `TAT=nonlocal`).

- **Band-to-band tunneling at Genius's default constants** is far too strong for the two heavily doped diodes below (up to 2200 and 13
  times with `hurkx`, 35000 and 8200 times with `local`), simulated as abrupt junctions. The real doping profile is not known, so this
  does not show whether the constants or the junction shape are at fault. `BBT=hurkx` is too low (0.28) on the Klaassen diode at 3.3 V.
- **Low temperature:** below about 250 K strongly tunneling junctions come out far too low. The generation stops where pn reaches nie²,
  so the current density saturates at the order of q vsat nie: 0.06-0.09 A/cm² at 300 K, 0.002 A/cm² at 260 K (3.5e18 cm⁻³).
- **Current near zero bias at 338-392 K** is a third too low (0.66-0.67 at 0.1 V).
- **Gate currents** (`gate_tunneling=`, `hot_carrier=on`) were checked for zero bias and sign only in v0.6.0. Since then tunneling has a new model, compared
  with measurements (`gate_tunneling_validation.md`).
- **The measured UCB CMOS161 junction leakage** (1.2e-11 A/µm) has not been simulated with TAT.
- **Speed in v0.6.0:** a small 2D transistor took 174 s with TAT and 28 s without. Since then TAT has the fast assembly and takes about
  1.6 times as long as without (`genius_fast_leakage_20261231.md`).

## Model

Hurkx, Klaassen, Knuvers, IEEE Trans. Electron Devices 39, 331 (1992). Midgap trap; both lifetimes are divided by 1 + Γ:

    Γ = ∫₀^(ΔE/kT) exp(u − K u^1.5) du,   K = (4/3) sqrt(2 m (kT)³) / (q ħ F),   m = 0.25 m0 (PMI Type=Band, M.TAT)

ΔE is half the gap (band-gap narrowing included), less the distance of the quasi-Fermi level from midgap where carriers are present.
The term is added to the residual and Jacobian as R(shortened lifetimes) − R(plain lifetimes). DDML1 and QDDM only; the other solvers stop.

| Check | Result |
|---|---|
| Γ against numerical quadrature, ΔE/kT = 5-68, F/F0 = 1e-3 to 20 | worst relative error 3e-12 |
| Genius against an independent Poisson + quadrature solution, reverse bias, 5.8e17 cm⁻³ | within 0.2 % at 300 K, 1.1 % at 390 K |
| The same in forward bias at 3.5e18 cm⁻³, 0.1-0.4 V | within 3 % at 0.5 nm rows, 9 % at 1 nm, 60 % at 2 nm |
| Zero bias; quad and triangle meshes; density gradient | no current; within 3 %; within 0.5 % |

## Against measurements

"Fitted" numbers were adjusted to the data they are compared with. m = 0.25 m0 was never adjusted.

**Klaassen, Solid-State Electronics 34 (1991), fig. 4** (reverse current of the diode of Hurkx 1989). The paper does not give the doping.
Fitted at 295 K, 0.1-1.9 V: Na = 5.79e17 cm⁻³ (abrupt, n side 2e19 assumed) and a low-doping lifetime of 3.3e-5 s; rms 5 %.

| T [K] | Simulated / measured, 0.1-1.9 V: geometric mean (log spread) | |
|---|---|---|
| 295 | 1.00 (0.05) | fitted |
| 311 | 0.99 (0.08) | predicted |
| 338 | 0.96 (0.15) | predicted |
| 365 | 1.02 (0.19) | predicted |
| 392 | 0.99 (0.20), from 0.67 at 0.1 V to 1.22 at 1.9 V | predicted |

SRH without tunneling is 10 to over 100 times too low at 295 K. Above 2 V band-to-band tunneling takes over; at 3.3 V: TAT alone 0.16, with
`BBT=hurkx` 0.28, with `BBT=local` 0.96 (0.72 at 2.5 V).

**Klaassen 1991, fig. 3** (forward current, another diode, doping not given). Computed with the independent reference code. Fitted at 294 K,
0.06-0.4 V: 3.5e18 cm⁻³, lifetime 1.04e-5 s, 0.84-1.14 of the measurement. Predicted at 96 K: 0.22 at 0.1 V, 0.38-0.54 at 0.2-0.4 V,
0.73-0.90 at 0.5-0.68 V, where SRH alone is at least 9 orders of magnitude too low. Genius itself does not solve this diode at 96 K with TAT.

**Murphy-Armando et al., arXiv:1712.03011, fig. 4** (three abrupt-junction doping values). The axis says A/µm², which would be far too large; read as
A/m² (inferred from the size of the current with the paper's own lifetime).

| Diode | Doping [cm⁻³] | Result |
|---|---|---|
| AB5 | 2.5e17 (stated) | lifetime fitted at 1-2 V: 1.14 at 1 V, 0.91 at 2 V, 0.34 at 5 V, with impact ionization |
| AB5 | 3.5e17 (fitted) | 0.88-1.11 over 0.7-5 V, with impact ionization |
| AB3, AB1 | 1.5e18, 3.6e18 (stated) | fail with band-to-band tunneling on, see above |

## The switches

`physics`: `srh`, `srh_tau`, `auger`, `tat`, `bbt`, `impact`, `surface_recomb`, `dit`, `gate_tunneling` (`off`, `direct`, `fn`), `hot_carrier`,
`schottky_tunneling`. In Wafer Fab: Physics…, section "Leakage and generation". Run one at a time on a small transistor (0.3 µm gate, 2 nm oxide):

| Body current at VGS = 0, VDS = 3 V [A/µm] | |
|---|---|
| default | 1.5e-14 |
| `srh=off` / `srh_tau=1e-9` | 1e-19 / 1.5e-12 |
| `tat=on` | 2.6e-11 |
| `bbt=hurkx` / `bbt=local` | 2.0e-11 / 1.9e-6 |
| `impact=on` | 2.9e-10 |
| `surface_recomb=1e6` | 1.9e-13 |

## Errors found in Genius and in the deck writer

- **Direct tunneling at 0 V:** 1.24e-10 A/µm with every contact at 0 V, now -3.7e-15. The gate's Fermi level came from the affinity of its material, not
  from `WorkFunction` (0.08 eV apart for n+ poly, about 1 eV for a p+ gate), and the levels in silicon left out the van Dort and quantum shifts.
- **Hot carriers without a drain voltage:** 2.5e-6 A/µm at VDS = 0. The model used the whole field along the interface, built-in field included; it now
  uses the gradient of the quasi-Fermi level: 0 at VDS = 0, 2e-11 A/µm at 2-4 V.
- **Quasi-Fermi levels in the field files** were not flat in equilibrium with `vandort=on` or `quantum=on`.
- **No gate current** with `poly_depletion=on`, with a gate drawn as a line, or with a silicided gate and `silicide_resistive=on`. v0.6.0 refuses these; later versions compute them (`gate_tunneling_validation.md`).
- **`impact=local` on a test** wrote a second MODEL card, which reset Fermi statistics, traps and band-to-band tunneling.
- **`nonlocal`** (impact ionization and band-to-band tunneling) was accepted by Genius but had no model behind it. It was removed; `BBT=nonlocal` is now a real model (`nonlocal_tunneling_20261231.md`).
