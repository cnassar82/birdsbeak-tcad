# Old and new diffusion model against the UCB SRP profiles (2026-12-27)

Question: how well does `method five.stream` (after Hollauer's thesis, `hollauer_models_20261227.md`) match the measured spreading-resistance (SRP) profiles of UCB
CMOS161 and CMOS180, compared with the model the decks use (`two.dim`)? The shipped decks were not changed.

## 1. Answer

**No better than the old model.** In the wells both models give the same profile. With the shipped settings the new model is clearly worse for N+ (error factor 1.97 against 1.48 on
CMOS161). After refitting both models the same way they are about equal: on the fitted lot the new one is slightly ahead (1.24 against 1.31), on the blind lot the old one (1.42 against
1.52). The differences are smaller than the scatter between the two measured lots (1.43). P+ is the same in both models.

Recommendation: keep `two.dim` in the UCB decks. `five.stream` stays an experimental option.

## 2. How it was compared

- Eight columns: p-well, n-well, N+ and P+ source/drain, each for CMOS161 (`decks/ucbcmos161_1d`) and CMOS180 (`decks/ucbcmos180`, LOCOS wafers, rendered on the same column layout).
- Only the diffusion model differs. Same binary, mesh, implants and cards.
- Compared are carriers (1D Poisson solution of the active doping), because SRP measures carriers.
- "Error factor" is 10^(rms of log10(simulated/measured)): 1.00 is perfect, 1.50 means typically 50 % off. Window: wells 0.12-2.0 um (the SRP is unreliable above that),
  source/drain 0.05-0.22 um from the top of the silicide.
- **The two lots set the limit.** CMOS161 and CMOS180 have the same source/drain recipe, but their measured profiles differ by a factor of **1.43** (N+) and **1.43** (P+) from each other.
  A single-lot fit much better than that describes the scatter, not the process.
- Fits use the same three parameters, bounds and search (differential evolution, seeded with the deck's values) for both models: damage per ion (`plus.n`), and the threshold and rate of
  the dopant activation (`act.thresh`, `act.tau.0`).

## 3. Settings of the shipped decks, nothing refitted

| Error factor | CMOS161 old | CMOS161 new | CMOS180 old | CMOS180 new |
|---|---|---|---|---|
| p-well under the NMOS gate | 1.30 | 1.31 | 1.16 | 1.16 |
| n-well under the PMOS gate | 1.16 | 1.16 | 1.19 | 1.20 |
| N+ source/drain | 1.48 | 1.97 | 1.52 | 1.92 |
| P+ source/drain | 1.59 | 1.60 | 1.65 | 1.65 |

The wells are dilute. There the new equations reduce to the old ones, so they cannot tell the models apart. P+ hardly diffuses (section 5).

## 4. Each model refitted

| Error factor | Old | New | Kind |
|---|---|---|---|
| N+ CMOS161 | 1.31 | 1.24 | fitted, 3 parameters |
| N+ CMOS180 | 1.42 | 1.52 | blind |
| N+ both lots at once | 1.36 | 1.39 | fitted, 3 parameters |
| N+ both lots at once, more freedom | 1.36 (4) | 1.34 (5) | fitted; share of phosphorus diffusion carried by interstitials, new model also the P-I pair energy |
| P+ CMOS161 | 1.46 | 1.45 | fitted, 3 parameters |
| P+ CMOS180 | 1.52 | 1.49 | blind |

| Fitted to CMOS161 | `plus.n` | `act.thresh` (cm-3) | `act.tau.0` | Sheet resistance CMOS161 / 180 (ohm/sq) | Measured |
|---|---|---|---|---|---|
| N+ old | 0.074 | 1.1e18 | 2.7e-14 | 65 / 65 | 40 / 52 |
| N+ new | 0.036 | 1.3e19 | 1.2e-14 | 57 / 58 | 40 / 52 |
| P+ old | 0.004 | 6.3e18 | 3.5e-15 | 98 / 99 | 80 / 64 |
| P+ new | 0.000 | 1.7e19 | 4.0e-15 | 99 / 100 | 80 / 64 |

The sheet resistance was not fitted. **Do not use the P+ values:** they lower the profile error by switching off boron, and the sheet resistance moves from 76 to about 100 ohm/sq,
away from both measurements. The searches are not exhaustive: they had 140 to 480 runs each, not the same number for both models, and with the five best sets still spread by up to a
factor of six in the P+ threshold. A joint P+ fit was stopped.

## 5. What the profiles say

- **N+: the shapes differ.** The old model moves the phosphorus as a box, and `plus.n` shifts shoulder and tail together. The new model gives a steep shoulder and a slow tail, and
  `plus.n` moves only the tail (1e18 from 153 to 284 nm for `plus.n` 0 to 1, while 1e19 stays at 100-111 nm).
- **P+: the error is activation, not diffusion.** At 100 nm the implant puts 2.4e20 cm-3 boron, the anneal leaves 2.0-2.2e20 in both models, and the SRP sees 5.4e19 (CMOS161) and
  7.1e19 (CMOS180) carriers. Two thirds or more of the boron there is inactive. The model leaves 1.4e20 active. No diffusion model can repair this; a boron-cluster model for the peak could.
- **N+ kink at 0.08 um.** Both models have a kink there that the SRP does not show; in the new model it is a bump. It is near the edge of the layer that the implant made amorphous.
  The change of the activation at that edge is the likely cause, not tested.
- **Damage is still a fitted number.** With the full implant damage (`plus.n=1`) the N+ depth of 1e18 is 284 nm (new) and 496 nm (old), measured 183. The new model needs less of a
  correction, but it needs one.
- **The total phosphorus is not checked.** Both models leave a hump of inactive phosphorus at 80-100 nm (2.8-3.2e20). SRP cannot see it. A SIMS profile would decide between the models.
- The vacancy pair energy has almost no influence from 0.3 to 0.9 eV. At 1.2 eV the solver fails.

## 6. Bug found and fixed

`method five.stream` did not get through a wet oxidation under a closed nitride film when the mesh is fine down to 1.6 um. The oxidant under the nitride has neither source nor sink, so its matrix
is singular. UMFPACK refuses it, and the old iterative fallback does not converge for the coupled pairs. Now a tiny diagonal (1e-13 of the row's largest entry) is added and the matrix is
factored again, for `five.stream` only (`src/math/solblk.c`). That step went from never finishing to 0.2 s. The old models give the same bytes as before. New check in `tests/run_hollauer_models.py`.

## 7. Wrong turns

- The first score compared the CMOS161 p-well with UCB's TSUPREM4 curve instead of the SRP (file pattern too wide).
- **"The shipped 10 nm mesh smears the P+ tail" was wrong.** In 1D mode `etch oxide dry thick=0.232` removed nothing and gave no message, so the source/drain was implanted through
  239 nm of oxide. With the film stripped by `etch oxide all` and 7.9 nm put back, 1D and 2D agree. The silent etch in 1D is an old SUPREM fault and still open.
- `etch oxide all` in a 1D column with poly on top also takes the buried gate oxide and then crashes, with the old model too. Open.
- The solver stall looked like a wrong derivative. A numerical derivative test showed that all derivatives are right; the linear solve was not.
- **"The new model fits CMOS161 N+ better (1.34 against 1.51)" was wrong.** The old model's search had stopped too early. With the same seeded, longer search the old model reaches 1.31.
- A 2D strip with 5 nm mesh fails for the CMOS161 P+ column in a dry oxidation, with the old model ("diffusion retry budget exhausted"). Not looked into.
