# PSP1 result: our own phase-spiral fit to Gaia DR4 gives Phi(400 pc) = 307.9 +- 7.6 (stat) +- 49.0 (total) km^2/s^2, on top of Widmark+2021's 301.8; by the frozen error budget the word is ALLOWS on both footings (n = +1.39 canonical, +1.83 alt)

2027-01-01. [Frozen page](FROZEN_CRITERIA.md) 9ca443fbc3, committed alone before any program, mock or data read;
sha256 `73d0c711ad0c7ecb8322fd18a1e4503bc0e0884de47464811f4572d629f1fe9a`. Program, gate and sabotages committed before
the velocities were read: a836513a94. [Departures](DEPARTURES.md) D1, D2 (pre-gate), D3 (information), D4 (POST_HOC,
cannot turn a word). **INFORMATION ONLY:** DR4 is public and the measurer is the theory's author; not blind under
G16-P; moves no gate word; adopts nothing. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt, never pooled.
Cold dark energy, never a particle.

## The words

| | canonical | alt |
|---|---|---|
| **Phi400 = 307.9 +- 7.6 (stat) +- 49.0 (total)** against ODF1's smallest Phi400 (MPD2) | 376.1: n = **+1.39, ALLOWS** | 397.7: n = **+1.83, ALLOWS** |
| Mock gate (W 300, O 390, Wns 300 with a north/south wave; five seeds each, N = 200,000, DR4 geometry, dust, errors) | PASS: mean bias +3.0, +3.0, +2.8 %; seed sd 2.2, 1.2, 1.8 %; spiral seen in all; O - W = 92.9 | |
| Known answers K1 (form), K2 (angles), K3 (files) | all PASS | |
| Sabotages S1 (w reversed), S2 (v x 1.2), S3 (z x 0.8) | all bite (-23 / -22 %, +45 / +47 %, +43 / +39 %) | |

**In plain words.** The estimator works: on mocks it recovers the potential at 400 pc within 3 %, and it tells a
Widmark-like disc (300) from an ODF1-like one (390) by 93 km^2/s^2, also when the disc has a north/south density wave
of the kind that holds our Jeans runs (MPD3, MPD6) back. On DR4 (186,232 stars with single-star RVs in a 500-pc
cylinder, |z| <= 0.6 kpc, |v_z| <= 45 km/s) the spiral is seen strongly (deviance gain 1428 over a smooth bulk) and the
fit gives 307.9 with a statistical error of 7.6. That is Widmark's value (+0.1 sigma) and 68 below ODF1's smallest
canonical value and 90 below the alt one: 9 and 12 statistical sigma.

The frozen word is still ALLOWS, because the page adds every systematic shift in full, and one of them is large: the
giant stars alone (MPD6's tracer, a quarter of the stars) give 351.3. That shift, 43.4, includes that subsample's own
noise and makes sigma_tot 49.0. Without it sigma_tot would be 22.8 and n +2.99 / +3.94 (D4, POST_HOC, cannot turn the
word). So: the central value sides firmly with Widmark+2021 and against the flattened shape, but this first pass's
error budget, as frozen, does not reach the 2-sigma line.

## 1. Systematics (COMPUTED, `psp1.py`, `psp1.out`)

| term | values | shift |
|---|---|---|
| (a) spiral age (multistart minima within 9) | 313.4, 313.0 | 5.5 |
| (b) cylinder 0.3 / 0.4 kpc | 299.4 / 309.4 | 8.5 |
| (c) |w| <= 35 / 55 | 339.7 / 428.7, both on a bound: left out | 0 |
| (d) |z| <= 0.5 | 319.7 | 11.8 |
| (e) z_sun 0 / 27 pc | 299.0 / 310.2 | 8.9 |
| (f) bulk degree 4 / 8 | 319.9 (on a bound: left out) / 312.2 | 4.3 |
| (g) coarse bins | 306.6 | 1.3 |
| (h) parallax bias x0 / x2 | 308.0 / 310.3 | 2.4 |
| (i) giants only (51,002 stars) | 351.3 | **43.4** |
| (j) m = 1 only | 313.2 | 5.3 |
| bootstrap (20 Poisson resamples) | 293.8 to 326.8 | 7.6 |
| mock floor (3.03 %) | | 9.3 |
| **total** | | **49.0** |

Information (not in the total): inner half of the cylinder (R < R0) 433.3, outer half 295.4, both ending on the bound
t = 0.1 Gyr; the fitted spiral time (0.25 Gyr) is not read as an age (D3: the fit does not recover the mocks' time).

## 2. Against the other readings (information, sigma_tot = 49.0)

- Widmark+2021 301.8 +- 6.0: +0.12 sigma combined. MPD6 (our Jeans) Full 262.0 +- 54.2: +0.63.
- Baryons alone 209.3 to 308.0: n from -2.01 to 0.00. Round reading RM-v 224.8 to 336.6 (MPD5): -1.70 to +0.59.
  Halo about 230 to 303.5: -1.59 to -0.09. ODF1 (MPD2): +1.39 (canonical), +1.83 (alt) by the page; 9 and 12
  statistical sigma.

## 3. What is left open

- The word hangs on the giants-only term. A frozen second pass that separates a subsample's statistical noise from
  its shift (or tests population dependence in mocks) would decide whether the error is 23 or 49. Written now it
  would be post hoc; it must be frozen before it is run.
- The inner/outer halves disagree (433 vs 295) and both end on the time bound: the spiral changes across the 1-kpc
  cylinder, which this one-zone model does not follow. Widmark+2021 used smaller, separate cells.
- The velocity-window variants end on bounds; the spiral's centre sits 40 pc above the frame's midplane.
- One program; no second program registered. Mocks are 1D, one kick, no self-gravity, no radial mixing.

## 4. Tags

COMPUTED: `psp1.py` (sha256 in `SHA256SUMS`), every number above. Quoted: Widmark+2021; MPD2, MPD5, MPD6. FITTED:
kappa, 5.41, L*. No theorem claimed; no Lean file. Nothing deposited; nothing graded. Run time 4476 s (data) on two
threads.

## Files

[`FROZEN_CRITERIA.md`](FROZEN_CRITERIA.md), [`DEPARTURES.md`](DEPARTURES.md), [`psp1.py`](psp1.py), [`psp1.out`](psp1.out),
[`psp1_results.json`](psp1_results.json), [`psp1_gate.out`](psp1_gate.out), [`psp1_gate.json`](psp1_gate.json),
[`psp1_sab.out`](psp1_sab.out), [`psp1_count.out`](psp1_count.out), `SHA256SUMS`.
