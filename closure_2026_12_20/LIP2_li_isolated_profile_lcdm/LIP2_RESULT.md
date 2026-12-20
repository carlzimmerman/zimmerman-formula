# LIP2 result: LCDM's predicted lens term on Li et al.'s isolated profile, like for like with LIP1

2026-12-20. INFORMATION ONLY. It changes no gate word; G11a stays FAILS on each footing; nothing here grades cell
D11a-S (PRX1 addendum A3 excludes Li et al. v1 from its first grade). kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.

## Words

| | canonical | alt |
|---|---|---|
| **lane word** (head to head on the absolute profile) | **LIP2-FORM-B-CLOSER-EVERY-LINE** | **LIP2-FORM-B-CLOSER-EVERY-LINE** |
| fragility (node variants m, p; D_l^2 weights) | same word, not FRAGILE | same word, not FRAGILE |
| registered like-for-like word (PRX1 section 6 (c), A3) | CANNOT BE DECIDED (form B is SPLIT), unchanged | CANNOT BE DECIDED, unchanged |
| LCDM registered line L0, own word | FAILS ON LI'S ISOLATED PROFILE | (no footing dependence) |
| LCDM standard line L3, own word | FAILS ON LI'S ISOLATED PROFILE | |

**Read this with the red-team section below.** The frozen word is what the frozen rules give. It is not an exclusion
of LCDM: the excess is carried by the most massive sixth of a lens population that had to be rebuilt because Li et
al.'s lens masses are not published, and no line here applies the isolation veto to a simulated galaxy catalogue.

## The graded run (one run, 310 s; data / model, so a value below 1 means the model predicts more signal than is seen)

Same data (Li et al. `clean1`, 1-Mpc veto, 64 jackknife realisations), same rebuilt population (265,669 lenses), same
statistic as LIP1. No line has a parameter fitted to these data.

| line | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 Mpc | 1.3-2.7 Mpc | chi^2 / 15 | Dchi^2 vs form B (can / alt) | log mean M_h |
|---|---|---|---|---|---|---|---|---|
| form B canonical | 1.118 +- 0.091 | 1.208 +- 0.071 * | 0.946 +- 0.067 | **1.004 +- 0.089** | 0.939 +- 0.112 | 27.0 | | |
| form B alt | 1.022 +- 0.083 | 1.144 +- 0.068 * | 0.922 +- 0.065 | **0.994 +- 0.088** | 0.938 +- 0.112 | 19.7 | | |
| L0 registered (A3) | 0.263 * | 0.202 * | 0.124 * | 0.086 +- 0.008 * | 0.050 * | 50070.8 | +50043.8 / +50051.1 | 14.53 |
| L1 no CENTRAL shifts | 0.454 * | 0.394 * | 0.274 * | 0.231 +- 0.021 * | 0.182 * | 4355.5 | +4328.6 / +4335.9 | 13.78 |
| L2 + 0.15 dex scatter | 0.609 * | 0.585 * | 0.450 * | 0.453 +- 0.040 * | 0.476 * | 626.2 | +599.2 / +606.5 | 13.25 |
| **L3 standard** (+ two-halo) | 0.609 +- 0.050 * | 0.586 +- 0.035 * | 0.451 +- 0.032 * | **0.447 +- 0.040** * | 0.410 +- 0.049 * | 674.1 | +647.1 / +654.5 | 13.25 |
| L3u (NFW not cut) | 0.610 * | 0.589 * | 0.448 * | 0.420 +- 0.037 * | 0.331 * | 843.7 | +816.7 / +824.0 | 13.25 |
| L3s (0.20 dex scatter) | 0.700 * | 0.707 * | 0.569 * | 0.609 +- 0.054 * | 0.572 * | 225.8 | +198.8 / +206.1 | 13.07 |
| L3c (CENTRAL shifts kept) | 0.385 * | 0.334 * | 0.232 * | 0.196 +- 0.018 * | 0.156 * | 6642.5 | +6615.5 / +6622.9 | 13.74 |

\* outside 2 sigma of 1. Shape form (9 bins, amplitude taken out at the inner radii): form B chi^2 19.1 / 11.6; L3 38.8
(Dchi^2 +19.7 / +27.2); L2 33.0; L3u 71.9; L3s 15.8 (-3.4 / +4.2, NOT SEPARATED). The host-contamination term is below
1 % of L0 everywhere; L0 without it reads the same.

Against what I wrote down beforehand: (i) L0 far above the data, yes (it predicts 4 to 20 times the signal; it inverts
a steep relation at masses raised by the CENTRAL shifts, so it is not a fair LCDM line and is reported because it is
the registered one). (ii) The standard line L3 predicts 1.6 to 2.4 times the signal. (iii) I expected the shape form
to lean to LCDM; it does not for L3, and is level for L3s.

## Controls, mutations, certificate, independent check

- K1 PASS; K2 cross shear p 0.021 PASS; K3 +3.62 sigma PASS; KB form B reproduces LIP1's stored model exactly (0.0e+00);
  KL1 4.7e-4 (line 2e-3); KL2 2.0e-3 away from the cut, 1.6e-2 near it (lines 5e-3, 3e-2); KL3 anchor exact, round trip
  1.9e-9 dex; KL4 exact; KL5 2.7e-4 and the power-law shift -0.2487 against -0.2487 dex. All PASS.
- Mutations, run before the graded run (DEPARTURES D1), all bit: M3 (halo not cut) KL1 fails by 2.7 and the lane reads
  NOT EVALUABLE; M2 (data := form B) form B PASSES with A = 1, L0 further by 50402; M1 (data := L3) L3 PASSES with
  A = 1, form B further by 752 / 707.
- `LIP2.lean`: 72 statements on the printed numbers and the word rules, exit 0; the false twin fails on all 72.
- `lip2_verify.py` (own relation, concentration, projection, transfer function and mass function; committed before the
  graded run): the L1 lens term agrees to 0.1 % and the L2 lens term to 0.5 % at every graded radius. Its two-halo line
  was MISSED at 1.41 Mpc (28 % against 25 %; within 1 % by 4.5 Mpc; the harness excludes r < R200c and the check does
  not). The two-halo term is the difference between L2 and L3 and moves no word.

## Red-team of the LCDM side (POST HOC; DEPARTURES D2 and D3; none of it is a word of the lane)

A result that favours the framework's side is attacked as hard as a fail would be. Four attacks.

**1. Who carries the stack.** The 16 % of lenses with log M* >= 11.2 carry 66 % of L3's signal at 0.5-1.1 Mpc and
37 % of form B's; the 5.5 % above 11.4 carry 37 % and 16 %. An NFW stack lives on its massive tail; form B's far less.

**2. The tail of the rebuilt population** (both models re-graded with the same cap; Li's lens masses are not public):

| cap on log M* | lenses removed | L3 at 0.5-1.1 Mpc | L3 chi^2 | form B at 0.5-1.1 (can / alt) | form B chi^2 (can / alt) |
|---|---|---|---|---|---|
| none | 0 | 0.447 +- 0.040 | 674.1 | 1.004 / 0.994 | 27.0 / 19.7 |
| < 11.5 | 2.7 % | 0.570 +- 0.051 | 298.7 | 1.073 / 1.063 | 31.9 / 23.3 |
| < 11.3 | 9.9 % | 0.860 +- 0.076 | 55.6 | 1.217 / 1.207 | 48.6 / 38.1 |
| < 11.0 | 32.4 % | 2.074 +- 0.184 | 104.5 | 1.696 / 1.685 | 121.9 / 110.2 |

If Li's sample lacked the most massive tenth of the rebuilt one, the two models would sit on opposite sides of the
data at similar distance (Dchi^2 +7.0 canonical, NOT SEPARATED by the lane's rule; +17.5 alt). **This is the weakest point of the lane and it cannot be closed from public data.**

**3. The stellar-mass scale.** L3 with every mass lowered before the halo is assigned: 0.1 dex gives 0.662 at
0.5-1.1 Mpc (chi^2 143.1); 0.2 dex gives 0.987 (chi^2 16.2, better than form B's 27.0 and 19.7); 0.3 dex gives 1.460
(chi^2 49.2). So the LCDM line swings by a factor of three over 0.3 dex. Checked directly (D3): the catalogue's own
number density of central galaxies in 0.05 <= z <= 0.20 against the density the L3 ingredients imply. The offset that
equalises them runs from -0.09 dex at log M* 10.8 through 0.00 at 11.1 to +0.05 at 11.7 (footprint 3,484 deg^2 from
the catalogue's sky occupancy; a 10 % change in density moves it 0.02 dex; counting measured redshifts only gives
-0.13 to -0.01). **The two scales agree; the 0.2 dex that would save the line is not there.** The abundance-matched line
L3-AM reads 0.599, 0.586, 0.459, 0.477 +- 0.042, 0.457, chi^2 589.9 (Dchi^2 +563.0 / +570.3). Still FAILS.

**4. The veto.** A lens is kept only if no galaxy above half its stellar mass lies within 1 Mpc and 1000 km/s, which
at fixed stellar mass removes rich haloes. P(M_h given M*) was multiplied by exp(-f N_sat), N_sat from the unevolved
subhalo mass function (Giocoli et al. 2008 eq. 2; Jiang and van den Bosch 2014 eq. A1) and the same relation:

| veto model | L3 at 0.5-1.1 Mpc | chi^2 | Dchi^2 (can / alt) | log mean M_h | lenses the model keeps |
|---|---|---|---|---|---|
| none (L3) | 0.447 +- 0.040 | 674.1 | +647.1 / +654.5 | 13.25 | 1.00 |
| G08, f = 0.5 | 0.515 +- 0.046 | 422.0 | +395.0 / +402.4 | 13.16 | 0.92 |
| G08, f = 1 | 0.567 +- 0.050 | 300.4 | +273.4 / +280.7 | 13.11 | 0.87 |
| JB14, f = 0.5 | 0.553 +- 0.049 | 327.8 | +300.8 / +308.1 | 13.12 | 0.88 |
| JB14, f = 1 | 0.625 +- 0.056 | 205.2 | +178.2 / +185.5 | 13.05 | 0.80 |

The strongest version still predicts 1.6 times the signal. But the real veto kept 46 % of the candidates and this
model keeps 80 to 92 %: it has no companions in neighbouring haloes and no survey incompleteness. **It is a first
estimate, not the veto. The fair LCDM line is a simulated galaxy catalogue with the same veto applied, and that has
not been run.**

**The gap as a mass.** The single NFW closest to each profile (mass and concentration free): Li's data log M200c
12.52 (c 3.9; Li et al.'s own fit 12.53, c 4.0, p 0.12); L3 stack 12.96; L1 stack 13.35; form B canonical stack 12.48.
The relation inverted at the median lens gives 12.50. So a fitted NFW describes the profile well; what misses is the
mass that the stellar-to-halo relation predicts for this population, by 0.44 dex (a factor 2.8).

## What can and cannot be said

Can: on Li et al.'s spectroscopically isolated lenses, form B's lens term with nothing fitted reads 1.00 +- 0.09 at
0.5-1.1 Mpc on both footings, and every LCDM line built here from the standard stellar-to-halo relation predicts more
signal than is seen (the standard line 2.2 times; after matching abundances 2.1 times; with the strongest veto model
1.6 times). Putting the stellar masses on a common scale does not remove it.

Cannot: that LCDM fails here, or that the data favour the framework. (a) Form B is itself SPLIT on this profile
(0.15-0.25 Mpc high by 2.1 to 2.9 sigma; outer shape low). (b) The excess sits in the massive tail of a rebuilt
population; cut at log M* 11.3 the head to head is no longer separated on the canonical footing (Dchi^2 +7.0; +17.5 alt). (c) The veto has only a first model here. (d) Published lensing of
locally brightest SDSS galaxies is generally read as agreeing with relations of this kind (recalled, not re-read for
this lane), which argues that a factor two is more likely selection or population than a failure of the relation.
(e) One data set, version 1, not blind.

What would settle it: Li et al.'s per-lens stellar masses (or lens list), and a public LCDM galaxy catalogue with the
same veto applied, graded by this lane's code.

## Files

`FROZEN_CRITERIA.md` (alone, db318dd121); `lip2.py` (before its first run, 3640702b34); `DEPARTURES.md` (D1
6146258f5c, D2 aba3cbe01b, D3 cd41563430, each alone and before its numbers); `lip2.out`, `lip2.json`;
`lip2_MUTATE_M1/M2/M3.out` and `.json`; `lip2_verify.py` (bb1595c6ee, before the graded run), `.out`, `.json`;
`lip2_posthoc.py` (9d0cbbeb44), `.out`, `.json`; `lip2_abundance.py` (6681566e76), `.out`, `.json`;
`lip2_lean_gen.py`, `LIP2.lean`, `LIP2_lean.out`, `LIP2_MUTATE.lean`, `LIP2_MUTATE_lean.out`.
Data: Li et al., arXiv:2612.18036, Zenodo 25262072 (CC BY 4.0); DESI DR1 BGS group catalogue v1.0.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing.
