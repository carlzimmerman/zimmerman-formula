# DR4FM1 result: the companion model calibrated in the Newtonian window does not describe the window, and the chain fails its own mock calibration

**POST HOC (earlier lanes saw these velocities), information only.** The registered Gaia DR4 wide-binary label stays
UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Nothing is
adopted. Nothing here says the data confirm, support, rule out, prove, favour or close anything.

Criteria `FROZEN_CRITERIA.md` (committed alone first); departures D1-D3 in `DEPARTURES.md` (each committed alone before
use); inventory `INVENTORY.md`. No network; nothing written outside this folder; `dr4ea1/` never read; DR4PG3's work files
never read.

## The words

| footing | word |
|---|---|
| canonical | **NO WORD** (mock calibration failed: E1, K0, C4 for every template, C5 for TP6 and the declared shape at 1.1375, C7 for every template) |
| alt | **NO WORD** (mock calibration failed: E1, K0, C4 for every template, C5 for TP6 and the declared shape at 1.1575 (the bare law passes C5), C7 for every template) |

By the frozen rule (criteria section 10) a failed calibration line stops every held-out and wide-pair data step. **The
held-out half's velocities and the wide pairs' velocities entered no number of this lane.** So there is no held-out
validation result, no wide-pair residual, no amplitude A and no upper limit on the data. The training-half fit was run, as
the criteria allow, as diagnosis only. It also fails badly, so the model would have failed the Newtonian-window goodness
of fit had the calibration passed.

## In plain words

The plan was to repair the forward model only where every gravity model predicts Newton (0.3-2 kAU), check it on held-out
pairs, and then predict the wide pairs. Two things went wrong, both before any wide-pair number.

1. **On the real training pairs, the model does not describe the Newtonian window, even with nine nuisance components free.**
   At the best fit the 41 statistics give chi2 816 on 32 degrees of freedom (p about 8e-151). The worst misfit is the RUWE
   distribution itself, at every angular separation, not only for close partners:
   - below 2.5 arcsec: 36 % of the data's pairs have RUWE >= 1.15; at the prior centre the model gives 2 %;
   - at 4 arcsec and beyond (little blending): 7 % against 4 %;
   - the lowest RUWE bin (below 1.0127) holds 13-29 % of the data but 38-40 % of the model.
   The blend term is strongly asked for (Delta chi2 3,579) and helps at small separations. It cannot repair the wide
   separations, where blending is weak. So the single-star RUWE proxy (DR4CS1's H4 calibration) is narrower than DR4's RUWE
   distribution for these stars. The velocity statistics miss too:
   - the medians of the data sit above the model by z +2 to +4 at 0.3-0.75 kAU and in the fainter magnitude bins;
   - in the high-RUWE bin the data's tail is much narrower than the model's companion tail (90th percentile z -8 at the prior
     centre).
2. **The chain fails its own mock calibration** (mock skies only, committed before any held-out or wide number):
   - E1: the emulator cannot follow the small-angle RUWE shares or the high-RUWE tail across the nuisance box (residual /
     replicate variance up to 3.5).
   - C4: a distance-dependent proper-motion noise that is not of the fitted form reads as a strongly negative boost
     (A = -3 to -4 sigma-bar on every template).
   - C5: planted boosts read low (TP6: 0.78 canonical, 0.47 alt; declared shape 0.81 / 0.75; bare law 0.89 / 0.95, for a
     truth of 1).
   - C7: the independent second implementation scatters 0.66-0.84 sigma-bar from the main path, against a mark of 0.3.

## Calibration table (mock skies; `fm1_cal.out`)

sigma-bar = mean reported sigma_A. Truth 0 except MP_T (truth 1).

| template | M0 null (C1) | MHI (C2) | MLO (C2) | MMS 4 % mass (C3) | MND noise (C4) | MP_T planted (C5) | C7 SD(A1 - A2) / sigma-bar | power (3 x median sigma_A) |
|---|---|---|---|---|---|---|---|---|
| TP6 can | -0.046 / 0.353 PASS | -0.32 (-0.79) PASS | -0.04 PASS | +0.01 PASS | -1.85 (-4.1) **FAIL** | 0.78 (-0.61) **FAIL** | 0.84 **FAIL** | 1.04 |
| TP6 alt | -0.069 / 0.319 PASS | -0.35 (-0.90) PASS | -0.04 PASS | -0.00 PASS | -1.72 (-4.1) **FAIL** | 0.47 (-1.62), cover 0.38 **FAIL** | 0.78 **FAIL** | 0.96 |
| decl. 1.1375 can | -0.058 / 0.212 PASS | -0.22 (-0.83) PASS | -0.03 PASS | +0.01 PASS | -1.12 (-4.0) **FAIL** | 0.81 (-0.91) **FAIL** | 0.77 **FAIL** | 0.62 |
| decl. 1.1575 alt | -0.038 / 0.188 PASS | -0.16 (-0.69) PASS | -0.02 PASS | +0.02 PASS | -0.91 (-3.8) **FAIL** | 0.75 (-1.34), cover 0.19 **FAIL** | 0.66 **FAIL** | 0.55 |
| bare law can | -0.024 / 0.127 PASS | -0.15 (-0.90) PASS | +0.00 PASS | +0.03 PASS | -0.50 (-3.1) **FAIL** | 0.89 (-0.85) **FAIL** | 0.68 **FAIL** | 0.37 |
| bare law alt | -0.026 / 0.107 PASS | -0.12 (-0.89) PASS | +0.00 PASS | +0.02 PASS | -0.41 (-3.0) **FAIL** | 0.95 (-0.50) PASS | 0.73 **FAIL** | 0.31 |

Note on TP6 canonical C5: mean 0.781 is 0.61 sigma-bar below 1, just over the 0.6 mark, so the line fails.
Other lines:
- E1 FAIL: median ratio 1.08; max 3.54 (held-out small-angle RUWE-bin-3 share), 2.95 (held-out high-RUWE tail), 2.79, 2.27.
- K0 FAIL: the neutral copy against `td1_lib.sky_cx`, 8 skies. Wide 0-150 pc: +0.0138 +- 0.0059 in median ln vtilde
  (2.3 standard errors); close 250-350 pc: -0.0077 +- 0.0036 (2.1); the other six slices are within 2. The copy uses a
  2,000,000-orbit pool and a different random stream layout; the failing slices are marginal, and with 8 slices one or two
  near-2-sigma differences are not unusual, but the line is frozen.
- C6 PASS: V1 and V2 pass on 30 / 30 M0 skies (N95 = 3). They pass on 93 % of MHI and 93 % of MND skies. So the
  window validation would not have flagged the wrong-population or wrong-noise skies.
- Nuisance recovery (information): M0 returns its truth closely (f 1.01, bbl 0.201, ms 0.955, alpha 1.39, es 1.13).
  - MMS: ms 1.014 for a truth of 1.04. The 4 % mass error is absorbed (A consistent with 0); about a third of it is
    pulled back toward the prior.
  - MND: the noise floor goes to 0.065 and es to 1.29, but the distance-dependent part leaks into A.
  - MHI: f 1.67 (truth 1.5). MLO: f 0.59 (truth 0.75).

## Training half (diagnosis only; `fm1_train.out`)

Fit, all Gaussian priors on: f 1.50 +- 0.04, muP 4.00 +- 0.11 (box edge), gq -0.96 +- 0.14 (near edge), bbl 0.236 +- 0.006,
ms 0.865 +- 0.014, zp -0.008 +- 0.010 mas, alpha 1.25 +- 0.09, es 1.41 +- 0.07, nd 0.019 +- 0.009 mas/yr. The fit runs to
edges of the box, and with p about 1e-151 its parameters are not measurements.

Which components the window asks for (Delta chi2 with the component held at its off value):

| component | Delta chi2 | criteria word |
|---|---|---|
| f | 1,766 | ASKED FOR |
| muP | 226 | ASKED FOR |
| gq | 22 | ASKED FOR |
| bbl | 3,579 | ASKED FOR |
| ms | 41 | ASKED FOR (pull -2.3 prior sd) |
| zp | 17 | ASKED FOR (pull -2.2 prior sd) |
| alpha | 2.5 | NOT ASKED FOR |
| es | 17 | ASKED FOR |
| nd | 5.1 | WEAK |

**Is the flat ~4 % scale a mass scale, a distance scale, or neither?** Frozen rule on R-flat: **not separable**. With the
priors removed, ms runs to the box floor 0.85 and zp to -0.021 +- 0.011 mas. Both move in the direction that *lowers* the
model velocities, not raises them. Inside this model the window's velocity level is carried by companions (f 1.5) and the
error scale (es 1.4), and ms then pulls the median back down. So the record's +4 % flat velocity scale (DR4JM1) does not show
up here as a mass or a distance scale. That statement is about a model that fails the window (p about 1e-151), so it is
weak in both directions.

## Two readings, at equal strength (no wide-pair number exists here)

- **A real boost.** Nothing in this lane bears on the wide pairs. What cuts against reading the window's failure as a sign of
  a boost: the window is where every gravity model predicts Newton, so a misfit there is a model or measurement problem.
  What cuts in its favour, as far as this lane goes: none of the nine contamination components, alone or together, makes the
  close pairs look like the model.
- **Newtonian pairs with hidden companions and other contamination.** What cuts in its favour:
  - the data ask strongly for companions (f 1.5, short periods, low mass ratios) and for a blended-light RUWE term;
  - the data's RUWE distribution is broader than the model's at every separation, which points at a measurement-quality
    term the model does not have.
  What cuts against it: no setting of the nine components reproduces the window (chi2 816 / 32). The data's high-RUWE pairs
  are less broadened in velocity than the model's companions predict.

## What failed, and what would be needed (for a later lane; not run here)

1. A RUWE model for single DR4 stars recalibrated on DR4 itself (the H4 proxy is too narrow at every angular separation).
   That is a model change, not a nuisance.
2. An emulator that follows the RUWE shares, for example a local design around the fit, or the shares modelled
   analytically.
3. A noise term with a distance-dependent form (C4 shows that a distance-dependent noise leaks into A).
4. A template response that is not read low when companions and nuisances are free (C5), and a second implementation that
   agrees to 0.3 sigma (C7). The global quadratic emulators of the two paths differ too much.

## Needs the owner's GO

Nothing was fetched. Nothing that this lane needed was missing on disk. The NSS multiplicity flags for 0.3-1.5 kAU pairs
(DR4SX1's listed in-list query, a few MB) would make the multiplicity-share statistic usable. They are not needed to fix
the failures above.

## Departures

- D1: the Hessian eigenvalues are floored, so no direction is wider than half the box. Nothing had been seen.
- D2: the blend term's box was narrowed to [0, 0.4] after a two-sky mock smoke test. At bbl ~ 0.7-0.8 faint stars at 1.5-2
  arcsec can never pass the RUWE veto.
- D3: one design sky with an empty RUWE bin was dropped (899 of 900 used).
- Code-only changes: a fresh process every 6-10 skies, to keep memory under the limit.

## Compute

- Skies: 1,526 sky pairs (U + V), about 6.1 s each by the 956 logged timings, so about 2.6 CPU-hours. Wall time about 2 h 10
  min at 3 processes.
- Calibration: 143 s. Training fit: 3 s.
- Resident memory under 2 GB for every sky process, with one exception: the 8 K0 skies (DR4TD1's two 4,000,000-orbit pools
  loaded beside this lane's pool) peaked at 2.93 GB for about 20 s each. That was over the 2 GB limit, and is disclosed here.
- Free memory 40-93 % at stage starts. Free disk 157.7-163.1 GB, never below 154.
- `work/` is 49 MB, git-ignored.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
