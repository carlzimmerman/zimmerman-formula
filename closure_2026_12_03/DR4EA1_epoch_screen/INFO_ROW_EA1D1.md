# DR4EA1 information row EA1D1: the flagged fraction of pair members by distance

**Status: REGISTERED when this file is committed (alone), 2026-12-04, before any code for it and before any pair star's
screen outcome exists** (the phase A driver has not reached S5; phase B has not started). Information only: **no word**; it
changes no gate, statistic, threshold, FAR, pass mark, sample, H4-EA, E / E1 word or DR4CS1 word. It is registered **after**
the velocity distance trend was seen (DR4FA1 c28e1a411a, DR4FA2 bd01ff5ac5, DR4TD1 37d44fadf7) and says so on every row.
It is not a new detector statistic (frozen criteria, draft section 7): it tabulates the frozen flags (D1, D2, D3 at FAR
3 %). kappa = 1/2 FITTED; footings never pooled; the 250 pc sample and the shell are never pooled. Nothing adopted. No
sentence here or in its output says data confirm, support or rule out a model or theory.

## Why

DR4TD1's ordinary-companion model makes the wide-binary excess climb with distance because the vetoes (RUWE, image
blending, resolved third stars, NSS) catch fewer companions farther out: in that model the surviving wide pairs holding a
hidden companion go from 17 % at 0-100 pc to 35 % at 450-500 pc. For companions with periods this screen sees (about
0.3-200 yr), that mechanism predicts how the flagged fraction of pair members changes with distance once the screen's own
loss of sensitivity with distance is folded in. A raw fraction alone cannot test it: the screen sees less farther out.

## 1. Observed

Per distance slice of the pair (catalogue d_pc): phase A 0-100, 100-150, 150-200, 200-250 pc on the 250 pc catalogue's
pairs (S7's R: every catalogue pair); phase B 250-300, 300-350, 350-400, 400-450, 450-500 pc on DR4CS1's R. The fraction of
evaluable member stars (delivered and `ok` in `stars.npz`) flagged at FAR 3 % (`flags.npz`, `flag_0.03`). Error: bootstrap
over pairs, 1,000 resamples, `default_rng(20261214)`. Beside it, the field stars' flagged fraction in the same slices
(expected near 3 % by the calibration). Only source ids, d_pc, the flags and the `ok` column are read; no velocity column.

## 2. Expected (the frozen section 5.1 population, as H4-EA uses it)

`ea1_power.py` executed unchanged above `run_sample` (as `ea1a_h4ea.py` / `ea1b_h4ea.py` load it), the phase's own pairs
(non-velocity columns), 8 replicas, multiplicity x 1.0 central with x 0.5 and x 1.5 printed. Each member of a model pair
that passes the registered cuts as modelled is flagged with probability 1 - (1 - FAR)(1 - P_det), P_det from the phase's
measured injection map at the member's G and distance (0 without a companion). Two versions, same companions (same seeds):

- **(a) MECHANISM:** the cuts at each pair's own distance (exactly as H4-EA);
- **(b) NO MECHANISM:** the cuts computed as if every pair sat at 150 pc (DR4TD1's counterfactual); the screen still at the
  true distance.

## 3. Comparison (per phase; never pooled)

For each of (a) and (b): f_obs(slice) = f_field(slice) + A x (f_model(slice) - FAR), A >= 0 free (the multiplicity level is
uncertain; the row tests the distance shape, not the level); chi2 over the slices with the bootstrap errors (dof = slices
- 1). Printed: A, chi2 and dof for each, and Delta chi2 = chi2(b) - chi2(a).

## 4. Power, before any flag

Committed with the code, before the first run: the same comparison on model skies, the observed fractions replaced by
binomial draws (the catalogue's member counts per slice) from (a) and from (b), using the draft's planning detector (the
measured injection map does not exist yet). Printed: the share of (a) skies with Delta chi2 >= 9 and of (b) skies with
Delta chi2 <= -9. If either share is below 0.5, every comparison of that phase carries **NO POWER** first.

## 5. Readings (information only; no word)

Delta chi2 >= 9: "the flagged fraction follows the mechanism's distance shape". Delta chi2 <= -9: "it follows the
no-mechanism shape". Otherwise: "not separated". Each with A for both versions. Phase A rows are labelled POST HOC (the
250 pc velocities have been seen); phase B rows carry "registered before DR4CS1 unsealed; scored after DR4CS1's aggregate
words were printed" and "registered after the velocity distance trend was seen". The screen sees only periods below
about 200 yr; a reading says nothing about companions at 30-1,000 AU, which carry most of the modelled velocity bias.

## 6. When it runs

Once per phase, on committed files only: phase A after the driver's S7 commit; phase B after S5B's commit. One run each;
no re-run with another seed, slice edge or FAR. Departures, if any, dated in `DEPARTURES.md`.
