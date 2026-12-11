# SHL1 addendum A1: the energy known answer read up to the first fold

2026-12-10. Committed alone before the A1 script exists or is run. Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; not theory closed.
Append-only: `FROZEN_CRITERIA.md` is not edited. Footings never pooled.

## 1. What stands as first run

The main run (`shl1.py`, 400 shells) passes KA1, KA2, KA3, KA5, KA6 and the static-family checks and fails KA4 as
frozen: after a 5 % outward kick at constant mu_f the charge folds long before 5 Gyr (uniform kick: 0.021 Gyr, the
first shell meets the held core; kick tapered to zero at the core: 0.419 Gyr at 3.06 kpc). By section 4 of the frozen
criteria the numerical words of the lane as frozen are **NOT EVALUABLE**. That word stays on the record. The Lean word
(SHELL LAW PROVED) does not depend on it.

## 2. Why an addendum, and what was seen before it was frozen

The lead wrote KA4 expecting a kicked state to stay single-valued for 5 Gyr. It cannot: the smooth model has no
pressure in the stiff regime (T4c: every shell oscillates on its own period), so neighbouring shells drift out of
phase and meet after about 1 / (A |d omega / d r|), A the displacement amplitude (lead's hand estimate for the
tapered 5 % kick at 3 kpc: 0.34 Gyr). Section 5 already fixes that nothing is said past the first fold. So KA4 as
frozen tested something the model does not do, and its failure is a finding about the model, not about the code.
Seen before freezing A1 (all of the main run): every D table and fold time; the energy drift up to each kick's fold
(8.9e-5 and 2.7e-4 of the kick's kinetic energy, line 1e-3); the H1 identity (1.5e-4, line 0.02); the agent's scratch
fold times of the tapered kick at 200 to 800 shells (0.40 to 0.49 Gyr). A1 is therefore post hoc on this one known
answer. No gate, radius, mass, history, tolerance or word rule of section 4 is changed.

## 3. A1 known answers

- KA4' (seen): the frozen energy check read on [0, min(5 Gyr, first fold)], both kick profiles, tolerance unchanged
  (1e-3 of the kick's kinetic energy); the H1 identity unchanged (2 % of the pumped energy).
- A1-K1 (not seen; the fold is the continuum's phase mixing, not the grid): the same tapered kick at 2.5 % (6e10 Msun,
  canonical, mu_f, 400 shells) folds, and its fold time is 1.6 to 2.4 times that of the 5 % tapered kick.
- A1-K2 (not seen; convergence of the fold that decides the rotation-curve word): the 1e9 Msun H1 run, each footing,
  at twice the shells and half the time step still folds before t_0, and its fold time, counted from t_2, moves by
  at most 5 %.
- A1-K3 (not seen; convergence of an unfolded run not covered by KA6): the 2e11 Msun canonical H1 run at twice the
  shells and half the time step does not fold, and every reported D (at t_0 and its largest size over the last
  2 Gyr) moves by at most 0.005 dex.

## 4. A1 words

If KA4' and A1-K1 to A1-K3 pass, the gates of section 4 of the frozen criteria are read, unchanged, on the main
run's rows, and each word carries the suffix "(A1)": **RC BAND: LAYOUT REACHED / NOT REACHED (A1)**, **LENS BAND:
LAYOUT REACHED / NOT REACHED (A1)**, **DAMPS / NO DAMPING SEEN / FOLD FIRST (A1)**, with the reason per mass and
history. If any of them fails: **NOT EVALUABLE (A1)**.

The lead's expectation from the rows already seen: RC BAND NOT REACHED (H1: 1e9 Msun folds, 6e10 and 2e11 pass; H2 and
H3 fold for every mass); LENS BAND NOT REACHED (H1: 6e10 and 2e11 lag, 1e9 folds; H2 and H3 fold); FOLD FIRST.

## 5. Limits

Those of section 5 of the frozen criteria, plus: an A1 word is weaker than a frozen word, because the known answer
was restated after the numbers were seen. A fold ends what this smooth single-valued model can say; it is not a
statement about what a clock does after it folds. Script `shl1_a1.py` (imports `shl1.py`, changes nothing in it),
outputs `shl1_a1.out`, `shl1_a1.json`; one thread, nice -n 15.
