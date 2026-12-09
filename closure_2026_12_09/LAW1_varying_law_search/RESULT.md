# LAW1 — letting the law vary: nu(y, X)  (2026-12-09)

**Carl's decision (2026-12-09, typed in chat): "Yes, let the law vary".** This lane only. **Adopts nothing; form B
stays the record; no gate word changes.** kappa = 1/2 and 5.41 FITTED. Footings never pooled. Spec:
FROZEN_CRITERIA.md (071a53077b, committed alone before any code). Departures D1-D7 in DEPARTURES.md.

## 1. Verdict

**NO MEMBER BEATS FORM B / NO MEMBER BEATS FORM B** (canonical / alt). Controls all pass (K0, K1, MUTATE, Lean).

A varying law *can* pass G10c's five words on the record's table: 3,255,264 canonical and 530,936 alt two-factor
members do, and so does the simplest one, a single step that switches the boost off below y = 0.0025. None of them
survives the rest:

- **The pass comes from where the table puts the HUDs, not from physics.** The record's G10c table places each HUD at
  R_out = k r_h (k ~ 6.5-10), where its own field is y ~ 0.0024. At the radius where RAW10 actually measured the
  deficit on raw data, the same 91 HUDs sit at **y ~ 0.029** (alt 0.024), inside SPARC's range (SPARC's outermost
  rows reach down to y = 0.010). The y-step and the tide step switch **0 of 91** raw HUD rows; the raw median stays
  at -0.507 / -0.545 (D7, post hoc, sets no word).
- **Hold-out: FAILS on both footings.** FRIDA, TDG and MCQ get no lift (measured-radius y above the cut), and AGC
  114905's resolved VLA point (y = 0.016 canonical, 0.013 alt) stays at Delta -0.837 / -0.79.
- **Red team: FAILS.** The y-step holds the five words in only 8 / 20 (canonical) and 9 / 20 (alt) draws of 0.05 dex
  input jitter: the HUD rows sit 0.03 dex below the cut. The tide key fails R4: with the host tide in the invariant,
  HUDs and SPARC collapse onto one value (MASTER_SCREEN's 4/5 result, reproduced). The external-field key fails its
  bracket (HUD 0.010 a0 is below SPARC's 0.014 a0).
- **Lensing gets much worse.** Switching the boost off below y* makes an isolated lens Newtonian beyond
  77 / 137 / 243 kpc (M_b = 1e10 / 1e10.5 / 1e11). At 0.5-1.1 Mpc, where G11a's form-B prediction is already
  0.07-0.14 dex short, the prediction drops by a further 0.3-1.1 dex. The frozen G11 word stays FAILS (monotonicity:
  S <= 1 can only lower it), so the card does not show this cost.
- **Health.** Every tide-keyed member in the khronon carrier is a ghost (NOGO2 theorem 1 plus the lemma certified
  here: a bounded profile cannot keep s' >= 0 and s'' >= 0 everywhere). The y-keyed members are numerically healthy
  (QUMOND ellipticity, positive kinetic matrix), but the khronon completion is on record for the simple nu only, so
  G8 is NOT GRADED. The external-field key is not a local field of any action.

## 2. The best member, exactly

Best healthy frozen card (both footings): **MUT1's 11/4/2 seed times a y cut.**

Action (MUT1's writing, from the seed in `mut1_main_ckpt.json` when this lane read it; MUT1 is still running):

    S = S_EH[g] + S_ae[u; c1 = -c3, c13 = 0, c14 = 1e-6] (khronon frame u) + S_QUMOND[Phi, Phi_N] + S_m[psi; g]
    QUMOND:  lap Phi = div[ nu'(|grad Phi_N| / a0) grad Phi_N ],
    nu'(y, r) = 1 + S_seed(r) * S_X(y) * (nu_B(y) - 1),   nu_B(y) = 1/2 + sqrt(1/4 + 1/y)
    S_seed = { gk[r / 0.06139 pc] x cedge[r / (0.011 pc (M/Msun)^(1/6)), m = 7.326]  if g_e >= 1e-10 m s^-2 ;
               step[r / 88.94 pc]  otherwise }
    cold sector: cold dark energy share 5.41 x baryons, rules 5 + 6 (form B)

Law nu(y, X) with X = y = |grad Phi_N| / a0 (the surface-density key Sigma/Sigma_0 = 2y at a disc edge is the same key):

- canonical: S_X(y) = step(y / 0.002512)  (boost off below y = 0.002512; 1 fitted constant)
- alt: S_X(y) = cedge(y / 0.00631, m = 2) = exp[-(0.00631 / y)^2]  (2 fitted constants)

Full card (frozen), canonical and alt alike: **7 PASSES / 3 FAILS / 1 NOT DECIDED / 6 NOT GRADED**

| G0 | G1 | G2 | G3 | G4 | G5 | G6 | G7 | G8 | G9 | G10 | G11 | G12 | G13 | G14 | G15 | G16 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| F | P | P | P | P | P | P | NG | NG | P | NG | F | NG | F | NG | ND | NG |

G7 / G14 are NOT GRADED because the cut is off at the homogeneous background (y = 0); G10a, G12, G16 because MUT1's
length routine finds the law never fully on at large radius. The generous diagnostic card (D6: those rows taken
from the seed) is **11 / 3 / 2 / 1** canonical (G10 PASSES, G8 NOT GRADED) and 10 / 3 / 2 / 2 alt (on alt the cut
leaves S_X up to 0.42 below 1 at SPARC rows, so G10b and G10d are not carried). Even generously it trades G8 for G10 and does not
beat the seed's 11/4/2 on PASSES. Hold-out FAILS, red team FAILS.

All carded members (frozen tally; generous diagnostic in brackets):

| footing | key | member | seed: form B | seed: MUT1 11/4/2 | health | hold-out | red team |
|---|---|---|---|---|---|---|---|
| canonical | Ky | step[y rising, y* = 0.002512] | 6/4/1/6 (10/4/2/1) | 7/3/1/6 (11/3/2/1) | healthy, G8 NG | FAILS | FAILS (R2 8/20) |
| canonical | KT | step[T c^2/a0^2 rising, 6310] | stopped: GHOST | stopped: GHOST | GHOST | FAILS | FAILS (R4) |
| canonical | Ke | step[g_e/a0 falling, 0.01413] | 9/4/1/3 (10/4/2/1) | 9/4/1/3 (10/4/2/1) | no action | NOT TESTABLE | FAILS (bracket) |
| alt | Ky | cedge[y rising, 0.00631, m 2] | 6/4/1/6 (9/4/2/2) | 7/3/1/6 (10/3/2/2) | healthy, G8 NG | FAILS | FAILS (R2 9/20) |
| alt | KT | pow[T rising, 1.122e4, m 2] | stopped: GHOST | stopped: GHOST | GHOST | FAILS | FAILS (R2, R4) |
| alt | Ke | 2 x cedge[g_e falling, 0.01413, m 32] | 6/2/1/8 (9/2/2/4) | 6/2/1/8 (9/2/2/4) | no action | NOT TESTABLE | FAILS (bracket) |

The external-field key also costs the MUT1 seed G2: it switches the boost off for every system in a field above
0.014 a0, wide binaries included (g_e = 2 a0), so its card on the seed falls to G2 FAILS.

## 3. Stage (b): the static law on SPARC + the 105 HUDs (the record's G10c harness, five words)

| footing | key | one-factor members | five-word | best |
|---|---|---|---|---|
| canonical | Ky (y, = Sigma) | 30,800 | 267 | step[y rising 0.002512], HUD +0.021, rms 0.000 |
| canonical | KT (tide, = mean density) | 37,884 | 182 | step[KT rising 6310] |
| canonical | KP (Phi_N / c^2) | 30,184 | 0 (max 4) | pow[KP rising 2.8e-9, m 16] |
| canonical | Ke (g_ext / a0) | 18,788 | 3 | step[Ke falling 0.01413] |
| canonical | two-factor (top 2,000 per key, 31,996,000 pairs) | | 3,255,264 | notch[Ky] x 2 x pow[Ke] |
| canonical | mutation (40 gen) | | 3,821 distinct | step[Ky rising 0.002512] |
| alt | Ky | 31,108 | 25 | cedge[y rising 0.00631, m 2] |
| alt | KT | 37,884 | 5 | pow[KT rising 1.12e4, m 2] |
| alt | KP | 30,184 | 0 (max 4) | notch[KP] |
| alt | Ke | 18,788 | 1 | 2 x cedge[Ke falling 0.01413, m 32] |
| alt | two-factor | | 530,936 | cedge[Ky] x erf[Ke] |
| alt | mutation | | 3,835 distinct | notch[Ky] x cedge[Ky] |

Baselines (S = 1): canonical 4 of 5 words (the HUD line), alt 3 of 5 (D2: on alt the SPARC "all" median, -0.040,
also misses its canonical-calibrated interval). The gas-fraction key (diagnostic only, never carded; section 3 of
the criteria: gas and stars are the same baryons, so a gas key is a density / kinetic key in disguise or an
equivalence-principle violation) passes at most 4 words, best HUD median -0.57.

Health over all five-word members carried: canonical 3,242 healthy / 182 ghost / 28 ill-posed; alt 2,834 / 13 / 184.
"Healthy" here means the Q-carrier checks pass; for every healthy member G8 is still NOT GRADED (new nu) or the key
has no action (Ke).

## 4. Controls

| control | canonical | alt |
|---|---|---|
| K0: G10c harness at S = 1 reproduces the record (-0.6466 / -0.0031 / -0.0685 / +0.0171) | yes | (alt rows by D1) |
| K0: form B through the wrapped evaluate | 10/5/2/0 | 10/5/2/0 |
| K0: MUT1 seed | 11/4/2/0 | 11/4/2/0 |
| K1: planted tide step recovered (within 0.15 dex) | 0.006 dex | 0.020 dex (after D5) |
| MUTATE a0 x 10: five-word members in the whole search | 0 | 0 |
| MUTATE a0 x 10: form B card | stops at stage (i) | stops at stage (i) |
| units: every key unchanged under length / time unit changes | 3e-16 | |
| fresh-process regrade of every carded member's five words | reproduced | reproduced |
| Lean: LAW1.lean (lemma over R + bookkeeping, both footings) exits 0; LAW1_MUTATE.lean (planted 12/3/2/0) exits 1 on exactly the four no-beat theorems | exit 0 | exit 1 |

## 5. What would change this

A key that separates HUDs from SPARC **at the measured radius** (RAW10's), healthy in the khronon carrier, that is on
in vacuum and at the background, and that leaves isolated lenses alone. None of y, Sigma, tide, mean density,
potential depth or external field does: at the measured radius the HUDs overlap SPARC in every one of them. The
remaining doors are state keys (velocity dispersion / rotation, gas temperature) that no carrier on record has a
field for, and the data side: resolved rotation curves for the HUDs (as AGC 114905's cube was) to see whether the
deficit survives where y is measured, not assigned.

## 6. Files

FROZEN_CRITERIA.md, DEPARTURES.md (D1-D7), law1_core.py, law1_search.py (+ run_search.log, run_MUTATE.log,
law1_search.json, law1_search_MUTATE.json), law1_post.py (+ run_post.log, law1_post.json), law1_card.py,
run_card.sh (+ run_card.log, watchdog_card.log, law1_card.json, law1_card_ckpt.json), law1_result.py (law1_main.json),
law1_raw10_diag.py (law1_raw10_diag.json), law1_lean.py, law1_lemma.lean.in, LAW1.lean, LAW1_MUTATE.lean and their
.out files. No raw data. No network.
