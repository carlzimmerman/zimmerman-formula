# THE MISSING INGREDIENT — THE ANSWER THE RECORD CAN GIVE (2026-12-15)

Information only. Not a lane; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED; footings never pooled. Every number is from a committed lane (criteria commit in
brackets).

## The question

9,850 DESI DR1 BGS galaxy groups. In a MOND-type (form B) law the group velocity dispersion is
set by the baryons alone: sigma_law^4 = (4/81) G M_ap a0. Groups whose satellites are old and red
are faster than that at fixed M_ap. What is the second ingredient?

## The short answer

**A state of the group's own satellite population — its quiescent fraction s_q — carried as a
second argument into the law; not the central galaxy, not the local environment, not the hot gas,
not an old-population mass-to-light ratio, not a tracer velocity bias.**

In QW27's full model the effect is **+0.0543 dex per SD of s_q** (SE 0.0037, z +14.63, both
footings), i.e. sigma^4 (equivalently the effective a0) is raised by a factor ~1.65 per SD of
s_q — written as sigma^4 = (4/81) G M_ap a0 x 10^(0.217 z(s_q)). The sign is positive: more
quiescent satellites, larger observed dispersion at the same M_ap.

## What the record has established (all on the same 9,855 kept groups of 13,226 measured)

| lane (criteria) | word | the number |
|---|---|---|
| QW19 COMBINED_RESIDUAL (b20f51c078) | COMBINED-FOUND | out-of-half z +27.1, R^2_B 0.078; stable {F4, F7, F12} |
| QW20 GAS_ML_DECIDER (8dd3c6205b) | GAS-DOES-NOT-ABSORB | s_* +0.0612 (z 4.65), s_g +0.0645 (z 4.19), diff -0.0033 (z -0.32); ML-CANNOT (old-population M/L root f* > 10) |
| QW21 FINDER_CONFOUNDER (cf0a1c3489) | CONFOUNDER-CLEARED | F4 +0.0655 / SE 0.0023 / z +28.42, n 9854 |
| QW22 ANISOTROPY (f16a9e7721) | NO-DATA | 1,643 groups < 2,000 floor |
| QW23 APERTURE_SCAN (c19e43ed03) | APERTURE-ROBUST | 250 kpc +0.0836 (z 17.15) -> 1000 kpc +0.0473 (z 22.71) |
| QW24 CENTRAL_SPLIT (fccf42565b) | SATELLITES-DRIVE | s_q **+0.0730, z +33.39**; c_q -0.0132 (z -5.18) |
| QW25 PHASE_SPACE (14b26f4ec3) | SURVIVES-PHASE-SPACE | s_q +0.0729 (z 33.13); ancient-only s_q +0.0622 (z 26.63) |
| QW26 STRUCTURE_CONTROLS (26b433bbfc) | SURVIVES-STRUCTURE | Model S +0.0570 (z 25.17); Model A +0.0539 (z 14.30) |
| QW27 LOCAL_DENSITY (dbb86d6fd4) | SURVIVES-ENVIRONMENT | Model E **+0.0543 / SE 0.0037 / z +14.63**; F10 z +9.0, F11 z +10.1 |
| QW28 VELOCITY_BIAS (bf18041dc2) | BIAS-WRONG-SIGN | within group quiescent satellites are COLDER: mean log10(rq/rs) -0.0873, z -16.58; Model B s_q +0.0857 (z 13.01) |

**Survived (does not absorb s_q):** the halo-based finder; the 500 -> 250..1000 kpc aperture;
the central galaxy's own quiescence; projected infall-phase-space proxy; group structure (lgR,
lgR^2, zc, central dominance, magnitude gap, mean colour); the local environment (F10 density,
F11 nearest larger group); the tracer velocity bias (QW28 — the wrong sign).
**Did not absorb either:** hot gas, an old-population M/L (QW20). **Not tested:** anisotropy
(no data, QW22).

## What it can be — the three readings still standing

1. **A formation-time / environment-carried second argument in the interpolation** (the record's
   B2 kernel fork: one mu(u, s) with s carried by the environment, not a global scale). s_q is a
   proxy for how long the group has been assembled. This is the reading the record's own structure
   asks for, and it is the only one that does not need new mass.
2. **Unmodelled baryons in old groups** (intragroup gas/ICL/dwarf satellites below the mass
   completeness limit that correlate with satellite redness). QW20 excluded only its modelled
   hot-gas and M/L roots; a cold/intragroup component at the level needed is not excluded.
3. **A remaining estimator-level effect tied to the satellite colour mix** (after aperture,
   phase-space, structure and velocity bias are ruled out). Least likely now.

## What would drive it from a lead to a law

- **(a) an independent group catalogue** (second survey / second finder) — replication; not on
  disk today.
- **(b) the one-parameter second-argument law test** — **DONE (QW29, FORM-REPLICATES on both
  footings; see Addendum)**: sigma^4 = (4/81) G M_ap a0 x 10^(4 beta z(s_q)), beta_A +0.0494
  (z 9.81), beta_B +0.0607 (z 11.10), z_diff -1.52, held-out slope +0.0036 (z 1.21), R^2_B 0.2304.
- **(c) a direct age/formation-time measurement** on the same groups (stellar-population ages)
  in place of the quiescent-fraction proxy.

## Status against the gate rows

This is **not a gate row**: the board is unchanged, 10 PASS / 5 FAILS / 2 NOT DECIDED; the
satellite-quiescence result is the record's B2 second-argument programme. The one signature-ready
row is still G13a (`OWNER_DECISION_SHEET_2026_12_15.md`).

## Addendum — 22:45 EST, 2026-12-15

- **QW29_FORM_HALVES — FORM-REPLICATES / FORM-REPLICATES** (criteria `259cc46ea3`, result
  `79eed146cb`): the one-parameter form fitted on half A (5,156 rows) gives beta_A +0.0494
  (SE 0.0050, z +9.81); on the untouched half B (4,698 rows) beta_B +0.0607 (SE 0.0055,
  z +11.10), z_diff -1.52, held-out slope on z(s_q) +0.0036 (z +1.21), R^2_B 0.2304. Controls
  K1 0/200, T1 bites. 4 beta = 0.20-0.24 -> effective a0 x 1.58-1.75 per SD of s_q.
- **GQS1_group_quiescence_note** (Claude; criteria `1f9251e7e6`; Zenodo DOI
  10.5281/zenodo.25266423): the QW18-QW29 lane table written up as a working paper; every
  number read from the committed results; Lean 13 theorems (+ negated twin 13/13 fails);
  not a gate row.
- **BHE1_a0_hole_entropy_note** (Claude; criteria e59ee3619c; Zenodo DOI 10.5281/zenodo.25264367):
  CERTIFIED — entropy of the Schwarzschild hole whose surface gravity is a0.
- Monkey lab: x5 and x6 stopped by the owner at gen 16,048 / 14,922 (states saved); x7, x8, x9
  continue (0 clicks).
