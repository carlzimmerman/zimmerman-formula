# RGK1 INVENTORY: what was read, and what the record already holds on the two KiDS stack rows under the adopted rule 6

2026-11-29, written before the criteria and before any script or number of this lane. TEST lane, not blind. Footings
canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10), never pooled. Kappa = 1/2 and the share 5.41 are FITTED. Cold
dark energy is a gravitating field component, never a particle. Nothing here says the data favour the framework.

## Read, in this order

1. `closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md`: rule 6 adopted with k = 3 (law unscaled inside
   R_3, XJ1's exact junction outside, reference layout at every radius for systems faster than v*(z)).
2. `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`: the form with its six rules; rows 12 and 13 are
   among those "not graded for the adopted rule".
3. `closure_2026_11_29/RSC1_rule_six_row_census/RESULT.md` and `rsc1_census.py`: the adopted layout is XJ1's `profile_E(ft,
   log M_b, z, "k3")` from the prefix of `xj1_lens3.py`; rows 12 and 13 classed N ("Each needs its own stack run with XJ1's
   exact_fn").
4. `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/`: RESULT.md (lensing section and A7), `xj1_lib2.py`
   (`exact_fn`, the halo-model form of the junction), `xj1_lens3.py` (A5, cases Ec2 / Ec3) and `xj1_lens4.py` (A7, FRZ1's
   leftover term inside R_set, post hoc), with their `.out` files.
5. `closure_2026_11_10/SRH1_settled_radius_history/srh1_lens.py`: the lens chain XJ1 copies (ONE1's `one1_kids.py` executed
   to its "primary" marker; own-halo table in (log M_b, z, log u); ONE1's frozen gate copied as `gate_of`).
6. `fable52_push/ONE1_counted_once/`: FROZEN_CRITERIA.md (gate lines G-K1 to G-K3, label rule), AMENDMENT_A2.md (the label
   for the KiDS host-free row), RESULT.md, `one1_kids.py` in full.
7. `closure_2026_11_09/KO2_kids_own_field_by_type/`: FROZEN_CRITERIA.md, AMENDMENT_A3.md (form B's predicted values,
   reported comparison), AMENDMENT_A4.md (diagnostics), RESULT.md, `ko2_formB.py` in full, the tail of `ko2_formB.out`, and
   the cache / output lines of `ko2.py` (grep only).

## What the record already holds on this question

- **Row 13 (ONE1, KiDS host-free).** Committed label "KiDS host-free: PASSES / PASSES" at PD1's share (X = 59.49 / 59.50
  M_b), the lens and every catalogued neighbour carrying the law's halo truncated where nu = 1 + X. Gate at 1.6 R_h, z all /
  late / early -1.14 / -1.46 / -0.65 (canonical) and -0.23 / -1.23 / +0.21 (alt); profile chi^2 1.9 / 0.9; early minus late
  +1.13 / +1.21.
- **XJ1 already put the adopted layout into the same chain, for the lens's own halo only.** `xj1_lens3.out`, case Ec3
  (exact junction at the third caustic, JNT2's v_L against v*(z) boundary): gate PASS / PASS, z all / late / early +0.1079 /
  -1.1345 / +0.5674, chi^2 0.8217, type difference +1.2314 (canonical); +0.6244 / -1.0268 / +1.0407, chi^2 1.2140, +1.2883
  (alt). **In that run the neighbours kept ONE1's counted-once halos** (`O["neighbours"]` with ONE1's kernel), so it is not
  the adopted layout for the neighbours. A7's leftover term (`xj1_lens4.py`) does not change these numbers to 4 decimals.
- **Row 12 (KO2, KiDS by type, neighbours modelled).** The lane's frozen label is NO VERDICT / NO VERDICT for both types
  (KA-3b failed); it is a label of the data's own outer field and does not depend on any form-B layout. Form B enters only
  through AMENDMENT A3's reported comparison: PD1's truncated phantom (share 59.49 / 59.50 M_b, z = 0 share tables), placed
  on every lens and every pool neighbour, in PD1's lensing convention 4 G DeltaSigma = G M(<R) / R^2. Primary R_ext measured
  0.277 +- 0.183 (late) and 0.487 +- 0.071 (early) in s_tot; form B predicts 0.038 / 0.007 (late) and about 0 (early);
  distances 1.31 / 1.48 s_tot (late) and 6.40 / 6.89 (early). KO2's RESULT reads early types as "neither" and late types as
  "cannot tell".
- **No lane has run the third-caustic layout through KO2's stack, or through ONE1's stack with the neighbours carrying it.**
  RSC1 says so, and a search of `closure_2026_11_29/` finds no such lane (RGD1 is the dwarf rows).
- KO2's caches (main kernel tables and per-lens neighbour columns) were kept outside the repo and no longer exist; they must
  be rebuilt by re-running a copy of `ko2.py`.

## Not read (house rule 3)

project_apeiron, reviews/claude_closure_review_2026_11_29, closure_2026_11_29/TFD1_third_caustic_dynamics, neon_push,
README.md, STANDING.md, any scorecard. The scorecard notes on rows 12 and 13 are known only as quoted in the brief and in
RSC1.

Kappa = 1/2 and 5.41 FITTED. Adopts nothing, relabels nothing.
