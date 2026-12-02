# ARA3 — result: no action passes every gate G0-G15

> **The registered Gaia DR4 wide-binary label is UNDECIDED on both footings, and R is UNDECIDED.** Nothing here reads the
> fit as a pass or a fail. kappa = 1/2 and 5.41 FITTED; footings never pooled; rule 6 stays ADOPTED; form B stays the form
> the record closes on. This lane adopts nothing and deposits nothing.

Criteria: `FROZEN_CRITERIA.md` (3b1e61673c), committed alone first. The dated log of every verdict is `FAMILIES.md`.
Calibration: `ara3_calibrate.out`.

**Result.** Seven families of completions of the bare law, and form B against the full list, were graded in the frozen
order. None passes every gate, so the name of decision 2026-12-02m is not used and nothing is deposited under it.

| family | died at | where |
|---|---|---|
| K, kernel shape (with the 14 ARA7 draws) | G1 (12 draws), G6 (mu_10); G2 for every kernel sharp enough for G1 | `FAMILIES.md`; `../ARA7_mutation_search_two_readings/engine/` |
| S, a fixed screen length | G2 at the registered length; G3 and G6 at the post hoc 0.09 pc | `FAMILIES.md`; ARA6 |
| B, modified inertia | G5 (lensing, 21 sigma) | ARA4; `ara3_calibrate.out` |
| A, isotropic external field | G2 (gamma_v 1.23-1.33) | ARA3_isotropic_external_field |
| N, the khronon out of equilibrium | G2 (Newtonian in motion), G8 | `famN_khronon_nonstationary/` |
| E, distance screens | G1, or G0 without an action | `famE_distance_screening/` |
| F, two fields (AeST / TeVeS limit) | G1 for every healthy member, G8 at f_G >= 0.96755 | `famF_two_field_limit/RESULT.md` |
| form B (the adopted form) | 9 PASSES, 6 FAILS (G0, G2, G8, G10, G11, G13), G15 NOT DECIDED | `formB_full_gates/TABLE.md` |

G2 and G15 are Arm A's gates: a screened form cannot pass both, and G15 cannot pass while the label is UNDECIDED. The
owner-facing statement in plain words is `../CLOSING_STATEMENT.md`.

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Not theory closed.
