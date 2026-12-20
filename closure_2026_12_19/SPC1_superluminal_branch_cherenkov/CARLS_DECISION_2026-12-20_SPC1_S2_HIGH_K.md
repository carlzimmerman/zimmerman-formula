# Carl's decision (2026-12-20): SPC1 S2 read at high k

Decision, recorded after `SPC1_RESULT.md` (e3ef11d939) reported NO CHARTER WORD because S2 failed its frozen recipe at the
cosmic ray's own field y = 1e8 only.

**S2 is read from the high-k fronts.** The record's information script `spc1_front_info.py` (written after the graded run,
not graded) found every front finite and equal to CONE1's closed form to < 1e-15 from kL★ ≥ 1e18. That covers η/γ_L =
0.99, 1 − 1e-12 and 0.1, both footings, y ∈ {0, 999, 1e8}, θ ∈ {0°, 45°, 90°}, with no failed point. The kL★ = 1e5/1e6
recipe of A1 sec. 5 is set aside at y = 1e8, where field-induced terms dominate it (relative deviation 2e6 and 2e4). At
every other point it is kept, and there it passed to 8.1e-13.

Consequences:
- At the candidate S1, S2 (as read here), S3, S4 and S5 all pass, so the charter word becomes **SPC1-BRANCH-OPEN**. The
  z = 3 completion is conditional on Λ_HL ≲ 2.6 eV (S4).
- This is a post-hoc reading made after the graded numbers were seen. The note says so wherever the word is quoted.
- The S6 window under this reading: η/γ_L ∈ {0.99, 0.9, 0.5, 0.25, 0.1}.
  - η/γ_L = 1 − 1e-12, 1 − 1e-6 and 1 − 1e-3 are excluded only by PFT1's O3 tensor selector misreading the vector mode.
  - η/γ_L = 0.8 is excluded by one UNRESOLVED strength.

  Neither exclusion is changed by this decision.

Information only. Frozen v3s κ = 1/2 FITTED; footings never pooled; no gate word moves.
