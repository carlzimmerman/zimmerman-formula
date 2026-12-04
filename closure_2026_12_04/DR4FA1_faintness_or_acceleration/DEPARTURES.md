# DR4FA1 departures (append-only)

## D-FA1-01 (2026-12-04, written after fa1_power.py's one run, before fa1_run.py forms any data Delta)

**What happened (mock skies only).** fa1_power.py ran once (criteria e08b30c962, code b25c397da0). Twins:
- **T-N fails in every sample and footing (0 of 10).** The G_m arm has power below 0.80 everywhere (U 0.45 / 0.50, V 0.55 /
  0.75, canonical / alt), so the frozen rule drops the zG conditions and ACCELERATION CARRIES IT then needs only zF < 2 and
  zB >= 2. A Newton sky has no faint row at all (C1 about 0), so it satisfies both and reads ACCELERATION CARRIES IT. The
  frozen rule never asked whether there is a row to carry. That is a flaw of the rule, caught by its twin.
- **T-S fails in U (scrambled |z| < 2 in 7 / 6 of 10) and in V alt (7 of 10); passes in V canonical (9 of 10).** On average
  the scramble does what it should (A* skies: true-mass C1 about -0.007 / +0.013, scrambled C1 +0.087 / +0.085, against F_s
  +0.088 / +0.084), but sigma_Red was taken from Newton skies, and a large plant (ginf - 1 about 1.8) adds scatter between
  halves once the cells mix pairs of different true mass. The pass line was too tight for that plant.

**Frozen consequence, unchanged:** every per-sample word is **NO WORD (twin failed)**; the frozen rule's reading is printed
beside it. The second question's twin T-UV-N passed (10 of 10), so its frozen word stands as the rule gives it.

**Information-only amended reading (no word; declared now, before any data Delta):** `fa1_d1.py`.
1. Existence condition: a set has a row to carry only if F_s / sigma(F_s) >= 2; otherwise it reads **NO ROW**. Otherwise the
   frozen rule applies unchanged.
2. Amended twins on skies 0-9, same plants and expectations: T-A' (A*_f reads ACCELERATION CARRIES IT) >= 8 of 10; T-B'
   (B* reads FAINTNESS CARRIES IT) >= 8 of 10; T-N' (Newton reads NO ROW or NOT SEPARATED) >= 9 of 10; T-S' (true-mass
   Red / sigma_Red >= 2 in >= 8 of 10, and the mean scrambled Red within 2 SEM of zero, SEM = SD of the 10 scrambled Red /
   sqrt(10)).
3. The amended reading on the data is printed as information only, beside the frozen NO WORD, and only where all amended
   twins pass. No registered or lane word changes.

## D-FA1-02 (2026-12-04, written after fa1_run.py's one run, before the diagnostic below is run)

**What happened.** G0 failed in U: F_s +0.05096 +- 0.01705 against DR4RS1's +0.05435 +- 0.01722 (difference 0.0034,
tolerance 0.001); V passed (+0.08286 against +0.08364, difference 0.0008). Pool, cells, halves and the Newton stack are
built as DR4RS1 builds them, but the bootstrap seeds differ (this lane's keys, not DR4RS1's), and the matched difference
uses inverse-variance weights from the bootstrap sigmas, so the value moves with the seeds. The G0 tolerance (0.001) was
set without allowing for that. **Frozen consequence, unchanged:** U reads NO WORD (G0 failed); U's amended reading
(D-FA1-01) is NOT GIVEN.

**Diagnostic (information only, `fa1_d2.py`):** recompute U's and V's F_s with DR4RS1's own module functions
(`rs1_run.cell_ids`, `cell_rb`, `cell_boot`) and DR4RS1's bootstrap key ("U" / "V", "half_G_faint") on this lane's pool and
labels. If it returns DR4RS1's numbers to 1e-5, the G0 miss is the seed of the bootstrap weights and nothing else. This
changes no word.
