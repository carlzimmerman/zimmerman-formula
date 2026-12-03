# DR4ML1 departures and notes (append-only; criteria 0635966d61)

- **D-ML1-01 (twin TW-D failed).** The mutated class (f = 1.15 planted on C3 only) was caught at >= 3 sigma in 0.85 of the
  U skies but only 0.40 of the V skies (V's C3 holds 855 close pairs; its f error is about 0.06). The frozen rule needs >= 0.80
  in each sample, so TW-D FAILS. Per criteria section 9, word 1 reads **NO WORD (twin failed)**, with the frozen rule's reading
  (MASS SCALE DEPENDS ON MASS) printed beside it. The boost word rests on TW-M, TW-B and TW-B2, which passed; it stands.
- **D-ML1-02 (cosmetic).** `ml1_result.out` prints each "shell - 250 pc" line twice (once inside each sample's loop). Same
  numbers; no effect.
- **D-ML1-03 (code-mutation check, added; not in the criteria).** `ML1_MUTATE=1` applies each class's f to the mirrored class
  (C1 <-> C6, C2 <-> C5, C3 <-> C4). It bites: the calibrated close pool moves from +0.001 to +0.025 in U and the calibrated
  k-free Delta moves by +0.03 in U and +0.01 in V (`ml1_result_MUTATE.out`). Information only.
- **D-ML1-04 (wrappers recorded).** No other lane's file was edited. In memory only: `sx1_run.mock_x` wrapped to keep its last
  output (the mock gN; asserted to return the same vtilde); `sx1_run.boost_add` wrapped (over DR4SR1's wrapper) for MERR, MUTC3,
  G125; for V, `sx1_run.cut_ok` replaced by a copy of DR4UX1's `cut_ok_shell`.
