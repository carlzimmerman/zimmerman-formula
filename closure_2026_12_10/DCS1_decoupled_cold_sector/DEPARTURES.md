# DCS1 departures (dated 2026-12-10)

- **D1 (after the KiDS number was seen).** The frozen KiDS row's absolute line (chi2 <= 94.98, the 99.73 % point of
  chi2(60)) is not met by the law-only reference on this harness either: law only reads chi2 268.58 canonical /
  207.79 alt with the frozen point-mass baryons (bin centres [9.9, 10.45, 10.7, 10.9] + log10 1.4) on Brouwer's four
  Fig 9 mass bins. The absolute part therefore cannot separate a DCS arm from the record's law here, and every arm
  reads FAILS on the letter. Printed beside, not replacing the frozen word: the relative part alone (Delta chi2 vs law
  only <= 9). Under it L-all with halo P reads FAILS (+799.6 / +1331.2) and L-bar with halo P does not fail
  (-59.8 / -21.5). The record's KiDS lensing row is graded elsewhere as a fit in a0 (KGD1 L1, Nobins file), not as
  an absolute chi2 line; this harness is DCS1's own and is not a record harness.
- **D2 (before the G13a number was seen).** The frozen data MUTATE ("dust x 0 returns each row's law-only number
  exactly") has no record law-only number in the G13a harness (the record's form B mode carries its own cold and
  screen). The G13a MUTATE is DL0: the L-all code with the dust set to the harness's baryons (bare algebraic law);
  it is printed with its Z and must differ from DL (the dust must move the prediction). On SPARC, KiDS and G11a the
  frozen form holds (exact equality with a separately coded law-only arm).
- **D3 (before any number).** G11a's MUTATE compares DL with dust x 0 to the LAW arm (point baryons, algebraic law),
  not to the record's 199.1118 / 195.8267 (the record's M3_formB carries rule 5 / 6 terms the DCS arms do not); the
  record numbers are K0 only.
- **D4 (build).** DCS1.lean peak RSS 5.79 GB on `lake env lean` (Mathlib import), under the 6 GB cap by 0.2 GB.
- **D5 (after the first G13a run was seen).** Code defect in DB / DL0: the law was written M_b (nu - 1) with
  nu = 1/2 + sqrt(1/4 + a0 r^2 / (G M_b)); at the innermost grid radius M_b = 0, so a0 r^2 / max(G M_b, 1e-300)
  overflowed to inf and 0 x inf gave NaN, which the running maximum spread to every radius (prediction 1e-29, Z +13.2
  in both footings). Fixed by the algebraically identical form M nu = M/2 + sqrt(M^2/4 + a0 r^2 M / G). DL (whose
  mass never reaches 0) is unchanged to every printed digit (Z -19.8982 / -19.6317 before and after). The pre-fix
  caches and report are kept in `cache_g13a_preD5/`. In the same edit two information modes were added (DLU, DBU:
  the law held flat beyond the harness's r_ta, FXG11 Model U's convention); they set no word.
- **D6 (record check, after the numbers).** The KiDS row's L-all result is not new: FMC6
  (`closure_2026_12_05/FMC6_kids_line_for_form_c_layouts/RESULT.md:44`) already graded "law everywhere + cold
  reference everywhere" on KiDS host-free lenses (fail). DCS1's KiDS row agrees with it on another data cut and is
  reported as a READ-consistent repeat.
