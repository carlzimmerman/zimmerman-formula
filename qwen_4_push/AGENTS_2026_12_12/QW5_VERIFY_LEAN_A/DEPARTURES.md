# QW5_VERIFY_LEAN_A — DEPARTURES

Deviations and reading rules actually applied. No threshold, claim or lane word was moved; nothing was
repaired; no lane file was edited.

- **D1 — termination line after the verdict in two captures.** The committed build scripts of
  QW4_S2B_WEAK and QW4_S14B_DOMAIN append the mandated wave termination note to their `.out` files after
  the run (S14B marks it `# appended after the run (lane note, no number changed)`). The frozen protocol
  asks for "last line exactly the claimed last line". Reading rule applied uniformly to all seven lanes:
  the verdict is the last non-empty line that is not part of that termination note; the note may sit
  after the verdict. No threshold or count moved; for the five lanes without the note the last line is
  literally the last line.
- **D2 — peak memory and wall time are advisory.** Frozen section 4 grades no memory or timing value.
  Audited peaks/walls are printed beside the lane's claims in `VERIFY_REPORT.md`. The audited peak is the
  value the lane's own build script reports from our rebuild; wall is the build-script wall on this
  machine. Both differ from the lanes' printed values at the few-percent level (D2 table in the report)
  and are not DIFFs. QW4_SLIP_LIFT's build script prints no peak line (its REPORT quotes a peak from
  `qw4lift_run.out`); that lane's peak is reported "not measured in this rebuild".
- **D3 — S18 was built twice.** The first full S18 build (r1) was followed by a reuse audit pass that
  did not re-time it; a second full from-source build (r2) was run into a fresh empty folder to recover
  a clean wall time and to test reproducibility. Both runs produced 61 theorems, 66 record modules,
  2/2 twins, 2/2 controls, 66 equal anchors and `QW4_S18_INTEGRATED BUILD OK`. The r2 captures are the
  committed ones.
- **D4 — S14B's committed build script indexes an extra record folder.** `build_qw4s14b.py` includes
  `deepseek_push/AGENTS_2026_12_10/SPINE3` in its flat module index for `S14b_formdomain`. The scratch
  mirror therefore stages that folder (copy, never write). Without it the lane's own dry mode stages 21
  record modules instead of the claimed 22; with it, 22 is reproduced and the class S14B captured module
  compiles. No repository file was touched.
- **D5 — S14B twin T1 fails by a missing typeclass instance.** `twins/T1_zero_space_admitted.lean` drops
  the `Nontrivial E` hypothesis and its proof ends in `inferInstance : Nontrivial E`, so Lean reports
  `error(lean.synthInstanceFailed)` at line 39:46. This is the mutation itself (the zero-space defect),
  not an import error, and it reproduces the lane's own captured failure verbatim; the control
  `C1_defect_exclusion` restores `Nontrivial E` and compiles. Classified as "fails on content".
- **D6 — declaration-count composition.** The audited theorem count is the number of non-internal
  `thmInfo` constants under the lane namespace (the same object the lanes count in their AUDIT line).
  It includes Lean-generated constants (structure-projection theorems, equation lemmas), so it can
  exceed the number of written `theorem`/`lemma` lines. Measured: written theorem/lemma lines
  S18 50, SYMCRIT 20, SLIP 22, CHART 55, WLAW 39, S2B 31, S14B 30; equation lemmas inside the audited
  set 1, 29, 7, 10, 0, 4, 4 respectively; the remainder is Lean-generated projection theorems (for S18
  the ten `VarPG.*` projections are named in `captures/QW4_S18_INTEGRATED/lane_result.json`). The
  comparison is apples-to-apples with each lane's claim, and every written theorem/lemma declaration was
  found in the audited set (no theorem declared outside the audited namespace).
- **D7 — no DIFF was repaired or explained away.** All seven lanes matched; the discrepancy section of
  `VERIFY_REPORT.md` says so explicitly rather than being omitted.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
