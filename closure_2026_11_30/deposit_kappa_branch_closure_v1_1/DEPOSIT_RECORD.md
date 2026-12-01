# kappa-branch closure deposit record, version 1.1

- Title: The kappa = 1/2 Branch, Closed as a Boundary: Not Derived, and the Last Premise Borrows a Horizon That Is Not There
- Version 1.1, published 2026-12-01 (UTC) as a NEW VERSION of 10.5281/zenodo.24697559 (v1.0), on the owner's approval
  relayed by the coordinator (v1.1 adding SGL1).
- DOI 10.5281/zenodo.24717012, concept DOI 10.5281/zenodo.24697558, https://zenodo.org/record/24717012
- Files: KBC_kappa_branch_closure_2026_v1_1.pdf (66,018 bytes) and KBC_kappa_branch_closure_supplement_2026_v1_1.zip
  (290,039 bytes, 112 files; manifest KBC_kappa_branch_closure_supplement_manifest_v1_1.json). Read-back (readback.json):
  both md5 checksums equal the local files; licence cc-by-4.0; version 1.1; the inherited v1.0 files were removed first.
- Gates passed before the token was read: pending, supplement, audit (142 of 142; --mutate bites on 3 checks including
  SGL1, --mutate-tex on 1), PDF.
- Zenodo returned HTTP 500 on the first newversion call (no draft was created; checked on the API) and on the first PDF
  PUT (retried and confirmed by size). publish.log holds the second, successful run.
- Lean re-run (lean_rerun.txt, Lean 4.34.0-rc2): SGL1, KPE1, D4F1, HZN2, NLX1 exit 0; each _MUTATE exit 1.
- Added in v1.1: SGL1 (closure_2026_11_30/SGL1_surface_gravity_at_L, result 06b4a1a125, register K850): Part A NO
  RHO-SOURCED HORIZON GIVES 1/2, PREMISE EQUIVALENCE TRUE, Part B MENU {1/2, 1, 2}; the conclusion now reads: the branch
  reduces to one premise, premise A, with no horizon behind it.
- Supplement built in a temporary worktree on origin/main 96e0b31a3b. HZN2's four git-ignored run logs (run_num_*.log,
  run_rerun_*.log) were copied in from the main checkout's working tree; none carries a home path or an email, so all
  four are in the zip (they stay git-ignored, not committed).
- Register mismatch, not quoted in the note: row K849 in kappa_attempts_register.csv says "half 1" (a menu containing
  1/2 under rules section 4), while D4F1's RESULT.md says "half 0". Left as found.
- Not in the note: PID1 (register K851, "PREMISE A NOT REACHABLE FROM GR + RHO") landed on origin before this kit was
  built; it was not requested for v1.1 and is not folded in.
- Word: kappa = 1/2 NOT DERIVED; the branch is closed as a boundary. The theory is NOT closed.
kappa = 1/2 and 5.41 FITTED. Rule 6 stays ADOPTED. Footings never pooled. Adopts nothing.
