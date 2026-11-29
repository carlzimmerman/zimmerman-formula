# Version 1.2 kit, SHK3 and the new title (2026-11-22, later): PREPARED, NOT PUBLISHED

- Adds SHK3 (../SHK3_heat_free_held_phase, criteria sha256 46f47de0...52eea83; one amendment, A1, post hoc diagnostics) as a
  section after SHK2 and before RAD1 Part 1: SHK1's held phase kept a heat dof, the action's held phase has none; made
  heat-free, the first held zones (switching from t/t0 0.006) are crushed by the hot charge above them and every MAIN run
  stops on a zone inversion at t/t0 0.012-0.022 with 2-9 of 400 zones switched (f_held 0.01-0.13). Lane word NOT
  EVALUABLE on both footings; robust to 5x smaller time steps and N_z 200 (A1); known answers pass (KA-C1 = SHK1 bit for
  bit); MD (viscous heat kept in held zones) reproduces SHK1, so SHK1's held heat was compression heat. Limits: no
  interpenetrating held phase, no connected held regions.
- Abstract item (12) and the sharpened dilemma (with heat: pressure-supported off the law, SHK1; without heat: crushed
  during infall, SHK3) in the abstract, What is left and the .zenodo.json description; lead-verification line for SHK3
  (re-run from a mirror: ka, BASE, k_th, run_all, grade, diag; 51 json outputs identical apart from timing; N_z 200
  diagnostic and A1 runs not re-run by the lead); Limits and Files extended.
- TITLE CHANGED (TeX and .zenodo.json) to the proposal below: "What Builds the a0 Law's Standing Halo? Black Holes,
  Dark-Energy Conversion, Clock Completions and Energy Outlets Eliminated, and the Problem Narrowed to a Dilemma".
  Related identifiers unchanged.
- .zenodo.json hand-check against the TeX: two fixes. DTR1's "median 2.9-4.0 times" (the canonical k = 2 median 3.947
  rounds to 3.9, and the alt medians are not in the TeX) now reads "3.95 / 3.18 ..., canonical, k = 2 / 3" as in the TeX;
  "one log that carries a home path" now reads three logs (GLR1's two grader logs and DTR1's first attempt, as the
  manifest's excluded block lists).
- Audit: 350 of 350 (312 plus 38 SHK3 rows); new mode --mutate-shk3 BITES, and --mutate, -glr1, -cla2, -rad1, -stp1,
  -dsw1, -shk1, -shk2, -dtr1 all still BITE.
- Supplement: SHK3's whole folder added (scripts, criteria, amendments, inventory, RESULT, .out/.json, run logs and its
  runs_S1/, runs_S2/, runs_A1_dtfac005/ states, 3.4 MB; no home path, nothing left out). 1123 files, 12.40 MB; the
  exclusions are v1.2's (listed in the manifest).
- PDF: `tectonic -C`, exit 0, 13 pages, 147,244 bytes (the same overfull box at the CBK1 table).
- `python3 -I -B elm_zenodo_publish.py --check`: pending, supplement, audit (350 of 350) and PDF gates passed; Zenodo not
  contacted, token not read. NOT PUBLISHED; publishing needs the owner's word (`--newversion 24443975`). Untracked;
  nothing committed or pushed. Adopts nothing. kappa = 1/2 FITTED; not theory closed.

# Version 1.2 kit (2026-11-22): PREPARED, NOT PUBLISHED

- Copy of ../../closure_2026_11_21/deposit_v1_1 (v1.1, DOI 10.5281/zenodo.24443975; left unchanged, as is
  ../../closure_2026_11_21/deposit) into closure_2026_11_22/deposit_v1_2. v1.1's publish.log and readback.json are kept
  here as publish_v1_1.log and readback_v1_1.json; v1.0's as before.
- Adds, in this order: RAD1 Part 0 (the certified structural statement: static is forever under Lipschitz uniqueness;
  RAD1.lean exit 0, twin fails; 0(b) downhill without the held tail, uphill with it); the outlets tried and eliminated:
  STP1 (NOT CONSTRUCTIBLE (payment); T6 NO VERDICT as frozen), DSW1 (NO-GO with NG-P, NG-E, NG-L and the named escape),
  SHK1 (NOT EVALUABLE as frozen; under its amendments SETTLES OFF THE LAYOUT / HEAT SHORT), SHK2 (OVER-CONCENTRATES), RAD1
  Part 1 (P = 2 G beta^2 Sdot^2/(c^4 c_psi); NO WINDOW under post hoc A3/A4; as frozen WINDOW OPENS, ARTIFACT-DOMINATED);
  then DTR1 (frozen NO VERDICT; under A2 INVISIBLE IN ROTATION CURVES). A lead-verification section (the lead's own
  lines, not checkable from lane files, including SHK2's reproducibility defect: cap-stopped cells depend on machine
  load). Abstract items (9)-(11) and the dilemma; What is left rewritten around the dilemma; Limits and Files extended.
  .zenodo.json version 1.2 (description: three new items, the dilemma, lead verification; previous_version = v1.1).
- Criteria sha256 (each equal to the lane's FROZEN_SHA256.txt and its own json): RAD1 ad4a54f0...647e7fa, STP1
  44939f91...fb61101, DSW1 f72582a6...d4ed43a, SHK1 8d40ede7...e69dbfb, SHK2 0a2b3f6f...f0c0a7f, DTR1 3b06362b...fbc18d3.
- Audit extended to RAD1, STP1, DSW1, SHK1, SHK2, DTR1 (sha256, numbers against .json/.out/RESULT.md, words, Lean compile
  logs); new modes --mutate-rad1/-stp1/-dsw1/-shk1/-shk2/-dtr1. Counts and gate results: see the closing lines below.
- Supplement: v1.1's lanes plus the six new lane folders; left out: SHK2 runs/*.npz (saved fluid states, 18 MB;
  runs/*.json kept), DTR1 run_dtr1_first_attempt.txt (home path in a traceback), plus v1.1's exclusions (CLA2 runs/,
  GLR1's two grader stdout logs). The manifest lists the exclusions.
- TITLE NOT CHANGED at first (applied later; see the top entry). Proposed: "What Builds the a0 Law's Standing Halo? Black Holes,
  Dark-Energy Conversion, Clock Completions and Energy Outlets Eliminated, and the Problem Narrowed to a Dilemma". The
  present title's "Narrowed to Delivery" no longer covers the stopping dilemma that v1.1 opened and v1.2 sharpens.
- Publishing needs the owner's word: `python elm_zenodo_publish.py --newversion 24443975`. Untracked; nothing committed
  or pushed. Adopts nothing. kappa = 1/2 FITTED; not theory closed.

# Version 1.1 kit (2026-11-22): PREPARED, NOT PUBLISHED

- Copy of ../deposit (v1.0, left unchanged) with GLR1 added (new section, abstract item 7, What is left, .zenodo.json
  version 1.1) and a Lean certificate in lean/ (GLR1.lean 8 theorems, exit 0; GLR1_MUTATE.lean, ten mutants, exit 1).
- CLA2 folded in (2026-11-22): the clumpy-assembly slot is filled with a section built from
  ../CLA2_clumpy_assembly_clean (criteria sha256 a37ee16a...8dfe154; lane word NO VERDICT on both footings, NOT RESOLVED
  behind it; graded words canonical HIERARCHICAL ASSEMBLY DELIVERS / alt DELIVERS EXCEPT DWARFS; P1 caveat: short at
  log M_b 9.4), abstract item 6's closing sentence scoped to CPF1's regime, abstract item 8, What is left narrowed to three
  items, .zenodo.json CLA2 item. Audit extended to 181 of 181 (--mutate, --mutate-glr1 and --mutate-cla2 all bite).
  Supplement rebuilt with CLA2's scripts, criteria, amendments, RESULT, outputs, draws.json and logs; CLA2's runs/
  (101 MB of N-body snapshots, regenerable by cla2_nbody.py) is left out. `elm_zenodo_publish.py --check`: every gate
  passes. Publishing needs the owner's word (`--newversion 24431189`).
- publish.log and readback.json below are v1.0's, copied unchanged.

# Deposit record: the 2026-11-21 elimination note

- DOI 10.5281/zenodo.24431189 (record 24431189), concept DOI 10.5281/zenodo.24431188, version 1.0, published 2026-11-21
  EST on the owner's "Yes, publish it" (Zenodo dates it 2026-11-22 UTC).
- Files: ELM_halo_mechanism_elimination_2026.pdf (80,187 bytes, md5 51aa84602761def68a16063fd5f54990) and
  ELM_halo_mechanism_elimination_supplement_2026.zip (6,010,198 bytes, md5 98fdeff66ef996303b349a9328d98f14, 315 files).
- Public record read back (readback.json): both files' size and md5 equal to the local files.
- Gates before publishing: no pending marker; supplement equals its manifest and the working tree; audit 73 of 73;
  PDF newer than the TeX and carries the note's words. publish.log holds the run.
- The folder is untracked (commit freeze until Gaia DR4); the repository is not pushed. A next version uses
  `python elm_zenodo_publish.py --newversion 24431189` and needs the owner's word.
Adopts nothing. kappa = 1/2 FITTED; not theory closed.

## Version 1.1 DEPOSITED 2026-11-22 EST on the owner's "Yes, publish it"
- DOI 10.5281/zenodo.24443975 (record 24443975), new version of 10.5281/zenodo.24431189; concept DOI 10.5281/zenodo.24431188.
- Files: ELM_halo_mechanism_elimination_2026.pdf (107,808 bytes, md5 51cc69eece1c7d24ac6f76017dab7e72) and
  ELM_halo_mechanism_elimination_supplement_2026.zip (6,338,057 bytes, md5 23fb5403b525f6c6e5f1169a546f762b, 368 files).
- Public record read back (readback.json): both files' size and md5 equal to the local files; version 1.1.
- Gates before publishing: pending passed; supplement equals manifest and working tree; audit 181 of 181; PDF gate passed.
  publish.log holds the run (v1.0's log and readback kept as publish_v1_0.log, readback_v1_0.json).
- Adds GLR1 (held charge after gas loss) and CLA2 (clumpy assembly). Untracked, not committed, not pushed.
- No independent reader pass before deposit.

## Version 1.2 gates (2026-11-22, run on the kit as it stands)
- PDF: `tectonic -C`, exit 0, 12 pages, 140,621 bytes (one overfull box carried from v1.0 at the CBK1 table).
- Audit: 312 of 312 (v1.1's 181 plus 131 new rows). --mutate, --mutate-glr1, --mutate-cla2, --mutate-rad1,
  --mutate-stp1, --mutate-dsw1, --mutate-shk1, --mutate-shk2, --mutate-dtr1: all BITE.
- Supplement: 981 files, 11.00 MB (excluded files listed in the manifest's "excluded" block).
- `python elm_zenodo_publish.py --check`: pending, supplement, audit and PDF gates passed; Zenodo not contacted, token not
  read. NOT PUBLISHED.

## Version 1.2 DEPOSITED 2026-11-22 EST on the owner's "Yes, publish it"
- DOI 10.5281/zenodo.24452275 (record 24452275), new version of 10.5281/zenodo.24443975; concept DOI 10.5281/zenodo.24431188.
- Gates: pending, supplement (1123 files, 12.40 MB), audit 350 of 350, PDF. Public readback in readback.json (size + md5).
- Adds RAD1 (certified theorem), STP1, DSW1, SHK1, SHK2, SHK3, DTR1; new title ("...Narrowed to a Dilemma").
- Untracked; not committed, not pushed. SHK4 was running at deposit time and is not in v1.2.
