# BHN2 kit: version 2 of the black-hole note (research note, DRAFT, NOT PUBLISHED)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Title: "A Machine-Checked Stealth Schwarzschild-de Sitter Solution of a Khronon-Flux Action" (version 2.0). It is the
corrected version of the published note BHN1 (DOI 10.5281/zenodo.25096659, concept DOI 10.5281/zenodo.25096658; both
read by `BHN2_sources.py` from version 1's receipt `closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_record.json`
at the pin). The words "Modulo the Hilbert Variation" are dropped because Hilbert's variation is now proved in Lean on
the chart (lane HIL1).

**What version 2 corrects.** The fidelity check PNF1 (`closure_2026_12_11/PNF1_published_note_fidelity/`) found that
version 1 called its admissible variations smooth, while the Lean class it rested on (`BHS1.A7.VarOK`) asks the
analytic level and holds only the zero variation (`HIL1.varOK_trivial`); 18 sentences rested on that class, and two
sentences on slot derivatives left out det g < 0 and Q > 0. Version 2 states every such sentence on the smooth class
(HIL1, FEQ1, BHW1, BHS1 A11), carries an erratum box in the introduction, a correction sentence in the abstract and a
section "Changes from version 1"; `CHANGES_FROM_V1.md` has one row per PNF1 entry not graded FAITHFUL. **State:
DRAFT, NOT PUBLISHED.** Publishing (a new version of the existing Zenodo record) is the lead's step on Carl's decision;
this kit has no publish script, no decision file and no receipt. Version 1's referee report is in version 1's kit
(`closure_2026_12_10/BHN1_black_hole_note_DRAFT/REFEREE.md`); version 2 has not been read by a referee.

- **Pin:** `BHN2_pin.txt` (first word: origin commit 236a6924cb). Everything is driven by it; nothing in the TeX is
  edited by hand when the pin moves.
- **Sources:** every number and record word is a macro read by `BHN2_sources.py` from committed files at the pin:
  all of version 1's facts (BHS1 base result and A5-A8, D52, the BHS1 Lean outputs, DRV1 A19, the gate tally, FRZ1's
  closure sheet, the toolchain, FCN1's DOI, the author line), plus version 1's receipt (deposition id, DOI, concept
  DOI), the words and runs of record of HIL1, FEQ1, BHW1, NVA1 and BHS1 A11 (their VERDICT.md / RESULT_A11.md and axiom
  outputs), PNF1's section title for this note, DRV1's addenda A20-A22 on S18, and the commits of the spine patches that
  are written and not applied. Two checks in the sources script fail if `total_action_stationary`,
  `hilbert_variation`, `wide_total_stationary` or `hole_total_stationary` appear in DRV1's RESULT.md or SPINE.md at the
  pin (they do not: the patches are not applied there).
- **Zenodo metadata** (`BHN2_zenodo_metadata.json`) is written by the build from the facts: `version` "2.0";
  `built_from.record` = "NEW VERSION of record 25096659 (concept DOI ...)"; related identifier FCN1's DOI with relation
  `continues`; the description carries the correction and the limits.

Order (from the repository root; the Lean rebuild first, into an empty work folder outside the repository, one Lean
build at a time on the machine):

    nice -n 17 python3 -I -B closure_2026_12_11/BHN2_black_hole_note_v2/BHN2_lean_build.py <empty work folder>
    nice -n 17 python3 -I -B closure_2026_12_11/BHN2_black_hole_note_v2/BHN2_sources.py
    nice -n 17 python3 -I -B closure_2026_12_11/BHN2_black_hole_note_v2/BHN2_build.py
    nice -n 17 python3 -I -B closure_2026_12_11/BHN2_black_hole_note_v2/BHN2_audit.py
    nice -n 17 python3 -I -B closure_2026_12_11/BHN2_black_hole_note_v2/BHN2_audit.py --twin

**Lean rebuild from zero** (`BHN2_lean_build.py`, adapted from the reference kit's `BHN1v2_lean_build.py`, itself from
`build_bhw1.py`): extracts the pin's sources with `git archive`, compiles the import closure of `BHN2_Cited.lean` from
source one Lean process at a time with the record's own lake build folder off the search path, prints the axioms of
every Lean name the TeX prints (by its full name; short forms marked `-- as:`; the four namespaces the TeX prints as
`open` lines), scans the compiled sources for sorry / admit / axiom / native_decide / unsafe / implemented_by, and runs
the twins (`BHS1_A7_MUTATE`, `BHS1_A11_MUTATE` from the pin and the kit's `lean_twins/`: varOKs_nontrivial without its
non-empty hypothesis, chart_point at r = 2, EinG_sds on sin theta != 0, wide_value_ne_zero without K != 0; each must
fail, each control must compile). Outputs `BHN2_lean_build.out` (last line `BHN2 LEAN BUILD OK`),
`BHN2_lean_axioms.out`, `BHN2_lean_twins.out`; all of them, the Cited file, the script and the twins are archive members.

**State:** see `BHN2_build.out` (BUILD: FINAL; tectonic from its cache with SOURCE_DATE_EPOCH 2026-12-11; PDF and
archive each built twice identical; 0 warnings), `BHN2_audit.out` (A1-A19: version 1's checks, with A10 comparing every
archived record member with `git show <pin>:path` and checking that the pin is an ancestor of origin/main (differences from HEAD
and from the working copy are printed as information only), A12 checking dotted Lean names in their namespace, A13 the new limits (the law's own potential among them),
A14 the Carroll sentence "no longer a premise", A15 the correction sentence, the section "Changes from version 1" and a
row for every PNF1 entry not FAITHFUL, A16 the later lanes' theorems printed with standard axioms, A17 the standing
scope on W, F and the FAITHFUL entries edited, A18 the set of Lean names printed in the TeX equals the set in
`BHN2_Cited.lean`, A19 the Lean rebuild: last line OK, the logged SHA-256 of `BHN2_Cited.lean` equals the file's, every
axiom line standard, every twin failing and control compiling, outputs archived) and `BHN2_audit_twin.out` (A1 catches
a changed lane word; A15 catches the section removed; A17 a narrowed scope; A18 one more printed Lean name).

**Re-pin** (after a lane lands on origin; no fetch is done by the kit): write the new origin commit as the first word
of `BHN2_pin.txt` and run the five commands (the Lean rebuild first). A10 compares archived files with `git show
<pin>:path` and requires the pin to be an ancestor of origin/main; HEAD and the working copy may move after the pin.

kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word.
Cold dark energy is a gravitating field component.

PUBLISHED 2026-12-11 as version 2.0: doi:10.5281/zenodo.25110485 (new version of doi:10.5281/zenodo.25096659; concept doi:10.5281/zenodo.25096658). Receipt: BHN2_record.json. Any wording above that calls this kit a draft or unpublished describes it before that date.
