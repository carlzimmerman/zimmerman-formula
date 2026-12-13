# QW4_MOVING_ACTION — DEPARTURES (D1..D6)

Lane QW4_MOVING_ACTION, qwen_4_push wave 2026-12-11. Criteria commit 6d219c5136.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled.

## D1 — Mid-run rescope recorded in QW4_Defs.lean

After the criteria commit, astra_63_push/MOVING_CRITERIA.md and Moving.lean (commits
1e140e2024, d8af70267a) assigned the fixed-time h,p slice variation and its composition with
Astra63.Unheld.snapshot to ASTRA (Astra63.Moving.actionToInfall). This lane does not duplicate
that target. The covariant derivation here connects TO it through the slice dictionary B9 of
qw4_covariant_lift.py. The build compiles astra_63_push/Moving.lean from source as an
additional record module (anchored) because the witness instantiation imports it.

## D2 — Script twin naming

FROZEN_CRITERIA.md section 5 names a script twin qw4_spherical_el.py in MUTATE mode that drops
the r^2 radial volume factor. This lane has a single symbolic driver, qw4_covariant_lift.py;
the frozen measure-drop twin is realized as its `--mutate-measure` mode (the density's radial
volume factor is replaced by 1 in every term; the claimed identities are unchanged). It fails
13/16 (B2, B3, B4), exit 1. The three other mutation modes (sign, 2over, flux) are retained and
each fails its frozen check. The unmutated control passes 16/16, exit 0.

## D3 — Reported line-66 crash in qw4_covariant_lift.py: checked, not present on disk

The continuation note said the on-disk qw4_covariant_lift.py fails to start at line 66 with
"not enough values to unpack" because the symbols list dropped `Lam`. Checked at restart:
line 66 is
`G, K, mu, Lam, a0, M = sp.symbols("G K mu Lam a0 M", positive=True)`
(six names; sha256 3ce01d49e3056efca9385ffe9dde636fe5671b96a03dd8b03782cab6ba96b9e0 before the
`--mutate-measure` addition). The script starts and all four original modes reproduce the four
committed captures line-for-line on their PASS/FAIL/checks lines. After adding
`--mutate-measure`, all five modes were rerun to fresh captures; the four original key-line
sets are unchanged. No discrepancy remains. The captures on disk are now the fresh reruns,
not the prior session's files.

## D4 — Witness scope (the handoff's own limits)

The affine potential Phi = -T s supplies only the required gradient at s = 0. The interior
Poisson variant (Phi replaced by the primitive of -(1+Q)/u^2, A = S - Phi) is checked
symbolically in section 4 of qw4_witness_check.py and is NOT formalized in Lean. The Lean
instantiation uses the affine PhiW_. Neither construction gives time evolution or certifies a
physical grid solution; the example is an example of the LOCAL premises only.

## D5 — Lambda and the 99% conclusion

Lambda SURVIVES in the potential equation (B4; lam_term_noncancelable in QW4_SphAction.lean).
This lane does not import the 99% conclusion into its covariant derivation; it bounds the
corrected force instead (|a_Lam| <= |Lam| R/6 on r <= R at a regular centre). The Lean
instantiation uses Astra's slice premises, whose stated scope excludes Lambda and the
homogeneous background; the balance is a valid consequence of Astra's theorem, not a
derivation of the 99% bound from the full covariant action. The covariant-to-slice constant
matching is not pinned by the record (B9b prints the residual and its zero condition
R/M = G).

## D6 — Axiom-audit breadth

The audit walks every theorem under QW4, QW4Witness, Astra63.Unheld and Astra63.Moving. It
therefore includes Lean's auto-generated structure/eq lemmas (mk.inj, mk.sizeOf_spec, eq_1
etc.); all report only [propext, Classical.choice, Quot.sound] or a subset. No sorryAx; source
scan over the lane modules: 0 code lines containing sorry/admit/axiom/native_decide/unsafe/
implemented_by.

## D7 — Termination-line hygiene (no number changed)

Every deliverable file now carries the mandated wave termination line at its end: the Python
drivers and Lean modules as a trailing docstring / comment block (no code change), and the
captured .out files as a lane note explicitly marked "appended after the run", so the run's own
verdict line (16/16, 14/16, ..., QW4 BUILD OK) occupies its original place immediately above
the note. After the comment-only edits the full build and every script were rerun: all counts
and verdicts are unchanged (control 16/16; sign 14/16; 2over 14/16; flux 15/16; measure 13/16;
witness 34/34; enclosure 158/158; QW4 BUILD OK), and the results JSON was regenerated from the
fresh captures. This commit changes no number, no verdict and no theorem statement.

## D8 — Index race: one hygiene commit swept concurrently staged sibling files

The hygiene commit f584195264 was intended to contain only this lane's 30 modified paths. The
pre-commit `git diff --cached --name-status` listed exactly those 30, but between that check and
the commit's pathspec expansion a sibling session staged 18 files under
qwen_4_push/AGENTS_2026_12_11/QW4_HEALTH_CONST/, and they entered the commit. Verified: the
commit contains 30 QW4_MOVING_ACTION paths plus 18 QW4_HEALTH_CONST paths; the sibling's
worktree content was not modified by this lane (nothing overwritten, nothing deleted), and no
number or verdict of this lane depends on those files. History is not rewritten on the shared
branch; this departure records the reconciliation. Later commits of this lane use explicit
single-path pathspecs.

## D9 — H1-H6 qualification (no number changed)

The frozen criteria's step-4 word names the H1-H6 -> Astra63.Unheld.snapshot bridge. This lane
does not formalize the H1-H6 premise family itself; what is Lean-certified is the DIRECT
instantiation of Astra63.Moving.actionToInfall on the explicit rational witness (which consumes
Unheld.snapshot inside Astra's theorem) plus the exact six-row rational certificate. REPORT.md
section 0 carries the qualification and section 7 item 6 names the H1-H6 formalization OPEN.
No number or verdict changes.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
