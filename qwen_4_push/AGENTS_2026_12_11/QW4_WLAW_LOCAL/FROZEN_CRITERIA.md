# QW4_WLAW_LOCAL — FROZEN CRITERIA (committed alone, first)

Carl's decision wave, 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. This lane uses a0 only as the SYMBOL SRA1 uses it (the law's
potential scale); no footing number enters any statement, proof or probe here.

This file is committed ALONE, before any script, number, Lean file or build output exists
in this folder, per the wave brief (qwen_4_push/AGENTS_2026_12_11/BRIEF.md).

## 1. The frozen question (Claude's ranked open question B4)

From qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md (pin 2e87fa3096), section B4:

> FEQ1.frw_field_equations, HIL1.total_action_stationary, FEQ1.hole_total_stationary and
> BHW1.wide_total_stationary all assume `Continuous W` on the whole real line. The law's
> own SRA1.Wlaw is NOT continuous there. Task: prove local versions that cover Wlaw on
> its domain. This gap is now stated in the published v2 notes.

The published gap, quoted from the record (pins below):

- FCN2_full_chain_note_v2/FCN2_full_chain_note_2026.tex (pin c1e2bfdaee), lines 186-188:
  "The law's own potential, as lane SRA1 defines it (\lean{Wlaw}), has W(0)=0 and
  W'(0)=0 in Lean (\lean{Wlaw\_zero}, \lean{lg\_W0}); it grows without bound as its
  argument approaches a_0, so it is not continuous on the whole line, and no Lean
  statement applies these theorems to it."
- BHN2_black_hole_note_v2/BHN2_black_hole_note_2026.tex (pin 38f15362c1), lines 31, 63,
  81, 156-157: same statement; "Not covered: the law's own potential W (not continuous
  on the whole line)".

The four record statements to be covered locally (read-only; never edited here):

| # | record theorem | file (pin) | conclusion functional |
|---|----------------|------------|------------------------|
| R1 | FEQ1.frw_field_equations | closure_2026_12_11/FEQ1_field_equations/FEQ1_FRW.lean:181 (5d9e2a370b) | IFF: (stationarity of dStot for every MVar variation on frwU I) <-> (three Friedmann/clock equations on I) |
| R2 | HIL1.total_action_stationary | closure_2026_12_11/HIL1_hilbert_variation/HIL1_SdS.lean:173 (ca4a122ffc) | HasDerivAt (fun eps => dS ... + int Phi ... W ...) 0 0, VarOKs class, D6 (US M Lam) |
| R3 | FEQ1.hole_total_stationary | closure_2026_12_11/FEQ1_field_equations/FEQ1_Hole.lean:134 (5d9e2a370b) | IDENTICAL conclusion and hypothesis shape to R2 (FEQ1's own docstring: "reproduces HIL1.total_action_stationary (same hypotheses, same conclusion)") |
| R4 | BHW1.wide_total_stationary | closure_2026_12_11/BHW1_hole_wide_chart/BHW1.lean:217 (3b94fa967d) | HasDerivAt (dStot ... W ...) 0 0, MVar class, D6 (UW M Lam) |

All four take (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0)
(hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) plus the background/class
hypotheses of their record statement.

## 2. Frozen method: what "local version" means here

HYPOTHESIS REPLACEMENT (frozen, identical in all four local versions): the single
hypothesis (hWc : Continuous W) is replaced by the triple

    (r : ℝ) (hr : 0 < r) (hWcLoc : ContinuousOn W (Set.Icc (-r) r))

Every other hypothesis stays byte-identical to the record theorem, and every conclusion
is the record conclusion verbatim (modulo binder names). F is NOT localized: its
continuity hypothesis stays global (deliberate scope limit, see section 3).

MECHANISM (frozen): truncate W to a globally continuous potential that agrees with W on
the interval the configuration actually visits:

    Wbar := fun s => W (min (max s (-r)) r)        (clamp into Set.Icc (-r) r)

then (i) apply the record theorem to Wbar (its Continuous Wbar, Wbar 0 = 0 = W 0,
HasDerivAt Wbar 0 0 all come from hr, hW0, hW); (ii) prove GERMS AGREEMENT at eps = 0
between the record's action-difference functional at W and at Wbar: every background in
R1-R4 has P identically zero on the background jet (FEQ1.bj: P := 0; BHS1.A6.j0:
P := 0, dP := 0), so along any variation line the W-argument is
K * Pn = K * sqrt(eps^2 * cL) = O(|eps|), uniformly on the compact support (the record's
own lip_bound estimates exactly this quantity, FEQ1_MainAux.lean:299-307); hence for
all eps in a window around 0 the arguments lie in Set.Icc (-r) r where W and Wbar agree,
the integrands agree pointwise, and the functionals agree on a neighbourhood of 0.
(iii) HasDerivAt is a germ property, so stationarity transfers back to W. New analysis
required: the confinement lemmas (uniform O(|eps|) bound on |K * Pn| over the support)
for the two jet families used (FEQ1.vj / Jq, and BHS1.A7.Jp with j0 (vS s M Lam));
everything else is record machinery used as a black box.

KINK CLAUSE (frozen): the kink at p = 0 is NOT avoided — all four configurations sit at
P = 0 on the background, so every variation line passes through the kink at eps = 0.
It is handled by ABSORPTION, not by avoidance and not by re-grading: the standing
hypothesis HasDerivAt W 0 0 makes the composed corner function differentiable at 0 with
derivative 0 (record mechanisms: BHS1.A6.W_abs, BHS1.A6.W_sqrt, Variations.lean:288-303;
SRA1.var_P_law / lg_Wline, SRA1_Legendre.lean:124-151: "the |P| kink is absorbed by
W'(0) = 0"). Wlaw meets it: SRA1.lg_W0 (pin 1897c6f44e). Consequently NO subdifferential
formulation is needed and the stationarity statements KEEP their ordinary HasDerivAt
grade. The lane must contain a proved lemma stating and exhibiting this absorption for
Wlaw (wlaw_kink_absorbed, section 4).

BOUNDARY CLAUSE (frozen): the boundary |p| < 1 (record units: the argument s = K*Pn of
W must satisfy s < a0; SRA1_Defs.lean:77-78, "meaningful for 0 <= s < a0") is respected
BY CONSTRUCTION: the truncation radius obeys r < a0 (witness r = a0/2), and the
confinement lemmas prove |K * Pn| <= r < a0 for every x and every eps in the window.
W is never evaluated at or beyond the boundary inside any computation of this lane; the
junk-region behaviour of Wlaw past a0 (Mathlib's Real.log conventions) is irrelevant to
every statement proved here. Witness lemmas frozen (section 4).

## 3. Frozen deliverables and coverage rule

Four local theorems, namespace QW4W, files QW4W_Trunc.lean / QW4W_Confine.lean /
QW4W_Local.lean (imports: FEQ1_FRW, HIL1_SdS, BHW1, SRA1_Legendre chains):

- L1 QW4W.frw_field_equations_local — covers R1 (same IFF conclusion, localized W bundle).
- L2 QW4W.total_action_stationary_local — covers R2 and R3 (their conclusions are
  syntactically identical; one theorem, plus the frozen alias
  QW4W.hole_total_stationary_local := L2 so the mapping is 1:1 on paper).
- L3 QW4W.wide_total_stationary_local — covers R4.
- Instantiations at the law's potential (the upgrade of the published record), with
  hypotheses (ha : 0 < a0) (hK0 : 0 < K) and r := a0/2:
  I1 wlaw_frw_field_equations, I2 wlaw_total_action_stationary (covers R2 and R3 at
  Wlaw), I3 wlaw_hole_total_stationary (alias of I2), I4 wlaw_wide_total_stationary.

COVERAGE RULE (frozen): a record theorem R is COVERED by a local version iff the lane
contains a Lean theorem whose conclusion is the record conclusion (syntactically the
same functional, modulo binder names), whose hypotheses are the record hypotheses with
exactly the frozen W-bundle replacement, proved with standard axioms only and zero
sorry, AND an instantiation at Wlaw (0 < a0, 0 < K) exists for it. Anything not
achieving this is reported as GLOBAL-ONLY or OPEN (step), honestly, with the reason.

Residuals declared GLOBAL-ONLY up front (not failures, scope limits):
- the F-potential's continuity hypothesis remains global in every local version
  (B4 names W only; F is the slip/stiffness potential, TPS1 territory);
- the four ORIGINAL record statements stand as they are (this lane adds, never edits);
- the P != 0 static sector is out of scope (SRA1 already uses Wlaw inside its domain
  there, cited, not re-proved);
- no claim is made about action-difference VALUES at finite eps away from 0: the
  statements are germ statements at eps = 0, exactly as the record's are.

## 4. Frozen witnesses (a witness for every hypothesis set)

- Wlaw meets the frozen localized bundle: wlaw_meets_hW0 (:= SRA1.Wlaw_zero),
  wlaw_meets_hWd (:= SRA1.lg_W0, needs 0 < a0, 0 < K),
  wlaw_continuousOn_Icc (ha : 0 < a0) (hr0 : 0 < r) (hr : r <= a0/2) :
  ContinuousOn (Wlaw a0 K) (Set.Icc (-r) r)  [argument 1 - s/a0 stays in [1/2, 3/2]].
- Kink absorption exhibited: wlaw_kink_absorbed :
  HasDerivAt (fun eps => Wlaw a0 K (kk * |eps|)) 0 0  (via BHS1.A6.W_abs + lg_W0).
- Boundary respect exhibited: confinement lemmas (confine_vj, confine_Jp) with the
  conclusion |K * Pn| <= r on a window, plus the instantiation choice r = a0/2 < a0.
- Variation-class witnesses (hypothesis sets are inhabited, not vacuous):
  w witness: QW4W.witness_mvar_frw — for every FRWData and t in I, an MVar
  (frwU I) variation non-zero at the slab point (via FEQ1.mvar_nontrivial + slab_pt +
  isOpen of frwU I). Wide-chart MVar witnesses: BHW1.interior_variation /
  horizon_variation (M = 1, Lam = 0, concrete points) cited. VarOKs witness:
  HIL1.varOKs_nontrivial needs (D6 (US M Lam)).Nonempty; the lane constructs a point of
  D6 (US 1 0) explicitly if the record definitions unfold cleanly; otherwise the
  witness is cited from the record and the shortfall is recorded in DEPARTURES.md as an
  OPEN (step) — decision frozen now, not at report time.

## 5. Frozen twins and controls (each twin must FAIL; each control must COMPILE)

Three twin pairs, twins/QW4W_T*.lean and twins/controls/QW4W_T*_control.lean, each twin
asserting content the record denies, with the mutation undone in the control:

- T1 CONTINUITY ASSUMED WHERE WLAW IS NOT: a file demanding the record's GLOBAL
  continuity hypothesis for the law's potential, i.e. asserting/using
  Continuous (SRA1.Wlaw a0 K) with a proof term that cannot typecheck against the true
  local fact (ContinuousOn on Icc (-r) r). Must fail to compile with an error inside the
  twin file. Control: the same file deriving the TRUE localized fact
  (ContinuousOn (SRA1.Wlaw (1:ℝ) (1:ℝ)) (Set.Icc (-(1/2)) (1/2)) via the lane lemma) —
  must compile.
- T2 ZERO-VARIATION-ONLY WEAKENING (the BHN1 v1 trap, HIL1.varOK_trivial): a file
  attempting to extract a NONZERO member of the analytic-level class BHS1.A7.VarOK from
  HIL1.varOK_trivial (whose content is that every VarOK field vanishes), e.g. citing
  varOK_trivial where a nonzero-variation existential is demanded — type mismatch.
  Must fail. Control: the smooth-class non-vacuity as the record states it
  (HIL1.varOKs_nontrivial shape / FEQ1.mvar_nontrivial cited correctly) — must compile.
- T3 KINK POINT ADMITTED INTO THE SMOOTH CLASS: a file admitting the boundary/kink
  structure into smoothness where the record denies it — asserting differentiability of
  SRA1.Wlaw a0 K AT the boundary point a0 (or supplying a wrong-point HasDerivAt term
  where a boundary DifferentiableAt is demanded). Must fail. Control: the TRUE
  absorption statement wlaw_kink_absorbed (corner absorbed at 0 by W'(0) = 0) — must
  compile.

Failure rule (frozen): any twin that COMPILES means the criteria were wrong — say so in
DEPARTURES.md and in REPORT.md. Any control that fails to compile blocks the run of
record: fix before reporting.

## 6. Frozen build discipline and thresholds

- Build script build_qw4_wlaw_local.py adapted from
  closure_2026_12_11/SLP1_radial_slip/build_slp1.py (pin 5e1eaeef71), with REPO depth
  THREE levels (this lane folder is qwen_4_push/AGENTS_2026_12_11/QW4_WLAW_LOCAL, so
  LANE/../../.. is the repo root). Compiles the full record import closure and the lane
  modules FROM SOURCE, one lean process at a time, into an EMPTY folder outside the
  repository passed as argv[1]; the record's own lake build folder is taken OFF the
  search path (only Mathlib and dependencies pre-compiled); LEAN_NUM_THREADS=2;
  nice -n 10. Toolchain: Lean 4.34.0-rc2, Mathlib per lake-manifest (verified present
  at build time; version line printed into the build log).
- Captured outputs written into the lane folder: qw4wlaw_build.out, qw4wlaw_axioms.out
  (#print axioms over EVERY theorem under namespace QW4W, via the environment-walking
  audit command), qw4wlaw_twins.out, qw4wlaw_anchors.out (SHA-256 of every record source
  in the closure, before = after), QW4_WLAW_LOCAL_results.json, qw4wlaw_probe.py and
  qw4wlaw_probe.out. Scratch stays in _scratch/ and is NOT committed.
- Thresholds: axioms over QW4W subset of {propext, Classical.choice, Quot.sound};
  zero sorryAx; source scan zero code lines containing sorry / admit / axiom /
  native_decide / unsafe / implemented_by; anchors unchanged; twins 3/3 fail as
  required; controls 3/3 compile; probe exits 0; the run ends with the exact line
  "QW4_WLAW_LOCAL BUILD OK" only if everything holds; peak resident memory of one lean
  process reported in REPORT.md (measured, per-module, macOS time -l).
- Numbers rule: every number printed (probe or report) carries its source file and the
  exact hypothesis set it depends on; probe values are labelled "probe — not a record
  number" where they illustrate a lemma's mechanism rather than feeding any claim.
- Commit discipline: this criteria file committed ALONE first; the result commit lands
  on top when the run is complete; pathspec-only git add (explicit files listed before
  staging; git diff --cached --name-status checked; nothing foreign staged); index.lock
  friction handled by bounded polling, never deleting a live lock; before retrying a
  timed-out commit, git log --oneline -3 -- <this folder> to check it landed.

## 7. Frozen words (exact lane vocabulary)

PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED /
STATEMENT FALSE. Expected outcome if the build passes: PROVED (scope) for each of
L1-L3 and I1-I4, scoped to "chart-local, P = 0 sector, action differences, germ at
eps = 0, W continuous on Icc (-r) r with r < a0". Anything not achieved is reported
OPEN (step) or as a GLOBAL-ONLY residual with the reason named. A negative result is a
deliverable, not a failure. No gate word is written for the record; the published v2
notes are not edited here — upgrading them is Carl's call (the brief reserves that).

## 8. Frozen failure rules

- If the confinement (uniform O(|eps|) argument bound) cannot be proved for a
  configuration, that record theorem stays GLOBAL-ONLY; the lane reports which and
  exactly why. The confinement is the one genuinely new analysis; if it fails for one
  family, the dependent local theorems are reported OPEN (step), never faked.
- If a truncation-step lemma (clamp continuity, germ transfer, Wbar point conditions)
  fails in Mathlib's current API, the failure is recorded verbatim in DEPARTURES.md and
  the affected theorem is reported accordingly.
- Never edit record files, closure_2026_*/**, lakefiles, root ELV1.lean, DRV1 files, or
  another lane's folder. If a sibling edit appears mid-run, stop and reconcile in the
  report; never overwrite.
- No network. No fabricated numbers. The probe computes everything live from the
  record's own Wlaw formula.

## 9. Deliverables checklist

FROZEN_CRITERIA.md (this file, first, alone); REPORT.md; build_qw4_wlaw_local.py;
QW4W_Trunc.lean, QW4W_Confine.lean, QW4W_Local.lean; qw4wlaw_build.out,
qw4wlaw_axioms.out, qw4wlaw_twins.out, qw4wlaw_anchors.out; qw4wlaw_probe.py +
qw4wlaw_probe.out; QW4_WLAW_LOCAL_results.json; twins/ (3 twins + 3 controls);
DEPARTURES.md (D1..Dn); SOURCES.md (every record file read, with commit pin). Every
deliverable file ends with the termination line, verbatim.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
