# QW4_S12D_HELD — frozen criteria (committed ALONE, before any script, number, Lean file or build output exists)

Wave: qwen_4_push / AGENTS_2026_12_11. Lane folder: `qwen_4_push/AGENTS_2026_12_11/QW4_S12D_HELD` (the only place this lane writes).
Shared brief: `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`. Read-only record inputs listed in SOURCES.md with commit pins.
Information only: adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L* FITTED; footings never pooled (this lane produces no dimensional numbers; the two footings enter nowhere below).

## 1. The frozen question

Row S12d of the gravity spine (DRV1 SPINE.md; SPINE4 README row S12d). Remaining obligation, verbatim from
`closure_2026_12_11/SPINE4_lean_foundations/README.md`: *"Complete the covariant calculation and derive a
consistent holding mechanism from an action if it is to apply beyond the frozen stress-free model."*

Updated by the dispatch context (neon_push/BRIEF_2026_12_11_HONEST_OPEN_ISSUES.md §2 and
qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md B1): **find a holder that is well posed with Q < 1
allowed, or prove a no-go in Lean for a broader class; and/or a consistent completion that keeps form B's
post-Newtonian limit, or a proof that none exists.**

Settled, NOT re-proposed by this lane (do-not-reopen list carried from the dispatch):
- zero-stress holder: NO-GO IN CLASS Z already proved (HCK1 A1, `N1_no_go`, `N2_no_go_D1`);
- aether vector for S12d: new field = new postulate, graded as such, not run here;
- class F repairs: NO REPAIR (any F'' > 0 caps J; HCK1 A5);
- P18M as is: ILL-POSED wherever Q < 1 (HCK1 A4/A5), and Q < 1 states exist (E1/E1g galaxy exteriors, E2 voids);
- P18 literal for a moving source: INCONSISTENT at every mu_K != 0 (HCK1 RESULT);
- minimal completion P18H: gives linear GR rather than form B's PN limit (HCK1 D2; neon brief §2).

The three sub-questions of the frozen task:
- **(1) covariant calculation**: carry the full tensorial variation beyond the screened flat ansatz, keeping
  stress, velocity and the clock's own current. Deliverable: an explicit statement of what the contracted
  Bianchi identity forces on ANY candidate reaction stress at linear order around the held configuration,
  with the general polarization kept (not just the HCK1 plane-wave sector), certified in Lean where the
  algebra is exact.
- **(2) holding mechanism in the action family**: does a member of form B's action family hold the clock for
  a moving source while staying well posed on the Q < 1 branch? Either exhibit a member and certify its
  consistency algebra in Lean, or prove the no-go extension in Lean with the EXACT scope — naming which
  hypotheses of the frozen model are dropped and which survive (stress-free? flat ansatz? slow source?).
- **(3) relation to the closed doors**: state precisely how the result relates to JCL1 (joint NOT
  CONSTRUCTIBLE in form B's action family, member sense), ARA7 (3,712-draw mutation search, no survivors)
  and HCK1 A5 class F (NO REPAIR). The lane must NOT re-run those searches; it must locate its question
  relative to them.

## 2. Frozen targets (each gets a numbered check in the lane script; PASS = the stated condition holds)

**T1 (calculation).** Exact linear-order bookkeeping, component-wise over `Fin 4`, Minkowski signature
(-,+,+,+), general symmetric perturbation h_ab and general wave covector p_a (no plane-wave direction
restriction, no polarization-sector restriction): the linearized Einstein symbol G^(1)_ab[p](h) built from
the first-order Christoffel symbols; the contracted Bianchi identity p^a G^(1)_ab[p](h) = 0 verified as a
polynomial identity; and the reaction-divergence theorem: for any matter system whose total stress has the
held-clock charge term (if a=b=0 then c=d else 0)-type structure with clock mass m and dust amplitude rho,
the extra stress R_ab must satisfy p^a R_ab = -(clock-source divergence) with the exact coefficient recorded.
Threshold: every identity closes by `ring`/`linear_combination` with zero sorry; the specialization to the
SPINE4 plane-wave covector (-k v_z, 0, 0, k) reproduces SPINE4's required_reaction_divergence RHS exactly.

**T2 (no-go extension, scoped).** In Lean: with the SAME hypotheses as SPINE4's held system (k != 0,
m != 0, rho != 0, v_z != 0, plus whatever T1 needs) and WITHOUT assuming stress-free — i.e., an arbitrary
reaction stress R satisfying only the T1 divergence constraint — prove whether a held solution exists.
Frozen expected outcomes, pre-registered (one must fire; if neither fires, the lane says so):
- **(a) EXTENDED NO-GO**: if the divergence constraint alone forces a = 0 and the velocity-compatibility
  polynomial again has no root in the retained window, prove it; the scope words name the dropped/surviving
  hypotheses explicitly (which of: stress-free assumption, flat ansatz, slow-source window, screen).
- **(b) WELL-POSED BRANCH WITNESS**: if a genuinely new member of the action family (or an admissible
  reaction compatible with one) survives the constraints AND is well posed on Q < 1, exhibit it with the
  certificate; the words grade it and the junction cost.
Pre-registered kill rule: a witness counts only if its stress-energy comes from an action member OR the
reaction is shown consistent with the K(Q) Noether identity; a bare algebraic solution with no action
source is NOT a holding mechanism (it would repeat the transverse-stress trap SPINE4 already named).

**T3 (PN-limit preservation).** The exhibited-or-no-go result is graded against the two frozen requirements
from the dispatch: well posedness with Q < 1 allowed, and preservation of form B's PN limit (gamma = 1,
alpha1 = alpha2 = 0 level; P18H's failure mode is "linear GR instead", so a completion that collapses to
pure linear GR without the form B structure FAILS this row). Threshold: the grading sentence is written
only after T1/T2 outputs are on disk; it quotes them, not memory.

**T4 (doors relation).** REPORT section quoting JCL1's closure sentence, ARA7's draw count and survivor
count, and HCK1 A5's class-F word, each with its file path, plus the lane's precise sentence locating the
holding-mechanism question relative to them (different question; no re-run; no contradiction). Threshold:
all four quotes present and attributable.

**T5 (twins/controls).** Twins (each MUST fail to compile or fail the stated check): see §4. Controls
(each MUST compile/pass): see §4.

**T6 (hygiene).** Zero `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/`implemented_by` in lane code;
standard axioms only [propext, Classical.choice, Quot.sound] on every theorem under the lane namespace;
every hypothesis set carries a non-vacuity witness; termination line on every deliverable file; no absolute
repo paths inside committed outputs; peak resident memory reported.

## 3. Words this lane will use (lane words, exactly)

PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE.
A scoped no-go is a deliverable, not a failure. An invented PASS is the one fatal error. Claim closure
only for the scope actually established. This lane never writes a gate word for the record and never
changes one: S12d stays OPEN unless the parent decides otherwise.

## 4. Frozen twins and controls (build discipline per BRIEF.md; pattern of closure_2026_12_11/SLP1_radial_slip/build_slp1.py, REPO depth three levels: LANE/../../..)

Twins (in `twins/`, each mutated file must exit non-zero with an error inside the twin file):
- **TW1 — stress-free hypothesis dropped silently**: mutate T1's/divergence theorem into a claim that the
  reaction stress is UNCONSTRAINED (divergence-free requirement removed), or drop the clock-charge term so
  the obstruction vanishes. Must fail.
- **TW2 — flat ansatz kept where the covariant version is claimed**: mutate T1 so the general-polarization
  theorem is stated only for the screened gauge-tensor sector (or fix p to (-k v_z,0,0,k)), then claim the
  covariant conclusion. Must fail (the generalized statement is false for the mutated restricted data).
- **TW3 — faster-than-light branch admitted**: mutate the velocity-compatibility step to admit the branch
  v_x^2 = (2 v_z^2 - 1)(1 - v_z^2) with v_z^2 > 1 (superluminal dust) as a legitimate held solution.
  Must fail (subluminality is part of the frozen physical scope; the mutant proves a false statement).
- **TW4 — witness without an action source**: mutate T2's witness criterion so a bare algebraic solution
  counts as a holding mechanism even when its stress cannot come from any action member. Must fail.

Controls (in `twins/controls/`, each must compile / pass): the unmutated statements underlying TW1-TW4:
C1 divergence constraint as proven; C2 general-polarization Bianchi + reaction theorem; C3 subluminal
branch excluded exactly as proven (with the vz^2 <= 1 boundary case handled honestly); C4 the witness
criterion with the action-source requirement intact.

Build: from source into an EMPTY folder outside the repository (argv path), record lake build folder OFF
the search path (only Mathlib and dependencies), one lean process at a time, `-DwarningAsError=true` for
lane modules, `#print axioms`/namespace audit over every theorem, anchor SHA-256 before/after on every
record file read, sympy used as DESIGN CHECK ONLY (Lean is the certification). Run ends with
`QW4_S12D_HELD BUILD OK` only if everything holds. Peak RSS measured and reported.

## 5. Failure rules

- Any number entering the record must be rerunnable from a committed script; every printed number carries
  its source file and hypothesis set.
- If the covariant calculation shows the SPINE4 linear obstruction is an artifact of the plane-wave
  restriction, say so plainly (that would be a correction to the record, reported, not buried).
- If no action-family member survives and no broader-class no-go can be proved within this lane's budget,
  the deliverable is the honest OPEN with the named blocking step — never a softening of the words.
- If another lane's edit appears mid-run in this folder's territory: stop and reconcile in REPORT.md.
- Git friction per BRIEF.md: pathspec-only adds; `git diff --cached --name-status` before every commit;
  bounded polling on index.lock; check `git log --oneline -3 -- <lane folder>` before retrying a timed-out
  commit. FROZEN_CRITERIA.md lands ALONE first; the result commit lands on top when the run completes.

## 6. Deliverables checklist

FROZEN_CRITERIA.md (this file, committed alone); REPORT.md; scripts (.py/.lean/.sh); captured .out files;
`QW4_S12D_HELD_results.json`; `twins/` (TW1-TW4 + controls C1-C4); DEPARTURES.md; SOURCES.md (every record
file read, with commit pin). Scratch stays in `_scratch/` and is NOT committed.

Termination line (verbatim, on every deliverable file):
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
