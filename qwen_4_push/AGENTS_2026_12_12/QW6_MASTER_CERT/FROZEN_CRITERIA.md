# QW6_MASTER_CERT — FROZEN CRITERIA (committed ALONE, before any script, capture or Lean file)

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT`, qwen_4_push wave 2026-12-12.
Source: `qwen_4_push/neon_suggestions/04_TWENTY_LANES_FOR_QWEN4.md` lane **20**, part 1
(`QW6_LEAN_MASTER_CERT`), read with `FINAL_CLOSURE_2026_12_12.md` §4 and `MASTER_CARD_2026_12_12.md`
Column A. This lane is the composition half only; `QW6_PACKAGE_V2` is the other lane and is not
touched here.

Standing: kappa = 1/2, the share 5.41 and L* are **FITTED**, never derived. Footings are never
pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`; no number of this lane is
footing-valued, and no footing is printed as if pooled. Rule 6 and P9 stay ADOPTED. This lane
adopts nothing and changes no gate word.

This file is written and committed before the lane holds any script, Lean file, capture, JSON or
twin. It is not edited after the run; corrections go to `DEPARTURES.md` append-only.

---

## 0. The question, frozen

Lane 20 asks for ONE top-level theorem `TheoryOfGravity.certified` composing the already-certified
components into a single conjunction, with every premise printed: the components' own hypotheses
inside the conjuncts, and the still-pending pieces as **named hypotheses of the master theorem**.
Nothing may be faked: a pending piece is a hypothesis, never a theorem; a fitted number is a
parameter with its equality as a hypothesis, never deduced.

Frozen question: **can the record's existing certified Lean modules be imported into one module and
their theorems conjoined into one theorem whose own hypotheses are exactly the pending pieces plus
the fitted inputs, proved at `[propext, Classical.choice, Quot.sound]` with 0 `sorry`, with twins
that fail on content and controls that compile?**

The three frozen outcomes:

- **MASTER COMPOSED** — the module builds (exit 0, errors 0, sorry-warnings 0), the master theorem
  and every conjunct theorem audit to exactly `[propext, Classical.choice, Quot.sound]`, the twin
  set fails on content (each twin exit nonzero with the error inside the twin file), the control
  set compiles (each exit 0, no error), and the printed hypothesis list is captured.
- **MODULO a named component (exact)** — one named component cannot be imported/proved here; the
  master theorem is stated with that component named as an explicit hypothesis and the word names
  it. No other reduction is allowed; the missing component is not silently dropped.
- **OPEN (exact blocker)** — the module cannot be built for a reason that is not a named missing
  component (toolchain, import shadowing, a component whose own build is red); the blocker is
  printed with the failing module and the failing line.

## 1. The master statement, frozen

Name: `TheoryOfGravity.certified` (`namespace TheoryOfGravity`, module `MasterGravityCert.lean`).

**Form.** The conclusion is one conjunction. Each conjunct is the *type of an existing component
theorem, verbatim*, with that theorem's own hypotheses explicit inside the conjunct (universally
quantified, exactly as the component states them). The master theorem's own hypothesis binders are
therefore only:

- **(F) the fitted inputs, as parameters, never deduced:**
  `(Lam kappa share : ℝ)` with `(hLam : 0 < Lam) (hkappa : kappa = 1/2) (hshare : share = 5.41)`.
  `Lam` is used by the Λ > 0 conjuncts; `kappa` by the clock conjunct; `share` is printed as the
  fitted mass share and is consumed by no component (no component of the frozen list reads it) —
  that fact is reported, not hidden.
- **(N1) the ShortTimeCoupledSolution pending slice construction:**
  `(hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2)` — the printed hypothesis bundle whose
  construction is the one step QW5_SHORTTIME left open. It is consumed by the
  `shortTimeCoupledSolution_of_methodOfLines` conjunct.
- **(N2) the symmetriser existence:** `(hSymmetriser : TheoryOfGravity.SymmetriserExists)` — a
  named premise, defined in the master module as the existence of two nonzero reduced magnitudes
  and a positive-definite symmetric 2×2 `H` (the constraint-reduced symbol of QW5_J_FORM L3).
  QW5_J_FORM is *not* in the frozen component list; its L2 impossibility
  (`QW5JF.no_definite_symmetriser_functional`) and L3 construction (`QW5JF.Hred_mul_Gred`) are
  cited in `SOURCES.md`, and the reduction from the member's symbol to the 2-block is the premise.
- **(N3) the stationary member's data:** `(hStationary : TheoryOfGravity.StationaryMember Qm Cm eta
  u1 u2)` — a named premise, defined in the master module as the τ-independent form of the frozen
  moving system on the member's slab (carrier equation, cap, static force balance). The record's
  `QW5_CARRIER_STATIONARY` (`residual_zero`, `flux_identity`, `euler_iff_flux`) is cited in
  `SOURCES.md`; it is not in the frozen component list, so its statement is carried as a premise.

No other hypothesis is allowed. In particular the master theorem must not take as a hypothesis any
conjunct that it can prove, and must not restate a component hypothesis at master level.

## 2. The conjuncts, frozen (each cited by namespace and theorem name)

| # | component (lane) | theorem cited | its hypotheses (explicit inside the conjunct) |
|---|---|---|---|
| C1 | QW5_S2B_MULTID | `QW5.S2bMulti.existsUniqueMin_of_bounded` | `2 ≤ finrank`, `MeasurableSet Ω`, `IsBounded Ω`, `K`, `ell` |
| C2 | FormB (record `S2b/FormB.lean`) | `Spine4.S2b.formB_flux_lower` | `K`, `p`, `q` |
| C3 | FormB | `Spine4.S2b.formB_bregman_lower` | `K`, `p`, `q` |
| C4 | QW5_S2B_BUILD | `QW5.S2bBuild.poincareTest_iff_poincareCC` | `a`, `b` |
| C5 | QW5_S2B_CLOSE | `QW5.S2bClose.wlsc` | `K`, `a`, `b` |
| C6 | QW5_S2B_CLOSE | `QW5.S2bClose.poincareTest` | `a`, `b` |
| C7 | QW5_S2B_CLOSE | `QW5.S2bClose.strictConvexQ` | `K`, `a`, `b` |
| C8 | QW5_S2B_CLOSE | `QW5.S2bClose.midpointGap` | `K`, `a`, `b` |
| C9 | QW5_WSEQ | `QW5.Wseq.existsUniqueMin` | `K`, `a`, `b`, `ell` |
| C10 | QW5_WSEQ | `QW5.Wseq.weakSeqCompact` | `a`, `b` |
| C11 | QW5_B7_LAMBDA | `QW5B7L.exists_two_roots` (Λ = the master `Lam`) | `0 < M`, `0 < Lam`, `9 Lam M^2 < 1` |
| C12 | QW5_B7_LAMBDA | `QW5B7L.no_unit_rate_clock` (κ = the master `kappa`) | `T : ℝ → ℝ → ℝ` |
| C13 | QW5_SHORTTIME | `QW5ShortTime.shortTimeCoupledSolution_of_methodOfLines` | `hC1Slice` (N1) |
| C14 | QW5_CHAIN5 | `QW5Chain5.localMovingContinuation_of_coupledSolution` | `ShortTimeCoupledSolution` (from C13) |
| C15 | QW5_CHAIN5 | `QW5Chain5.exists_moving_continuation` | `eta u1 u2 B0`, `0 < B0` |
| C16 | QW5_CHAIN5 | `QW5Chain5.certificate_on_continuation` | its printed per-τ data rows `_heps hx hbx hfields hC h4a h4b h4c hQ0 hb hx112 ht hq hgap h6` |
| C17 | QW5_MOVING_BRIDGE / `astra_63_push` | `Astra63.Bridge.frozen` | H1–H6 verbatim |
| C18 | QW5_CERT_MOTION | `QW5CertMotion.surface_law_static` | `Qu N U Udot`, `hN` |
| C19 | QW5_CERT_MOTION | `QW5CertMotion.z_inequality_flux` | `u z a J b p Q C`, `hu hz hcap hQC h3 hJ` |
| C20 | QW5_HEALTH_SCREEN | `QW5HS.health_iff` | `eps alpha`, `eps ≠ 0`, `alpha ≠ 0` |
| C21 | QW5_R5_SLIP | `QW5R5.erad_closed` (Λ = the master `Lam` when applied) | `a0 Lam mu n n1 a r1 rr`, `a0 ≠ 0`, `n ≠ 0`, `a ≠ 0`, the denominator clause |
| C22 | QW5_S14B_TRACE | `QW5.S14bT.frozen_identity_imp_inner_term_zero` | `a b`, `0 < a`, `a < b`, the frozen identity, `u φ j` |
| C23 | QW5_ELV1_FINISH | `QW5EF.T5_growth_bound_galaxy_discharged` | its printed list (`0<a0`, `0≤k`, `0<R0`, `0<A`, `0<ε`, `0≤T`, `ContDiff 2 ψ`, `IsCompact Ks`, `SuppKI`, the wave equation) |
| C24 | QW5_P_ELIM | `QW5PE.forceLaw_of_elP` | `hS hS2 hA hd hEL hJ`, `x ∈ I`, `x ≠ 0` |

`QW5_MOVING_BRIDGE`'s own module `QW5_Premises` and `Astra63.Unheld` are imported (they are the
lane's stated component); the conjunct that carries the lane's certificate is
`Astra63.Bridge.frozen`, plus `Astra63.Unheld.snapshot` only if its printed statement is
self-contained (decided at statement time, never silently dropped: a departure is recorded).

## 3. The build, frozen

- Lean `4.34.0-rc2`, Mathlib `85e3a25e006c` (lake manifest), built from source outside the
  repository; the record's own `lean_2026/.lake/build` folder is OFF `LEAN_PATH`; `LEAN_PATH` is
  the lane's single output folder plus the lake environment's package paths.
- A single `LEAN_PATH` assembles the components: a fresh output folder outside the repository,
  populated module by module from source, in import order, one Lean process at a time
  (`nice -n 10`, `LEAN_NUM_THREADS=2`). Modules not compiled in this run but required are compiled
  from source first (no olean is trusted without its source being in the import closure and its
  SHA-256 recorded in `ANCHORS`).
- Each component module must compile with errors 0 and sorry-warnings 0; the master module with
  errors 0 and sorry-warnings 0.
- Exit 0 and the line `QW6_MASTER_CERT BUILD OK` only if every frozen check holds.

## 4. The audit, frozen

- `#print axioms TheoryOfGravity.certified` exactly `[propext, Classical.choice, Quot.sound]`.
- `#print axioms` for EVERY conjunct theorem (the 24 rows of §2) exactly the same set; a single
  `sorryAx`, `native_decide` or non-standard axiom is a FAIL.
- A source scan of every lane `.lean` (comment-stripped) finds no `sorry`, `admit`, `axiom`,
  `native_decide`, `implemented_by`, `unsafe`.
- The printed hypothesis list of `TheoryOfGravity.certified` is captured verbatim (`#check`), and
  the count of its explicit hypotheses is computed from the capture: the four groups (F), (N1),
  (N2), (N3) and nothing else. A hypothesis that is not one of these is a FAIL.
- The conjunct count is the §2 count (24 as frozen; a departure if the statement time forces a
  different self-contained representative, named).
- SHA-256 anchors of every imported record source before = after.
- No absolute repo path in any committed output; every path repo-relative.

## 5. Twins and controls, frozen

Twins must FAIL on content (nonzero exit, error inside the twin file, not an import error);
controls must COMPILE (exit 0, no error). One control per twin (the twin with its mutation undone).

- **T1 drop a conjunct.** The master conjunction with C22 removed, proved by the same component
  list: the conjunction cannot lose a member and stay the same type → content failure.
- **T2 swap a hypothesis.** `formB_flux_lower` with the inequality reversed, proved by
  `formB_flux_lower` → content failure.
- **T3 deduce kappa.** `kappa = 1/2` claimed from no hypothesis, proved by `rfl`/`norm_num` →
  content failure.
- **T4 fake the pending slice.** `MethodOfLines Qm Cm eta u1 u2` claimed for arbitrary data with
  no hypothesis, proved by `hC1Slice` in a context that does not have it → content failure.
- **T5 remove the clock obstruction.** A unit-rate regular clock claimed
  (`∀ U V, xiT kappa T U V = 1`), proved by `no_unit_rate_clock` → content failure.
- **T6 weaken a conjunct to `True`.** The conjunction with C1 replaced by `True`, proved by the
  real `existsUniqueMin_of_bounded` handed to `True` → content failure.
- **T7 drop `0 < Lam`.** `exists_two_roots` claimed without `0 < Lam`, proved by the theorem
  needing it → content failure.
- **T8 non-standard axiom.** A copy of the master theorem with one component replaced by an
  `axiom`; the audit twin asserts the axiom set is standard and must fail on `#print axioms`
  (a `#guard_msgs`-style failure or an explicit contradiction of the audit line).

## 6. Words

The lane's own word is one of `MASTER COMPOSED` / `MODULO <named component>` / `OPEN <exact
blocker>`, as defined in §0. Gate words (`PASSES` / `FAILS` / `NOT DECIDED` / `NO-GO`) are the
record's frozen words, copied, never issued here.

## 7. Deliverables

`FROZEN_CRITERIA.md` (this file, committed alone), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`MasterGravityCert.lean`, `build_qw6mc.py`, `qw6mc_build.out`, `qw6mc_axioms.out`,
`qw6mc_statements.out`, `qw6mc_hypotheses.out`, `qw6mc_anchors.out`, `qw6mc_twins.out`,
`QW6_MASTER_CERT_results.json`, `twins/` and `twins/controls/` (one file per twin and control).
`_scratch/` inside this folder is untracked and is not a deliverable.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
