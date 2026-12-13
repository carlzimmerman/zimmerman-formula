# QW6_MASTER_CERT — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT`, qwen_4_push wave 2026-12-12, neon lane 20
part 1 (`QW6_LEAN_MASTER_CERT`). Criteria frozen and committed alone first
(`FROZEN_CRITERIA.md`, `8cf811aa84`), not edited after the run.

**Word: MASTER COMPOSED.** One theorem, `TheoryOfGravity.certified`, is the conjunction of the
record's existing certified component theorems (25 conjuncts, each cited by namespace and theorem
name and carrying its own explicit hypotheses), with the pending pieces as named hypotheses and the
fitted inputs as explicit parameters. It builds at exit 0 with 0 `sorry`, audits at exactly
`[propext, Classical.choice, Quot.sound]` (master and every conjunct), 8/8 twins fail on content,
8/8 controls compile.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.

---

## 1. The theorem and its printed hypothesis list

`TheoryOfGravity.certified` in `MasterGravityCert.lean`, namespace `TheoryOfGravity`
(the verbatim `#check` is `qw6mc_hypotheses.out`):

```
TheoryOfGravity.certified.{u, u_1, u_2} (Lam kappa share : ℝ) (hLam : 0 < Lam) (hkappa : kappa = 1 / 2)
  (hshare : share = 5.41) {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ} (hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2)
  (hSymmetriser : TheoryOfGravity.SymmetriserExists) (hStationary : TheoryOfGravity.StationaryMember Qm Cm eta u1 u2) :
  <the 25-member conjunction>
```

**The hypothesis list, exactly as printed.** The theorem has, and only has:

| group | binders | status |
|---|---|---|
| (F) fitted inputs | `(Lam kappa share : ℝ)` | parameters, never deduced |
| (F) fitted values | `(hLam : 0 < Lam)` `(hkappa : kappa = 1/2)` `(hshare : share = 5.41)` | premises |
| (N1) the pending C1 slice | `{Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ}` and `(hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2)` | named hypothesis |
| (N2) the symmetriser | `(hSymmetriser : TheoryOfGravity.SymmetriserExists)` | named hypothesis |
| (N3) the stationary member | `(hStationary : TheoryOfGravity.StationaryMember Qm Cm eta u1 u2)` | named hypothesis |

Count: **9 premises** = 3 fitted parameters + 6 assumed propositions
(`hLam`, `hkappa`, `hshare`, `hC1Slice`, `hSymmetriser`, `hStationary`); the five implicit data
binders `Qm Cm eta u1 u2` are the data the (N1)/(N3) premises range over. No other hypothesis is
taken. The parsed check in the build asserts exactly these six names and the three parameters.

**Which premises are consumed by which conjunct.**

| premise | consumed by | how |
|---|---|---|
| `Lam` | C11, C22 | substituted as the Λ of the two-root theorem and of `erad_closed` |
| `kappa` | C12 | substituted as the κ of `xiT` |
| `hLam : 0 < Lam` | C11 | closes the `0 < Lam` premise of `exists_two_roots` |
| `share` | none | printed; no frozen component reads the mass share |
| `hshare` | none | printed; the value is fitted, never deduced here |
| `hC1Slice` | C13 | handed to `shortTimeCoupledSolution_of_methodOfLines` |
| `hSymmetriser` | none | printed; the pending premise has no component theorem in the frozen list |
| `hStationary` | none | printed; the pending premise has no component theorem in the frozen list |

The three unconsumed premises are stated as such: the master theorem is a **conditional** whose
premises are printed, not a proof of them. Nothing is faked.

## 2. The conjuncts, one row each (all 25 verified in `qw6mc_axioms.out`)

| # | component | theorem | what the conjunct states |
|---|---|---|---|
| C1 | QW5_S2B_MULTID | `QW5.S2bMulti.existsUniqueMin_of_bounded` | unique minimiser on every bounded measurable Ω, d ≥ 2 (ball, cube, all bounded) |
| C2 | FormB (`S2b/FormB.lean`) | `Spine4.S2b.formB_flux_lower` | exact form-B flux lower bound, cubic near 0 |
| C3 | FormB | `Spine4.S2b.formB_bregman_lower` | Bregman lower bound with `‖q‖/2` |
| C4 | QW5_S2B_BUILD | `QW5.S2bBuild.poincareTest_iff_poincareCC` | the frozen F5 test form is the Poincaré completion |
| C5 | QW5_S2B_CLOSE | `QW5.S2bClose.wlsc` | weak lower semicontinuity |
| C6 | QW5_S2B_CLOSE | `QW5.S2bClose.poincareTest` | 1-D Poincaré inequality, exact constant `(b−a)²` |
| C7 | QW5_S2B_CLOSE | `QW5.S2bClose.strictConvexQ` | strict convexity of the energy |
| C8 | QW5_S2B_CLOSE | `QW5.S2bClose.midpointGap` | the midpoint gap |
| C9 | QW5_WSEQ | `QW5.Wseq.existsUniqueMin` | `ExistsUniqueMin` closed unconditionally on intervals |
| C10 | QW5_WSEQ | `QW5.Wseq.weakSeqCompact` | weak sequential compactness |
| C11 | QW5_B7_LAMBDA | `QW5B7L.exists_two_roots` | Λ > 0 has exactly two positive roots, `2M<r_h<3M<r_c<3/√Λ`, uniqueness |
| C12 | QW5_B7_LAMBDA | `QW5B7L.no_unit_rate_clock` | no clock has unit Kruskal rate, for every κ and every T |
| C13 | QW5_SHORTTIME | `QW5ShortTime.shortTimeCoupledSolution_of_methodOfLines` | the printed MethodOfLines bundle ⇒ `ShortTimeCoupledSolution` |
| C14 | QW5_CHAIN5 | `QW5Chain5.localMovingContinuation_of_coupledSolution` | the coupled solution ⇒ the refined moving continuation |
| C15 | QW5_CHAIN5 | `QW5Chain5.exists_moving_continuation` | the cubic witness continuation for every η, annulus, `B0 > 0` |
| C16 | QW5_CHAIN5 | `QW5Chain5.certificate_on_continuation` | `99/100 ≤ f τ` at every τ of the continuation |
| C17 | QW5_MOVING_BRIDGE / `astra_63_push` | `Astra63.Bridge.frozen` | the frozen H1–H6 bridge ⇒ `99/100 ≤ f` |
| C18 | QW5_MOVING_BRIDGE / `astra_63_push` | `Astra63.Unheld.snapshot` | the unheld snapshot ⇒ `99/100 ≤ f` |
| C19 | QW5_CERT_MOTION | `QW5CertMotion.surface_law_static` | the moving-surface law at V = 0 |
| C20 | QW5_CERT_MOTION | `QW5CertMotion.z_inequality_flux` | the flux form ⇒ `b²z + 2z/u² ≤ a` |
| C21 | QW5_HEALTH_SCREEN | `QW5HS.health_iff` | healthy domain `{0<α<2 ∧ (ε>0 ∨ ε<−2/3)}` |
| C22 | QW5_R5_SLIP | `QW5R5.erad_closed` | the `erad` identity at the master `Lam` |
| C23 | QW5_S14B_TRACE | `QW5.S14bT.frozen_identity_imp_inner_term_zero` | the O1 inner-face Neumann term vanishes |
| C24 | QW5_ELV1_FINISH | `QW5EF.T5_growth_bound_galaxy_discharged` | the galaxy growth bound (no growing mode) |
| C25 | QW5_P_ELIM | `QW5PE.forceLaw_of_elP` | the frozen implication gives the force law |

Each conjunct is the component theorem's own type verbatim, its hypotheses still explicit inside
the conjunct (universally quantified). The master theorem adds nothing to them.

## 3. Axiom status

`#print axioms` (`qw6mc_axioms.out`, 26 lines):

- `TheoryOfGravity.certified` — `[propext, Classical.choice, Quot.sound]`.
- All 25 conjunct theorems — `[propext, Classical.choice, Quot.sound]`, each on its own line.
- `quit` is not used; the audit module must exit 0 for the build to pass.

0 `sorry`: the master module compiles with `errors 0 sorry-warnings 0 warnings 0`; the
comment-stripped source scan of `MasterGravityCert.lean` finds 0 `sorry`/`admit`/`axiom`/
`native_decide`/`implemented_by`/`unsafe` code lines. No new axiom is introduced by the
composition: every conjunct is a theorem term, and the conjunction is `⟨_, _, …⟩`.

## 4. The build

- Lean `4.34.0-rc2` (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`), Mathlib
  `85e3a25e006c` (`lake-manifest.json`), built from source outside the repository; the record's
  `lean_2026/.lake/build` folder is OFF `LEAN_PATH`.
- Import closure of `MasterGravityCert.lean`: **149 modules** (the 14 component lanes plus every
  record module they reach: SOB1/DRV1/ELV1/BHS1/HIL1/FPC1/SRA1/TPS1/SLP1/S14b and the GCW1
  certificate chain). One Lean process at a time, `nice -n 10`, `LEAN_NUM_THREADS=2`.
- Olean provenance is recorded per module in `qw6mc_build.out`: **146 modules were copied** from a
  lane's own outside-repo build (a copy is used only when its olean mtime is not older than its
  source) and **3 were compiled from source in this run** (`QW5_Premises`, `QW5CertMotion`,
  `QW5_P_ELIM`); that is the lane-20 rule stated below. This is the lane-20 rule ("a single
  `LEAN_PATH` assembling their oleans from the lane builds; an absent olean is rebuilt first").
- `MasterGravityCert.lean` itself is compiled from source here: exit 0, 11.2 s, errors 0,
  sorry-warnings 0, warnings 0.
- Anchors: SHA-256 of all 149 sources before = after (unchanged).
- Peak child RSS 5.69 GiB (the HIL1/FPC1 chain is the peak).
- **Independent full-from-source check** (`qw6mc_fullsource.out`): the same closure was also
  recompiled with **every** module from its own source — 151 modules, every exit 0, total wall
  1525.8 s, one process at a time — and `MasterGravityCert.lean` compiled against that closure
  (exit 0, 21.9 s) with `#print axioms TheoryOfGravity.certified` still exactly
  `[propext, Classical.choice, Quot.sound]`. No olean was copied in that second run.

## 5. Twins and controls

`qw6mc_twins.out`: **8/8 twins fail on content, 8/8 controls compile.**

| twin | mutation | failure |
|---|---|---|
| T1 `drop_component` | the REAL master conjunction with C1 replaced by `True`, proved by `TheoryOfGravity.certified` | Type mismatch |
| T2 `swap_hypothesis` | `formB_flux_lower` with the inequality reversed | Type mismatch |
| T3 `deduce_kappa` | `κ = 1/2` claimed for an arbitrary real, proved by `rfl` | `rfl` fails |
| T4 `fake_slice` | `MethodOfLines` claimed for arbitrary data from a bundle given for one data set | Type mismatch |
| T5 `unit_rate_clock` | a unit-rate regular clock claimed, proved by its negation | Type mismatch |
| T6 `true_for_conjunct` | `True` handed in place of a conjunction member (`h.1`) | Type mismatch |
| T7 `drop_pos` | `exists_two_roots` claimed without `0 < Lam` | `linarith` cannot supply it |
| T8 `nonstandard_axiom` | an axiom-based theorem asserted to carry the standard axiom set | `#guard_msgs` mismatch |

Each control is the same file with its mutation undone and compiles (T1 control is the verbatim
master statement proved by the master theorem). T4 uses `example` rather than `theorem` because
`MethodOfLines` is a `Type`, not a `Prop`; the content test is the same.

## 6. What this does and does not claim

**It claims:** the record's certified component theorems compose into one conditional theorem whose
every premise is printed. It does not claim any of the premises: in particular
`hC1Slice` (the remaining C1 slice construction of `ShortTimeCoupledSolution`),
`hSymmetriser` (the symmetriser existence) and `hStationary` (the stationary member's data) are
named hypotheses, not theorems of this lane, and `Lam`, `kappa`, `share` are fitted parameters,
never deduced. `share` is consumed by no conjunct (no frozen component reads it); it is printed so
that the fitted input is not hidden.

**Scope carried from the components:** S2b is closed on bounded measurable domains (d = 1,2,3;
ball, cube, and every bounded measurable Ω of finite volume in d = 2,3); unbounded finite-volume Ω
is explicitly not claimed (the frozen Poincaré test is false there). The moving continuation is
the refined sign convention `−2 C_u/u` (THEORY.md M4 / the record's s-form H3), not the printed
`+2` variant. `Astra63.Bridge`/`Unheld` carry their own H1–H6 premises exactly as frozen. The
two-root theorem covers `Λ > 0` with `9 Λ M² < 1`; the Nariai boundary is a separate case. No
footing is pooled; no number of this lane is a footing value; no gate word moves.

**It does not claim:** that the pending premises hold; that `Lambda` is predicted; that `kappa` or
the share are derived; that the strong-force sector exists; that the 17-row ledger moves. Those are
the record's statements, and this lane copies none of them into a theorem.

## 7. Files

`FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `MasterGravityCert.lean`,
`build_qw6mc.py`, `qw6mc_build.out`, `qw6mc_axioms.out`, `qw6mc_statements.out`,
`qw6mc_hypotheses.out`, `qw6mc_anchors.out`, `qw6mc_twins.out`, `qw6mc_fullsource.out`,
`QW6_MASTER_CERT_results.json`, `twins/` (8) and `twins/controls/` (8). `_scratch/` is untracked.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
