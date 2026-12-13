# FROZEN CRITERIA — QW5_S18_PHI

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_S18_PHI/`. Frozen before any script, number, Lean file or build
output exists in this folder. This file is committed ALONE. Read-only everywhere else.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.

## 0. What the record names as open

`qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/REPORT.md` §"What is OPEN, named", item 1, and
`DEPARTURES.md` D3, name exactly one missing step:

> the A7-`Phi` interchange port: `Phi_cont` needs `cont_Ldens` on the PG chart and `lip_bound` needs the
> carriers' uniform bounds there; the missing step is the formal bridge `A7.Phi = FEQ1.vj`-density
> (derivative-of-sum algebra for the varied jet).

and the wave-4 OPEN list names exactly "the A7-Phi interchange port (density bridge A7.Phi <-> FEQ1.vj plus
Phi_cont/lip_bound on the PG chart)". This lane discharges that step and nothing else.

## 1. The frozen question

On the enlarged Painlevé–Gullstrand chart `pgChart M Lam = D6 (SPINE4.S18.pgRadii M Lam)` (`r > 0`,
`wS M Lam r = 1 - fS M Lam r > 0`, `sin θ > 0`; the chart contains the horizon `f = 0` and the interior
`f < 0`), for the record's own matter density `BHS1.A6.Ldens` of action (A) at `P = 0`:

**Q.** Is A7's block (d) — the density `Phi(ε,x) = Ldens(Jp(ε,x))` of the varied hole, its continuity
`Phi_cont` in `x`, its Lipschitz bound `lip_bound` in `ε`, and the interchange
`d/dε ∫ Phi = ∫ d/dε Phi` — provable on the enlarged chart, and is A7's `Phi` the SAME density as FEQ1's
`Ldens` evaluated on the varied configuration jet `FEQ1.vj` at the PG chart?

Two sub-questions, both frozen:

1. **The bridge.** Is the map `A7.Phi ↔ FEQ1.vj` an exact identification (identity of the density functional
   on the identified jet), or an identification up to a density factor? If a factor appears, its value,
   constancy in `x` and positivity must be proved, and the outcome word must say so.
2. **The port.** Do `Phi_cont` and `lip_bound` transfer from A7's analytic class (`VarOK`, `ContDiff ℝ ⊤`,
   static chart `D6 (US M Lam)`) to the smooth class (`VarPG`, `ContDiff ℝ ∞`, enlarged chart), with the
   same hypothesis shapes, and does A7's `action_hasDeriv` follow?

## 2. Frozen targets (exact statements; names fixed)

Every statement is in namespace `QW5.S18Phi`, for `{s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}` as
appropriate, with `v := vS s M Lam`, `Gf := gi (vS s M Lam)`, `tau := Tc`, `lam := FEQ1.lam0`,
`hV : VarPG M Lam δ Kc` (`VarPG` from `QW4S18_Integrated`: metric variation an `HIL1.Variation`-shaped
smooth field, clock/P/lambda smooth `∞`, all supports in `Kc`, `Kc ⊆ pgChart M Lam`, `Kc` compact).

| # | name | frozen statement (up to binder order) |
|---|---|---|
| F1 | `Jp_eq_vj` | `x ∈ pgChart M Lam → Jp v δ (ε, x) = FEQ1.vj Gf Tc FEQ1.lam0 δ ε x` (all `ε : ℝ`) |
| F2 | `Phi_eq_vj` | `x ∈ pgChart M Lam → Phi mu gam K W F v δ (ε, x) = Ldens mu gam K W F (FEQ1.vj Gf Tc FEQ1.lam0 δ ε x)` (all `ε`, all `mu gam K : ℝ`, `W F : ℝ → ℝ`) |
| F3a | `densityFactor_pos` | `det4 G < 0 → 0 < Sg G` |
| F3b | `densityFactor_eq` | `Sg (Jp v δ (ε,x)).G = Sg (FEQ1.vj Gf Tc FEQ1.lam0 δ ε x).G` (constancy of the factor across the bridge: it is one and the same factor, not two) |
| F3c | `Sg_j0_pg` | `x ∈ pgChart M Lam → Sg (j0 v x).G = x 1 ^ 2 * Real.sin (x 2)` and that value is `> 0` |
| F4 | `Phi_cont_pg` | A7's `Phi_cont` with `VarOK → VarPG`, `D6 (US M Lam) → pgChart M Lam` |
| F5 | `lip_bound_pg` | A7's `lip_bound` with `VarOK → VarPG`, `D6 (US M Lam) → pgChart M Lam` |
| F6 | `action_hasDeriv_pg` | A7's `action_hasDeriv` (block (d), the interchange) with `VarOK → VarPG` |
| F7 | `dSm_eq_integral_Phi` | `(hW0 : W 0 = 0) → (hF0 : F 0 = 0) → FEQ1.dSm mu gam K W F Gf Tc FEQ1.lam0 δ ε = ∫ x, Phi mu gam K W F v δ (ε, x)` |
| F8 | `first_variation_value_bridge` | `∫ x, FEQ1.DmVal mu gam K W F dF0 Gf Tc FEQ1.lam0 δ x = ∫ x, Dfv mu gam K W F v δ x` (the two vocabularies' first-variation values are one number) |
| F9 | `stealth_action_stationary_pg` | A7's `stealth_action_stationary` with `VarOK → VarPG` and `HilbertIntegrated → HilbertIntegratedPG` (the wave-4 derived form) |
| F10 | `witness_varPG` | a NON-ZERO `VarPG` member exists at a point of the enlarged chart: `∃ δ Kc, VarPG 1 0 δ Kc ∧ δ.G 0 0 x ≠ 0` for `x ∈ pgChart 1 0` (witness for the hypothesis set; the class is not empty and not vacuous) |

Supporting lemmas needed by F1–F9 carry names of their own (`pd_add_of_diff`, `pd_const_mul_of_diff`,
`Jet.ext'`, `gi_contDiffOn_pg`, `vS_contDiffAt_pg`, `Jp_cont_pg`, `window_pg`, `carriers_cont_pg`,
`Dfv_off_pg` [reused from QW4S18], `Dfv_eq_pg`, `Dfv_cont_pg`, `Phi_hasDeriv_pg`, `Phi_off_pg`) and are
reported with the rest.

Frozen judgement on each target: PROVED / PROVED MODULO <named step> / OPEN (step) / STATEMENT FALSE.
Only a target whose Lean proof compiles in the run of record counts as PROVED.

## 3. Frozen outcome words (the only reads this lane may report)

- **PORT PROVED (scope)** — F1–F9 all PROVED on `pgChart M Lam`, with F1/F2/F3b an EXACT identification and
  the density factor proved equal on both sides, constant across the bridge and positive on the chart.
- **PROVED MODULO one lemma (exact)** — exactly one of F1–F9 remains unproved; the residual lemma is printed
  in full and named in REPORT.md.
- **OPEN** — more than one, or the bridge is not an identification; the failing targets are named.
- If the bridge needs a non-unit factor `ρ`, the word must read "identification up to the density factor ρ"
  and F3a/F3b/F3c are reported as ρ's positivity/constancy/value. No other word is allowed.

Nothing here is a gate word, adopts nothing, and changes no record claim.

## 4. Thresholds and build protocol (frozen)

- Lean 4.34.0-rc2; Mathlib pinned at `85e3a25e006c` (the record's `lake-manifest.json`); `LEAN_PATH` =
  empty output folder + Mathlib and its dependencies, with the record's own lake build folder
  (`fable_independent_2026/lean_2026/.lake/build`) REMOVED from the path; every module compiled from source,
  one Lean process at a time, into a folder OUTSIDE the repository, empty at the start.
- Every theorem under `QW5.S18Phi`: axiom set exactly `[propext, Classical.choice, Quot.sound]`;
  non-standard axioms 0; no `sorryAx`; zero `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/
  `implemented_by` code lines in the lane's modules.
- Twins: each twin must FAIL to compile, with a non-zero exit and an error located in the twin file itself
  (not an import or object-file error). Controls: each control must COMPILE (exit 0, no error). Every twin
  gets one control that is the twin with its mutation undone. A twin that compiles means these criteria are
  wrong: say so in DEPARTURES.md, do not weaken the twin.
- Anchors: SHA-256 of every record source in the import closure, and of the two read-only wave-4 lane
  modules imported (`QW4S18_Integrated.lean`, `QW4S18_MatterPG.lean`), unchanged before = after.
- Peak resident memory of the largest Lean process reported (from `/usr/bin/time -l`), and total wall time.
- The run ends `QW5_S18_PHI BUILD OK` only if all of the above hold.

## 5. First kill (frozen, before any proof)

The lane's own falsifier is the bridge itself:

**K1.** If F1/F2 cannot be proved as an identity but only up to a factor, the identification clause is
  reported as "up to the density factor ρ" with ρ's exact value, and no PROVED-identity word is used.
**K2.** If `lip_bound` needs the ε-window hypothesis weakened (a bound `|Phi| ≤ C` with no `|ε|` factor, or
  a bound on a restricted class), the port is reported as PROVED MODULO that weakening, named exactly.
**K3.** If the smooth class `VarPG` is empty of non-zero members at a chart point (F10 fails), every
  statement above is vacuous and the lane reports that instead of a port.

No numeric threshold exists in this lane (no measured quantity, no physical constant is used: every statement
is in the record's own units `K, mu, gam, Lam, M`). The twin/control table is the whole control report.

## 6. Twins (frozen list; each must FAIL on content)

- **T1 — wrong base jet in the bridge.** `Jp v δ (ε,x) = FEQ1.vj Gf (fun _ => 0) FEQ1.lam0 δ ε x`
  (the PG clock `Tc` replaced by the zero clock): false, and the proof by F1 must fail in the twin file.
- **T2 — density factor ≠ 1.** `Phi mu gam K W F v δ (ε,x) = 2 * Ldens mu gam K W F (FEQ1.vj Gf Tc
  FEQ1.lam0 δ ε x)`: false; the identification carries the factor exactly 1.
- **T3 — `lip_bound` without the ε-window.** `∃ C, ∀ x ∈ Kc, ∀ ε, |Phi ... (ε,x)| ≤ C` (no `|ε| < e`,
  no `|ε|` factor): false for the record's density (the W and F terms are bounded only linearly near 0).

Controls: `C1` = T1 with `Tc` restored (compiles, via F1); `C2` = T2 with the factor 1 restored
(compiles, via F2); `C3` = T3 with the frozen `lip_bound_pg` restored (compiles, via F5).

## 7. Deliverables

`FROZEN_CRITERIA.md` (this file, committed alone first), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`QW5S18PHI.lean` (the port), `build_s18_phi.py`, captured `.out` files, `QW5_S18_PHI_results.json`,
`twins/*.lean` and `twins/controls/*.lean`. Scratch stays in `_scratch/` and is not committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
