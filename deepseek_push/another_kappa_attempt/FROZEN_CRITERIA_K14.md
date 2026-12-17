# FROZEN CRITERIA — K14: derivation-logic closure, integrated TVP theorem, full integer-c Lean closure

Lane `deepseek_push/another_kappa_attempt`. Written 2026-12-17 before the K14 Lean edits,
script, note or committed numbers. K14 hardens the *logic* of the TVP completion and closes the
Lean certificate inventory; it adds no physics parameter and changes no frozen v3s gate word.

## Scope

1. Package the full conditional derivation as one Lean theorem with explicit hypotheses
   (TVP-1 + TVP-2 moment ratio, TVP-3 dictionary reading, TVP-T normalisation, standard
   Friedmann/de Sitter relation):
   $$a_0=\tfrac12\,c\sqrt{G\rho_\Lambda},\qquad \kappa=\tfrac12.$$
2. Extend `TemperatureKappa` from c=1,2 to the full exact integer-c sequence c=1..6
   (c=3 already certified in `FullJxKappa`; c=4,5,6 added here).
3. Produce an acyclic derivation-DAG manifest and an automated audit of every Lean capture
   (theorem names, counts, allowed axioms, absence of `sorryAx`), plus a wording audit of the
   conditional status.

## Criteria (PASS/FAIL fixed before the formal edits)

| id | criterion | PASS condition |
|---|---|---|
| L0 | TemperatureKappa closure | add c=4,5,6 definitions and theorems `temp_c4_sq`, `temp_c5_sq`, `temp_c6_sq`; `temp_c4_gt_half`, `temp_c5_gt_half`, `temp_c6_gt_half`; `temp_c4_ne_half`, `temp_c5_ne_half`, `temp_c6_ne_half`; squares $1377424/(1665075\pi)$, $318588352/(386869561\pi)$, $106750976/(130086675\pi)$; build exit 0; total TemperatureKappa 18 theorems; all clean axioms, `sorryAx` 0 |
| L1 | TVPCompletion library (10th) | new `TVPCompletion.lean` with `tvp_completion_landing` (explicit hFriedmann, hTVPT, hTVP3, hTVP1-moment ratio), `tvp_completion_kappa_half`, `tvp_completion_alpha`, `tvp_completion_alpha_half_iff`; build exit 0; axioms clean; 4 theorems; installed `[[lean_lib]]`; totals 59 theorems / 10 libraries |
| L2 | acyclic derivation DAG | manifest nodes: TVP-1 (postulate), TVP-2 maximum-entropy Gaussian (derived: K5 + Lean thermal/moment theorems), TVP-T (postulate), TVP-3 dictionary reading (K7 + Lean degree selection), standard GR Friedmann (assumption), moment ratio (Lean `gauss_*`), landing (Lean `tvp_completion_*`); edges acyclic; topological order computed; every node is either `postulate`, `standard-GR`, or has at least one Lean theorem/script evidence; every postulate is labeled postulate and not derived |
| L3 | Lean capture audit | parse all 10 `*_axioms.out`; exact theorem counts per library: AnotherKappa 12, AnotherKappaFollowup 2, ThermalKappa 8, ClosureKappa 3, DictionaryKappa 3, RobustKappa 3, TVPTKappa 3, FullJxKappa 3, TemperatureKappa 18, TVPCompletion 4 = 59; every theorem cited by the DAG exists in the corresponding capture; axioms only subset of `[propext, Classical.choice, Quot.sound]`; no `sorryAx` |
| L4 | wording / status audit | canonical files contain `TVP COMPLETION: κ = 1/2 DERIVED given TVP-1, TVP-T and TVP-3` (or the ASCII equivalent in owner decision) and `frozen v3s` `κ = 1/2 FITTED`; manifest has exactly the two postulates TVP-1 and TVP-T and one physical reading TVP-3; no node claims TVP-1 derived; gate board wording not moved |
| L5 | verdict | `LOGIC-CLOSED`: conditional derivation explicit and acyclic, all algebraic steps Lean-certified, two named postulates + one reading + standard GR Friedmann hypothesis, no gate word moves; frozen v3s unchanged |

## Declared mutation

`KAPPA14_MUTATE=1`: relabel TVP-1 in the manifest as `derived` with no evidence (a fake
derivation claim). Expected: L2 and L4 fail the postulate/reading audit as declared; exits 1.

## Scope and honesty

Lean certifies the algebraic chain and the exact rational moment identities, not the physical
measure that selects TVP-1 or the physical reading TVP-3; those remain named inputs. No continuum
variational theorem is newly formalised. Information only relative to frozen v3s; footings never
pooled.
