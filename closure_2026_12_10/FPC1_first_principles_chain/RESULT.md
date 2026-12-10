# FPC1 RESULT

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED on the gate card. Footings never pooled. Criteria: FROZEN_CRITERIA.md
(committed alone first). Readable chain: CHAIN.md.

## Words

| target | word | theorems |
|---|---|---|
| T1 law from the cap principle | PROVED | `T1_cap_iff_law`, `T1_cap_below` (strict), `T1_cap_product`, `T1_cap_nu` (DRV1 nuB) |
| T2 response forced | PROVED | `T2_mu_forced`; converse `muB_cap` |
| T3 Lagrangian forced | PROVED | `T3_F_forced`, `T3_F_forced_by_cap`; `F_zero`, `F_continuous`, `F_hasDeriv_muB` |
| T4 kappa = 1/2 from the vacuum postulate, and converse | PROVED | `T4_kappa_half`, `T4_converse`, `T4_iff` |
| T5 FirstPrinciples -> DRV1.FormB, a0_eq | PROVED | `FirstPrinciples.toFormB`, `FirstPrinciples.a0_eq`, `mu_forced`, `F_forced`, `rhoFoot_pos` |
| T6 the chain | PROVED (items listed in CHAIN.md link 8; lensing, P13, P15, P16 not included, see DEPARTURES D4) | `T6_chain`, `CapSphere.toStatic`, `ofStatic`, `T6_consistent` |
| T7 independence | PROVED | `T7a_kappa_free`, `T7b_X_Lstar_free` |

## Counts and axioms

`FPC1.lean` compiles standalone (exit 0, `lake env lean`, LEAN_NUM_THREADS=2, imports `DRV1.Spine`, `DRV1.Rules`
and nothing else). 22 theorems + 3 definitions carrying proofs = 25 `#print axioms` lines, every one
[propext, Classical.choice, Quot.sound]; 0 sorryAx (`fpc1_axioms.out`). No `sorry`, `axiom` or `native_decide`.

## MUTATE

Three false twins, each in its own file under `mutate/`, compiled separately, each with the true theorem's proof
script unchanged (`fpc1_mutate.out`):
- M1 (cap 1/g_d = 1/g + 2/a0 gives the same law): FAILS (exit 1; the residual goal differs by the factor 2).
- M2 (full-sky 4 pi G rho L = c^2/L gives kappa = 1/2): FAILS (exit 1; linarith cannot close (qL)^2 = c^2).
- M3 (F_q(0) = 1 equals F): FAILS (exit 1; residual goal 1 = 0).
3/3 fail as they must.

## Reading

The law's form, mu, F and kappa = 1/2 are theorems of the listed principles; kappa = 1/2 is a consequence of the
vacuum postulate, which is exactly equivalent to it (T4_iff, T7a). The cap principle is likewise one iff away from
the law (T1). X and L* are data (T7b). Nothing here changes a gate word or a FITTED label.

## Departures

See DEPARTURES.md (D1-D5; none weakens a target).
