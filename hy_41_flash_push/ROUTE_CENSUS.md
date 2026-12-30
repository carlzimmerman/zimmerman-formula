# Route census — are these doors genuinely untried?

Full-repo census run 30 Dec 2026 across 28 `closure_2026_12_*` folders, `hy4_push/`,
`kappa_1000/`, `deepseek_push/`, `muse_glimmer_push/`, `STANDING.md`, `RETRACTIONS.md`,
`DOORS.md`, and our own `OPEN_DOORS.md`. Method: ripgrep on distinctive machinery and
route names, plus manual reading of every hit. **Information only; adopts nothing; moves no
gate word; κ = ½, 5.41 FITTED; footings never pooled.**

## Verdict per door

| door | distinctive machinery searched | prior hits in repo | untried? |
|---|---|---|---|
| D01 Reeb/Morse halo membership | `Reeb`, `Morse theory`, `index-1 saddle`, `saddle`, `Hessian.*eigen` in all Dec folders | **0 hits** in Dec lanes. `saddle` appears in Dec 5 shock-front/hydro pages (`SHK1`, `SHR1`, `BL2D3`) in a completely different sense (numerical flux limiter / shock capturing), not halo topology. | **YES — untried** |
| D02 Casimir / circulation label | `Casimir`, `circulation`, `leaf` | `Casimir` appears in `TKB1` (2D Casimir energy of a field on the screen, killed by ħ parity) and `X14B` (Clebsch clock, C10 FAIL). Neither is a collision-operator Casimir labelling halo membership. | **YES — untried** |
| D03 obstacle / free boundary | `Caffarelli`, `free boundary`, `obstacle problem`, `shell.*D0`, `D0.*shell` in all Dec folders | **0 executed hits.** `hy4_push/H051_MATH_TRANSPLANTS_100.md:17` **named** M003 "Caffarelli free-boundary" for the *older* G132 two-zone transition (`r < r_M`), and `H056_MASTER_DOORS.md:59` lists it as C6. It was never executed, and never applied to December's `D0` threshold. | **YES — untried as executed route; machinery named in H051 M003 for a different model** |
| D04 HFA1 + even clock | `sinh eta`, `e^eta`, `Lam^m`, `even clock`, `OWH13` in `HFA1/` | `HFA1` contains **0** mentions of `Lam^m`, `OWH13` or "even clock"; its price 3 says its candidate has no such cure. No Dec file combines `sinh eta` with the even clock. | **YES — untried** |
| D05 environmental pair term (p7↔p6) | `ENV2`, `neighbour.*response`, `pair.*convolution` | `ENV2` counted neighbours (81–85 of 100) and `ENV3` said the photometric lens list cannot decide between theories. EVP1 `RESULT.md:64` explicitly says *"No forecast here, for any theory, has neighbours in it"*. No neighbour convergence term was ever computed for p7. | **YES — untried** |
| D06 minimax / carry-forward EVP1 search | `minimax`, `carry.forward`, `Pareto` in EVP1 folders | 30 Dec audit found EVP1's restarted subset search discards saved solutions and uses a capped sum instead of the frozen page's worst excess. No carry-forward minimax search exists. | **YES — untried** |
| D07 quadrature domain / Schwarz function | `quadrature domain`, `Schwarz function`, `Monge-Ampere`, `Monge–Ampère` | `closure_2026_12_21/SYN_joins_and_outside_equations/SYN7_maths_materials/RESULT.md:62` tested Monge–Ampère **as a source of the law** (`det Hess = density` ⇒ `g ~ M^(1/3) r^0`, no 1/r → FAILS). Its `CANDIDATES.md:15` explicitly notes *"CFG375, CFG378 \| optimal transport and one Monge-Ampere step to SETTLE the cold component, not as a source of the law"* — **named, never run**. No `quadrature domain` or `Schwarz function` anywhere. | **YES — untried as executed route; Monge–Ampère/optimal transport for settling was flagged in SYN7** |
| D08 JKO / Wasserstein flow | `JKO`, `Wasserstein` in all Dec folders | **0 executed hits.** `hy4_push/H051_MATH_TRANSPLANTS_100.md:37` **named** M009 "Wasserstein / JKO gradient flow" for the older phantom/dust model, and `H056_MASTER_DOORS.md` lists it. Never executed, never on the December action. | **YES — untried as executed route; machinery named in H051 M009 for a different model** |
| D09 kinetic derivation of K, q, w_b | `900 km/s.*deriv`, `deriv.*900 km/s`, `w_b.*sqrt` | **0 hits.** `FTC2 §10` lists K=500, q=0.15, w_b=900 as "set by hand"; no derivation on record. | **YES — untried** |
| D10 dwarf supply geometric second trait | `compactness`, `tidal index`, `NGC 3741.*supply` | **0 hits.** Handoff Job 4 asks for one provisional rule and says mass and star share fail; no compactness/tidal-invariant rule was tried. | **YES — untried** |
| D12 fixed-M/L + unit audit | `per-SD`, `1.7597`, `low-SB` | `MGL6_p1_sparc_refit/RESULT.md` did the fixed-Υ χ² fit (+0.0873 ± 0.0380) and noted c_S drops 0.2310 → 0.1537. Our `door09_fixed_ml_control.py` adds the per-SD unit conversion and the low/high-SB split control (+0.4302 ± 0.1448 vs −0.0168 ± 0.0912), which were not on record. | **YES — split/unit control is new; fixed-Υ fit already done by MGL6** |

## Honest corrections to `OPEN_DOORS.md` and `DOOR_REGISTER.json`

1. **D03, D07, D08** must not be presented as mathematically virgin territory: Caffarelli free
   boundaries (H051 M003), Wasserstein/JKO (H051 M009), and Monge–Ampère/optimal transport
   for *settling* (SYN7 `CANDIDATES.md:15`) were **named** earlier. What is untried is
   **executing them on the December even-clock action** (and, for D07, the Schwarz-function /
   quadrature-domain question of the coincidence set's *shape*, which has no hit anywhere).
2. **D12's base result** (+0.0873 fixed-Υ slope) is MGL6's, not ours; our contribution is the
   per-SD unit audit and the low/high-SB split control.
3. Everything else (D01, D02, D04, D05, D06, D09, D10) has **zero** prior route hits under
   its distinctive machinery in the executed December record.

This census is appended to the folder rather than rewriting earlier files (append-only
discipline inside `hy_41_flash_push/` too). Wave-1 subagents were briefed with these caveats.
