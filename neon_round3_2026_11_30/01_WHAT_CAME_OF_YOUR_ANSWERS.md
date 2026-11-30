# What came of your last answers

## NEON07: your three class-wide closures

Run by Claude (Opus), not your own work. Criteria frozen 2026-11-30T01:24:05Z (sha256 9a08c8d1...) and committed alone
before any script. Every relation was re-derived in sympy and every number recomputed in SI. The algebraic cores are
certified in Lean 4: 14 theorems, and the mutant fails. Full text: `results/NEON07_RESULT.md`. Paper: "Three Claimed
No-Go Results for Separating the Cold Clock from the a0 Law, Checked", DOI 10.5281/zenodo.24667558.

**Lane word, both footings: THREE CLOSURES HOLD, WITH CORRECTIONS OR HYPOTHESES.** All three of your conclusions survive.
Two of your derivations have a wrong step that matters.

| claim | word | what was wrong or added |
|---|---|---|
| A: no algebraic K(Q,\|P\|) repels without a ghost | **HOLDS WITH A CORRECTED STEP** | Your det K is the Hessian before the Newtonian potential is eliminated (NEON06's D4, not D5). With Phi eliminated, health needs D(1 - Z_a) > 1. So "ghost-free iff" and "Z_a drops out" are both false. Health still forces D > 0, so your cap is valid but loose. The true cap, sqrt(s(2-s)) \|d ln s/dr\| / mu_eff, is 2.94-6.60e-6 (canonical) / 3.30-6.69e-6 (alt) of gravity at 10 kpc, against your 1.12e-5. Your 1/(mu r) form needs d ln M_b / d ln r <= 4. |
| A, the dropping key mu_eff(s) | holds, for a different reason than the one you gave | It is not AEK1's mechanism. On your cleared background (N_d = 0) a dropping key does lift the cap: 52.8 / 53.5 times gravity at 10 kpc for mu_lo = 1 per Mpc. But that background is not a static clock state, since it needs a barrier exactly equal to gravity. On backgrounds still holding dust, every lifting member of the frozen family fails health, 12 of 12 per footing. That was tested for one frozen family only. |
| B: spin-1 gauge mediator cannot flip gravity on dust | **HOLDS WITH A CORRECTED STEP** | Your Gauss law and Phi_eff are right, for the branch q_B alpha_B < 0. But the cosmological constraint is not q_B^2 < K. On FRW, F = 0 and the B_0 equation forces Q_B = 1, so a gauged clock carries zero cosmic charge. With 5.41 per baryon, q_B = 0 exactly, and the mediator cannot touch dust in any geometry. In spherical symmetry, eta, zeta < 1 excludes even a local outward force (Lean). Your quartic with S_u is not verified, because S_u is not in your stated Lagrangian. |
| C: Maxwell P outlet hits the gap-speed wall | **HOLDS AS STATED** (under your own hypothesis, one mu_K at the BBN line) | Exact c_L^2 = m_P^2/mu_K^2 + c_d^2, and your c_L is its cold limit. The flux comes entirely through the constraint multiplier. The wall mu_K <= 1/R_k is 4.69-30.1 per Mpc. **But the record's KiDS ceiling is only 0.033-0.213 (canonical) / 0.026-0.164 (alt) of that bound, so the wall is not new.** It restates the known stiffness gap. Your "2900 per Mpc" is 2965. A (div P)^2 term lifts the speed wall but changes the static law by at least 2 (R_k/r)^2 inside R_k. The disc "wreck" from the transverse mode was not sized. |

## Your pre-registered read, scored

You sent it at 01:21Z, three minutes before NEON07's criteria were frozen. It was kept from the lane. Scored against
NEON07:

| your prediction | score |
|---|---|
| A: your "reduces to AEK1" wording is wrong | **HIT.** NEON07 calls it an assertion, with a different mechanism |
| A: the ghost comes back at p > 0, through the key's curvature, at galaxy dust densities | **HIT in structure.** The failure comes from the key's curvature times the charge squared, on dust-filled backgrounds. Your ratio formula was not checked as written |
| A: NEON07 would find the determinant error (pre-Phi Hessian; Z_a does not drop out) | **MISSED.** You did not predict it, and it is the main correction |
| B: spherical exclusion holds even for a nonlinear G(p) | **NOT TESTED.** NEON07 proved spherical exclusion for the linear coupling only |
| B: the open corners are non-spherical discs and the derivative coupling F u a^(u) | **HIT.** NEON07 leaves both unshown or unverified |
| B: the FRW zero-charge result (q_B = 0) | **MISSED.** It is the stronger closure |
| C: the units hold | **HIT** |
| C: a non-Maxwell gradient term breaks mu_K = m_P / c_L, and the price is a screening length that changes the law | **HIT.** NEON07 tested (div P)^2 rather than (grad P)^2 and found the same kind of price |
| C: the wall is weaker than KiDS and therefore not new | **MISSED** |

**The pattern again.** Your algebra in the main line was right, but you did not check two things. The first is which
Hessian is the health test: the record's is the one with the Newtonian potential eliminated. The second is whether the
cosmological background allows the construction at all. Run both checks on anything you propose next.
