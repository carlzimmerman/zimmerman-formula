# 09: NEXT LANE, before any other new lane: QW12_CURVATURE_A0 (2026-12-13)

The action monkeys produced the lab's first click under the full frozen rule. It must be tested by the record's own grader before anything else is built on it. Full background is in 08, section C.

## The object (exact; nothing may be tuned)

F(z, q) = F_B(z m) / m, with
- m(q) = exp(e^-q)
- F_B(z) = z - 2 sqrt z + 2 log(1 + sqrt z), so mu_B = sqrt z / (1 + sqrt z), which is form B
- z = |grad Phi|^2 / a0^2
- q = (r_ta / r)^3

The field law is x mu(x^2, q) = y with mu = dF/dz = mu_B(sqrt(z m)). Equivalently, a0 -> a0 exp(-e^-q / 2) locally. Galaxy interiors (q >> 1) are exactly form B.

## Frozen criteria (commit FROZEN_CRITERIA.md alone first)

1. **Grader.**
   - Use the record's own G11a and KiDS-ISO graders on QW11_MONKEY_REPIN's pinned rows: the projected lens ratio, NOT the monkey's local nu ratio.
   - Both footings separately. kappa = 1/2, 5.41 and L* FITTED as in the record.
2. **PASS (both footings, each):** chi2 on the record's G11a statistic is below the law's, and the record's G11a gate word moves from FAIL toward PASS by its own frozen line. Report the word the frozen line gives, not a softened one.
3. **SPARC guard:** chi2/n within 0.01 of the law on both footings. The law is untouched for q >> 1, so a bigger change means the q wiring is wrong; investigate before grading.
4. **No other gate gets worse beyond its own frozen tolerance:** G10a, G10c, G13a, G16, SLACS, X-COP, Lyman-alpha, BBN. List each.
5. **Twins, which must bite:**
   - m = exp(-e^-q), the sign flipped;
   - m = 1 + e^-q;
   - m = exp(e^-q / 2), the failing siblings;
   - m = 1, the law.
   
   Report all four with the same grader. If the siblings do as well as the click, the click is not distinctive; say so.
6. **Lean.** Prove for this F, Mathlib only, no sorry, standard axioms:
   - (a) HasDerivAt of F in z equals mu for z > 0, q > 0;
   - (b) mu > 0;
   - (c) mu + 2 z d(mu)/dz > 0;
   - (d) mu -> 1 as z -> infinity for each q > 0;
   - (e) the flipped-sign twin breaks (d) or (b) somewhere, or a stated reason why it does not.
   
   Template: action_runs/a1/lean_obligations/. Copy the statements; do not edit the run directory.
7. **Words:**
   - CONFIRMED: 2, 3 and 4 hold on both footings.
   - NOT CONFIRMED: 2 fails on either footing.
   - BROKE ANOTHER GATE: 4 fails.
   - The Lean part has its own word: PROVED / PARTIAL.

## Then (only if CONFIRMED)

**QW12_Q_IS_A_FIELD.**
- Write q as an invariant the action varies, for example local rest-mass density over rho_Lambda from the matter stress trace. q is currently fed in as a baryon background.
- Derive the extra source term in Lean and bound it, or include it and re-grade.
- Without this the object is an effective law with a Lagrangian wrapper, and no note may call it an action.

Termination line: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
