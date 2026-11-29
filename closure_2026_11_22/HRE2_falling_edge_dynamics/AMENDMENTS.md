# HRE2 AMENDMENTS (FROZEN_CRITERIA.md unchanged; sha256 in FROZEN_SHA256.txt)

## A0 (code fix before any shell number)

hre2_derive.py, check push_continuum: sympy's limit returned nan (the domain of S_b/R^2 is not declared < 1). The check
now takes the derivative of R^2 w((S_b + h)/R^2) in h at h = 0, which is the same limit. No criterion changed.

## A1 (2026-11-23 ~04:18 UTC, POST HOC: written after the A0, A1 and A2 group outputs)

What the frozen outputs show: in every main (lambda = 1) and doubled (lambda = 2) cell the held charge reaches the
solvability edge (max s >= 0.999) and then sits against it; the step shrinks there and every run hits the frozen cap of
4,000,000 steps after t_c. The energy drift before the first clip is 1.7e-3 to 9.9e-3, over KA-E's frozen 1e-3 line, so
every A cell is NOT EVALUABLE (KA-E) as frozen. Those frozen words stand.

Changes, POST HOC, reported next to the frozen words and never in place of them:
1. Wall time. The remaining groups (B1, B0, A1N400, B1N400) run from the copy hre2_shells_pc.py with the step cap
   lowered to 1,000,000 (same physics; same ETA). Past the solvability edge no run can continue anyway (ACT2 C4: the
   constraint has no solution at s = 1), so the cap only shortens the part after the edge. A B run that is capped
   before its grading window is NOT EVALUABLE (step cap) as frozen; its POST HOC reading is COLLAPSES if the
   solvability edge was reached first.
2. KA-E verified as hard as the result: two A1 cells per footing (log M_b 9.4 and 11.5, k = 2) are re-run with
   ETA = 0.005 (4 times finer steps). If the drift before the clip falls roughly as the step and t_se moves by
   <= 10 %, the collapse is a property of the equations, not of the integrator; this is reported as POST HOC.
3. The edge-reaching time is reported from the step-level t_se (first max s >= 0.999), not only the 200-sample t_c.

## A2 (POST HOC, after the B1 / B0 / A1N400 outputs; diagnostic only, nothing graded from it)

B1 reached the solvability edge earlier than B0 (0.09-0.17 against 0.24-0.41 Gyr) while its layout was still near the
law. A diagnostic copy hre2_diag.py (prints where max s first reaches 0.999; output hre2_diag.out, one cell, canonical
k = 2 log M_b 10.45, groups B1 / B0 / A1, cap 200,000; its json outputs were deleted) shows that in every case the edge
is first reached in the inner core (r = 0.48-0.58 r_M, where the law with b = 0.3 Plummer baryons already has
s ~ 0.8) by a fast inward-moving held shell. In B1 that shell is the first injected one (label 200, v = -3.5 v_f): an
injected shell sits outside the fallen edge, is the outermost shell all the way across the gap, and gains
v ~ sqrt(2 R^2 w(s_X) gap/dq), which depends on the shell size. So B1's t_se is partly a discretisation of the supply;
the B1N400 run is the check. The edge speed itself does not depend on the shell size (KA-D peel_speed_indep_of_dq).
