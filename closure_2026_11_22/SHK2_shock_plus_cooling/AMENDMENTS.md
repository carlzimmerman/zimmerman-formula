# SHK2 AMENDMENTS (FROZEN_CRITERIA.md is never edited; sha256 in FROZEN_SHA256.txt)

## A1 (2026-11-22 ~20:32Z; POST HOC: written after the stage-s1 numbers were read; a reported diagnostic, it changes no frozen word)

**What was read.** As frozen, every cooled MAIN point with c_psi <= 3 has at least one run that stops before t0
(only c_psi 3 n 5 canonical 10.45 and the two c_psi 10 points finish), and every C0 run except c_psi 10 n 5 stops
(`run_s1.txt`). So those points are NOT EVALUABLE by the frozen rule. Two causes are seen in the stopped states
(`shk2_grade.out` stop rows; one look at the inner nodes of three stopped runs):
1. **Central cold collapse.** Zone 0 (the innermost Lagrangian zone, 0.19 M_b, lying on the softened central point)
   is heated at the start by the Noh wall at r = 0, which in SHK1 holds it up. With cooling it loses that heat and,
   when it has not switched (every C0 run; MAIN at c_psi 0.3 and canonical 10.45 at c_psi 1 n 3), it falls to
   r ~ 1e-7: dt underflow at t/t0 0.009-0.78, with E_rad 1.6e4-1.9e5 M_b v_f^2. That number is the unsoftened 1/r
   self-energy of one zone, a numerical singularity, not a physical budget. The frozen T_dyn makes it worse at the
   centre: Q(<r) contains the whole central point, so T_dyn -> 0 and t_cool -> 0 there at any c_psi.
2. **A cold held core pinned at s -> 1.** When zone 0 has switched, a cold held zone 0 sits where its node reaches the
   clip: r_0 = sqrt(dM_0/2) = 0.305 r_M (s_a -> 1) in all three runs looked at. A2's push-stiffness step
   0.2/omega_push then shrinks the step about 15-fold and the run reaches the 240 s cap at t/t0 0.08-0.95. The law
   itself holds only ~0.07 M_b inside 0.3 r_M, so a 0.19 M_b innermost zone is a central resolution limit of the
   equal-mass grid (SHK1 A3), exposed once its heat is removed.

**Diagnostic arm "core" (reported only).** Same as MAIN and C0, but zones whose centre lies inside b = 0.3 r_M (the
softening length of the baryons and of the central point) are not cooled (`SHK2_COOLRMIN=0.3`; default 0 leaves the
frozen code path unchanged; tag suffix `_core0.3`). This is an inner boundary condition set by hand. It leaves the
graded region [0.1, 1] R_k (R_k = 7.7-24 r_M) cooled. It is run, after a two-cell timing probe (`runs_probe/`), at
the points that stop as frozen (c_psi 0.3, 1, 3; n 3, 5), both footings, 9.4 and 10.45, with the frozen 240 s cap.
It is graded with the frozen cell rules in `shk2_grade_a1.out`. Its words are never the lane's words; RESULT.md
states the frozen word first.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.

## A2 (2026-11-22 ~20:43Z; POST HOC, reported only; written after the stage-s2 11.5 numbers were read)

At log M_b 11.5 (the cluster-like cell, reported only) the no-cooling C1 run on canonical reaches the 240 s cap at
t/t0 0.67 (alt finishes in 27 s), and every cooled MAIN run with c_psi <= 3 stops early (dt underflow at c_psi <= 1,
cap at c_psi 3), as at the graded masses. Added, reported only: (i) C1 canonical 11.5 re-run with a 900 s cap
(`runs_cap900/`); (ii) the A1 core arm at 11.5 for c_psi 0.3, 1, 3 and n 3, 5, both footings (240 s cap). Run order:
s3, then these, then A1's C0 core arm (n 3 only, to fit the wall budget). None of this changes a frozen word.

## A3 (2026-11-22 ~20:47Z; POST HOC, reported only; written after A1's first core numbers were read)

A1's core runs at c_psi 1-3 hold only 0.32-0.51 of the charge inside R_k (the per-element checkerboard of SHK1 A5
persists, and cooling drains the heat of waiting elements). To test whether cooling plus a more generous payment can
reach the f_held >= 0.794 line, SHK1's own pooled arm pp (A5 there: an element may draw the switch work from itself
and its two neighbours, energy still conserved per event) is run with cooling and A1's core, at (c_psi, n) = (1, 3),
(3, 5) and (10, 5), both footings, 9.4 and 10.45, cap 240 s, after A1's C0 arm. Graded with the frozen cell rules,
reported only (`shk2_grade_a3.out`); it changes no frozen word.

## Process note (2026-11-22 ~21:10Z)

The A1 option (`SHK2_COOLRMIN`, default 0) and the A1-A3 driver stages were added to `shk2_fluid.py` and
`shk2_runall.py` while stage s1 was running, by atomic file replacement. With the default the code path is unchanged:
every frozen run reproduces (KA-C1 exact against SHK1; the c_psi 1e6 continuity run equals no cooling). The probe
outputs (`runs_probe/`) are kept. Checkpoint files `runs/*_ckpt.npz` are the saved states of capped runs.
