# MSE1 AMENDMENTS

A0 (2026-11-24, after a one-cell smoke run of the code, before any graded run; no criterion changed). A smoke run of
groups T, M, KAS on the single cell canonical k 2 log M_b 11.5 (copy in a temporary sub-folder, deleted) showed that
the removal counters n_rem / n_miss included the warm-up phase. Fix: those counters are reset at t = 0. The smoke
numbers were seen (T: t_se 0.82 Gyr, edge at 1.75 R_k; M: t_se 0.26 Gyr; KAS static to 9e-13) and are disclosed here;
the graded runs are the full re-runs below, with the same physics code.

A1 (POST HOC, after the graded runs; no criterion changed, graded words stand as frozen). The diagnostic copy
mse1_diag.py (mse1_diag.out) shows that in arms M and T the solvability edge is first reached at r = 0.45-0.47 by a
CONVERTED shell (charge 0.006-0.03 M_b) that fell to the fixed central charge Q_c on its radial orbit, while the
original 200 held shells still had R_90 = 0.80-0.84 x_k (in KA0 and TG an original shell reaches it, with R_90 0.25-0.40
x_k). To see whether that single-element plunge decides the word, mse1_shells_ph.py re-runs M, T, TG with converted held
shells reflected at r = 0.5 (as streams are); graded with the same rules by mse1_grade_ph.py (mse1_grade_ph.out). Reported
as a POST HOC reading only.

A2 (POST HOC note on KA-E). The frozen line passes in every graded arm and known answer (max drift 8.4e-4, MF); it fails
only in one diagnostic TG cell (alt, log M_b 11.5, drift 1.03e-3), which is graded NOT EVALUABLE there. The KA-E flag
in mse1_grade.out reads False only because the grade script includes TG in the check.
