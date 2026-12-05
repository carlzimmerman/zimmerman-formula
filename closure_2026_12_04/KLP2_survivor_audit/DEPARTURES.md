# KLP2 departures (append-only)

## D1 -- the audit run split into two processes (tooling only; no rule, line, gate or word changed)

Numbers seen when this was written: the calibration and twin outputs (klp2_calibration.out, klp2_twins.out), the Lean run
(lean_run.txt), and the audit rows of S1_B1 (gates 1-4 on M and S) and of S1_B2 up to its gate 1.

The audit grades one kernel at G6 in 8-10 minutes (the record's 2D solver iterates to its cap on these kernels, see the
note below), so the six survivors in one process would take about two hours. After the Lean compile finished, a second
process was started for S3_B1 and S3_B2 alone (`klp2_audit.py S3_B1,S3_B2 S3`, written to klp2_audit_S3.json /
klp2_audit_S3.out); the first process was stopped when it reached S3_B1, after its S2_B2 checkpoint was written. The code
change adds only the optional key list and the output suffix. klp2_summary.py merges the two checkpoint files. The first
process's printed log is kept as klp2_audit.out (taken from its run log, the process having been stopped before its own
final write).

Note recorded with D1 (no rule changed): on the survivors' kernels the record's G6 solver does not reach its residual
tolerance 1e-10; the worst scaled residual per kernel is 3.5e-3 to 8.7e-3 on S1 (printed with every G6 row), and the
record's isolated check B3 reads 4.0e-2 on S1_B1's tabulated kernel (the record's line is 2e-3). The kernels' AQUAL form
has near-discontinuities in mu(x) where KLP1's optimum makes y nu flat. The frozen criteria give G6 a word only when
gates 1 and 2 pass; every G6 row on these kernels is information and is printed with its residual.
