# HYF1 run notes (operational; not a result)

2026-11-21. Criteria `FROZEN_CRITERIA.md`, sha256 eb42065ebaffc36d1574fc96d2e7bc30bbd9265f043eea88aebd4e4d124d71f2, frozen
2026-11-21T20:18:11Z before any script. Scripts hashed in `SCRIPTS_SHA256.txt` (20:21:11Z) before any heavy part; the
grader `hyf1b_grade.py` is read-only and unchanged since.

- Known answers so far: `hyf1_ka_tables.out`: KA-JNC PASS (all 20 of JNC1's H items to the printed text; 1541 / 1690
  and 1594 / 1790); KA-H (a) to (f) PASS at all 12 forest redshifts on both footings (worst 4.4e-16).
- Grader dry runs (scratchpad only, not kept): with no parts it reads NO VERDICT (flux level not run); on XJ1's parts_b2
  relabelled (Ec2 -> H2, Ec3 -> H3 and Ec3) it reproduces XJ1's stored Ec2 / Ec3 D, SE, brackets and labels, KA-CTRL
  passes with relative deviation 0, and MUTATE correctly reads DOES NOT BITE (H3 identical to Ec3 there).
- Smoke test (one part, prim z 2.2 seed 0, both footings, into `smoke/`): 110 s wall (99 s part), peak RSS 9.38 GB
  (/usr/bin/time max resident 10.07 GB), physical footprint 0.33 GB. Its R and Ec3 flux equal XJ1's parts_b2 file to
  relative 0 on both footings (`logs/smoke_check.log`). H2 / H3 values were not looked at.
- Full run launched 15:23 EST: `nohup nice -n 19 bash run_b.sh a`, pid in `logs/run_b_a.pid`, log `logs/run_b_a.log`,
  parts in `parts_b/`, markers `run_b_a.done` and `run.done` on completion. 96 part processes (48 primary, 48 bracket).
- Resume if interrupted: `cd` here and rerun `nohup nice -n 19 bash run_b.sh a > logs/run_b_a_resume.log 2>&1 &`
  (finished parts are skipped; a stale claim file is taken over). Stop cleanly: `kill <python pid>` (SIGTERM, exits 75
  between parts) then kill the runner.
- Grade once `run.done` exists: `nice -n 19 python3 -I -B hyf1b_grade.py > logs/grade_b.log 2> logs/grade_b.err`
  (writes hyf1b_grade.json / .out and hyf1b_grade_MUTATE.json / .out).

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
