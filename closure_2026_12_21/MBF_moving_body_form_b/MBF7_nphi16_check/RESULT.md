# MBF7 nphi 16 check of the wide binary with the host stream: RESULT

**N1 MISSED on both footings.** At nphi 16 the wide binary loses the hold solve again, and sooner than at nphi 8:
- canonical at 0.792 t_M, against 0.858;
- alt at 0.830 t_M, against 0.900.

The frozen lines did not name this case: the loss comes more than 0.05 t_M EARLIER (0.066 and 0.070 t_M). Plainly
read, a finer azimuthal grid brings the loss forward, not back, so nothing here shows that the coarse azimuthal grid
caused it. N2 is not reached. The single-stream item of the circular word stays open, as in every outcome where N1 is
missed.

POST HOC. Contract: `FROZEN_LINES.md`, local 607c18586e, committed alone before any script or number. This result moves
no word by itself. The frozen circular word stays NOT EVALUABLE (`../RESULT_CIRCULAR.md`; Carl's decision of 2026-12-22
on the matched-core check).

Information only, for mu_K = 0. P9 is not evaluated. No gate word moves, and the hosted rows keep their static grading.
kappa = 1/2, 5.41 and L* are FITTED. The footings are never pooled.

## Runs

- **Code:** `run_nphi16.py` loads MBF7's own `mbf7_run.py` unchanged. It checks the sha256 sums of that file and
  `mbf7_core.py` against `FROZEN_LINES.md` before the run.
- **Arguments:** each run takes the stored arguments of MBF7's production run, with nphi 8 -> 16 and the wall cap
  5,400 -> 21,600 s. The script asserts that nothing else differs.
- **Outputs:** `runs/` here. Logs are kept locally and not committed (the repository ignores `*.log`).
- Both runs stopped on the lost hold solve, after 2,245 s (canonical) and 1,946 s (alt), using 1.4 GB each, well
  inside the wall cap.
- `compare_nphi16.py` writes `COMPARE.md` and `compare.json`. It uses MBF7's own word rule.

## Numbers (`COMPARE.md`)

| footing | nphi | hold solve lost at (t_M) | relative residual | largest monopole flux needed / host's flux (a0), at 0.338 r_M | f_EFE at the loss, 5 / 10 / 20 kAU |
|---|---|---|---|---|---|
| canonical | 16 | **0.792** | 4.50e-6 | 0.789 / 0.655 | 0.593 / 0.504 / 0.658 |
| canonical | 8 | 0.858 | 3.88e-6 | 0.778 / 0.655 | 0.570 / 0.483 / 0.642 |
| alt | 16 | **0.830** | 1.51e-6 | 0.813 / 0.611 | 0.614 / 0.529 / 0.670 |
| alt | 8 | 0.900 | 4.34e-6 | 0.798 / 0.611 | 0.582 / 0.498 / 0.646 |

- **Before the loss the two grids agree.** The largest abs(f(16) - f(8)) over the times both printed is:
  - canonical: 0.0013 / 0.0017 / 0.0018 at 5 / 10 / 20 kAU, up to 0.75 t_M;
  - alt: 0.0013 / 0.0018 / 0.0169, up to 0.80 t_M. The 0.0169 is at 20 kAU at 0.80 t_M, the last shared print, 0.03 t_M
    before the nphi 16 loss.
- **The same place fails on both grids.** The largest monopole flux sits at 0.338 r_M, the first shell outside the
  pass-through core at 0.3 r_M. The flux needed there plus the host's own is 1.44 a0 (canonical) and 1.42 a0 (alt) at
  nphi 16, against the hold equation's cap of a0. At nphi 8 it was 1.43 and 1.41. MBF5 named this as the cause of its
  reflecting-core losses (MBF5 RESULT section 4). At nphi 16 the flux needed is slightly larger, and the loss comes sooner.
- **The charge was still leaving at the loss:** f_EFE at 10 kAU is 0.504 (canonical) and 0.529 (alt), falling. By
  MBF7's own rule a run lost with f_EFE at or above 0.5 at a graded radius is NOT EVALUABLE.
- **MBF8's single-stream stream-on runs end at its core floor**, 0.168 (canonical) and 0.140 (alt) at 10 kAU. Its code
  steps through one lost hold solve by keeping the last fields. MBF7's does not. That difference, not the azimuthal grid,
  is where the two lanes part in this reading.

## What this leaves

- No azimuthal grid limit is in sight: a finer grid fails sooner, at the same shell, with a slightly larger flux needed.
  This is consistent with the reading that the exact law has no Xi there once the swept charge piles up outside the core.
  It does not prove it.
- **Not tested:**
  - the radial grid next to the core;
  - the core's radius and its pass-through rule, the shell that fails being the one beside it;
  - a stepping rule like MBF8's.
  Each could move the loss.
- The single-stream item stays open. Nothing here is adopted.
