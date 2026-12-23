# MBF8 matched-core check: RESULT

**L1 and L2 MET on both footings.** MBF8's solver, rerun with MBF7's 0.3 r_M held core, ends at the wide binary's
10 kAU within 0.02 of MBF7, with the same word, CIRCULAR-STRIPPED. The multi-stream gap between the circular lanes
(0.069 canonical, 0.062 alt) was the held core's radius, as `../RESULT_CIRCULAR.md` named it.

POST HOC. Contract: `FROZEN_LINES.md`, local 60c40a5cf5, committed alone before any script or number. This result moves
no word by itself.
- By Carl's decision of 2026-12-22 (`../CARLS_DECISION_2026-12-22_MATCHED_CORE_INFORMATION.md`) this run stays
  information and is not adopted as the multi-stream comparison. The frozen circular word stays NOT EVALUABLE.
- The single-stream item (MBF7 loses the wide binary's hold solve with the host stream) stays open either way.

Information only, for mu_K = 0. P9 is not evaluated. No gate word moves, and the hosted rows keep their static grading.
kappa = 1/2, 5.41 and L* are FITTED. The footings are never pooled.

## Runs

- **Code:** `run_matched_core.py` loads MBF8's own `mbf8.py` and `mbf8core.so` unchanged. It checks their sha256 sums,
  and those of `mbf8core.c`, against `FROZEN_LINES.md` before each run.
- **Specs:** each spec is MBF8's graded spec with only `core` changed, from 0.25 to 0.3 (and the tag). The script asserts
  that nothing else differs. They are in `specs/`.
- **Outputs** are in `out/`, written here and not in the lane's folder.
- **Runs:**
  - circular, multi-stream, base grid, 6.5 t_est, both footings (graded);
  - the plunge with the same core, stopped at the core floor as in MBF8 (information).
- Every run finished. None stalled, none had a step without a hold solution. Wall time 2,639 s (canonical circular) and
  3,153 s (alt circular), at a machine load of about 60.
- `compare_matched_core.py` writes `COMPARE.md` and `compare.json`. It uses MBF8's own settled and word rules, and
  MBF7's `F_TABLE.tsv` rows PHYS_ii.

## Numbers (`COMPARE.md`)

| footing | radius | MBF8, core 0.3 | its core's own share | MBF7 (core 0.3) | difference | MBF8, core 0.25 (graded) |
|---|---|---|---|---|---|---|
| canonical | 5 kAU | 0.3908 | 0.3908 | 0.4104 | -0.020 | 0.3014 |
| canonical | **10 kAU** | **0.2184** | 0.2184 | **0.2370** | **-0.019** | 0.1685 |
| canonical | 20 kAU | 0.2110 | 0.2110 | 0.2354 | -0.024 | 0.1627 |
| alt | 5 kAU | 0.3325 | 0.3325 | 0.3619 | -0.030 | 0.2562 |
| alt | **10 kAU** | **0.1813** | 0.1813 | **0.2019** | **-0.021** | 0.1397 |
| alt | 20 kAU | 0.1739 | 0.1739 | 0.1949 | -0.021 | 0.1340 |

- **L1 (graded):** 10 kAU within 0.05 of MBF7: MET on canonical (-0.019) and alt (-0.021). The radii given for
  information are all within 0.05 too.
- **L2 (graded):** the same word, CIRCULAR-STRIPPED in both codes, settled. MET on both footings.
- **The core floor:** at every radius MBF8 ends exactly at its own core's share, so all its mobile charge has left, as
  with the 0.25 r_M core. Moving the core from 0.25 to 0.3 r_M raises the end share at 10 kAU by 0.050 (canonical) and
  0.042 (alt).
- **r_s:** 1.48 times the core on both footings, below the frozen 2 core radii. So r_s is set by the core and is not
  compared, as the frozen circular addendum provides.
- **Circular minus plunge at the matched core:** 0.0000 / -0.0001 at 10 kAU at the end; at most 0.0040 / 0.0033 over the
  shared times (canonical / alt). The plunge is STRIPPED at the same floor.

## What the remaining 0.02 is (an estimate)

MBF5's stored static state for the wide binary gives two numbers. MBF7 copies MBF5's core.
- Its core holds 0.0831 M_b.
- Its static extra charge inside 10 kAU, read from the direction-averaged static pull as r^2 g - 1, is 0.370 M_b
  (canonical) and 0.448 M_b (alt). MBF8's own values are 0.364 and 0.440.

So MBF5/MBF7's core alone is about 0.225 (canonical) and 0.186 (alt) of the static charge at 10 kAU, against 0.218 and
0.181 for MBF8's core on its grid cells. Of the gap of 0.019 / 0.021:
- about 0.006 / 0.004 is the cores' own charge, a smooth sphere against a staircase of cells;
- about 0.012 / 0.016 is charge that MBF7 still holds outside its core. MBF5/MBF7's rigid core keeps charge on its
  surface, while MBF8 removes charge that enters a core cell.

This split assumes that the direction-averaged static pull gives the enclosed charge, and it uses MBF5's static state
for MBF7. It was not checked by a run.

## Not run

- The single-stream wide binary with the host stream at 0.3 r_M (the open single-stream item is MBF7's lost hold solve,
  not the core).
- A matched-core check of MBF8's plunge against the blind plunge MBF6 (0.2 r_M; charge entering is added to its core).
  MBF6 ends above its own core's share because its mobile charge was still leaving. So matching the radius alone would
  not settle that comparison.
