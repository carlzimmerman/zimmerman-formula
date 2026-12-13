# QW8_DR4_KERNEL — DEPARTURES

Lane `QW8_DR4_KERNEL`, qwen_4_push wave 2026-12-12. Every departure from `FROZEN_CRITERIA.md` with
its effect (or non-effect) on the numbers. **Adopts nothing; changes no gate word.**

---

**D1 — a frozen bar was stated absolutely for a quantity of order `1e3`; the correct reading is relative (C5; no target moved).**
`FROZEN_CRITERIA.md` §7 C5 froze "`y_newt_from_obs` **is** K-A0LINE (same function, `1e-15`)". Read
absolutely, the test fails: over `x in [1e-3, 1e3]` the two forms differ by `max |d| = 1.137e-13` — one
ulp of a value of order `1e3` (`y_newt_from_obs` computes `0.5*(-1+sqrt(1+4 y^2))`, the kernel form
`0.5*(sqrt(1+4 x^2)-1)`; `y**2` and `x*x` round differently in the last bit). The relative difference
is `1.137e-16`, i.e. the functions are identical. The control is scored **PASS on the relative reading**,
both numbers are printed in `qw8dk.out` §D, and no target, word or threshold changed. The operative
proof that the patch is faithful is C2 anyway: the A0LINE run reproduces the record's four fit numbers
**to 0.00e+00**.

**D2 — the criteria text lists the label's checks in a different order from the record's code (text only).**
`FROZEN_CRITERIA.md` §2 lists `SUB_NEWTON`, then `GUARD_ZONE`, then `UNDECIDED_GATE`.
`dr4_outcome_map.py` checks the **guard first**, then sub-Newton, then the gate. The lane implements
the code's order (it is the authoritative object). No cell is within `0.09` of either the guard `1.23`
or a sub-Newton edge, so no verdict depends on the ordering.

**D3 — C6 FAILED: the record's pipeline is NOT RNG-paired across kernels. This is a finding, and it is why the lane added an exact-pairing driver.**
`FROZEN_CRITERIA.md` §5 P3 asserted that "the RNG consumption of the pipeline is kernel-independent
(no kernel value reaches any RNG call — verified by C6)". **C6 refutes that.** With only `y_extN`
changed, every printed number *before* the catalog block is bit-identical for `A0LINE` (as it must be —
it is the record's own kernel) but **differs for `AQUAL` and `ROUTEA`**: e.g. the first gate recovery
prints `0.9850 +- 0.0137` under A0LINE and `0.9850 +- 0.0125` under AQUAL. A kernel value does reach
an RNG call, indirectly: the model's `vt < VTCAP` count per bin depends on `yE`, which changes the
*shape* of the bootstrap draw inside `bin_medians`. So the pipeline-per-kernel runs are deterministic
but **not paired**: their differences carry a model-MC/seed component on top of the kernel effect.
Consequences, all printed:
- the frozen primary table (§I) is still computed and still governs the word, as frozen;
- an **added control, §G2**, repeats the refit with one master population, one data bootstrap and one
  model finite-MC error (`sigma_m` held at its A0LINE value), so that **only the model's median curve
  changes with the kernel**. That table isolates the kernel-induced shift exactly; it is reported
  beside the primary one and is the number the lane stands on;
- the two tables agree on every label (`UNDECIDED` in all 6 cells each), so the word is unaffected.

**D4 — the anchor is two different objects, and both are printed; the record's is not a kernel-point value.**
`FROZEN_CRITERIA.md` §4 froze A1 = `gamma_v,K`, the derived-weight asymptote, as the like-for-like
anchor, with A2 = the Arm A band floor printed beside it. Numerically, in **K-ROUTEA**: A1
`1.153674` canonical / `1.190798` alt, A2 `1.1614` / `1.1917` — the band floor sits `+0.007726` /
`+0.000902` **above** the kernel's own point-field asymptote (Amendment 10 grades the floor as
"total-mass" and the top as "benchmark-corrected"). So the filed `+0.38 sigma_b` is not even the
K-ROUTEA like-for-like number: with A1 it is `+0.257`. The lane does not pick a winner: A2 reproduces
the filed cell (`+0.380` / `+0.598`), A1 gives the kernel-consistent cells, and the two are never
averaged.

**D5 — footings: two evaluation points, declared, never pooled.**
The **fit channel and the label** use the pipeline's own rounded constants, because those are the ones
that produced the filed numbers: `A0_CAN = 9.36e-11`, `A0_ALT = 1.13e-10`,
`GEXT_PHYS = 1.9*A0_CAN`, hence `x_e = 1.900000000` canonical and `1.573805309735` alt. The **anchor
control C3** uses `QW8_KERNEL_ATTR`'s precise footings (`1.9`, `1.572185421634484`), because those are
the numbers it committed. At the second point the alt anchors are larger by `1.4e-4` to `2.2e-4`
(K-A0LINE `1.119985` vs `1.119849`; K-AQUAL `1.212800` vs `1.212591`; K-ROUTEA `1.191018` vs
`1.190798`). No number is mixed between the two points and the footings are never pooled.

**D6 — a control was ADDED during implementation (bar printed; no target, word or threshold moved).**
`FROZEN_CRITERIA.md` §7 lists C1-C7. D3 forced an eighth element, `§G2` (the paired refit). It is a
**comparison control**, not a new criterion: its only pass condition is that its A0LINE cell lands
within the estimator's own seed scatter of the record's fit (it lands `1.1325` vs the record's
`1.1375`, i.e. `2.0e-3` per grid step, 2 steps — the same order as the two independent realizations
the record itself has on file, `1.1375` at `NM = 3e6` and `1.1400` at `NM = 1e6` in `dp3_sigma_sys.py`).
It changes no word and no threshold; it exists so the kernel-induced shift is not confounded with seed
noise.

**D7 — "PRX1 §4" is §2 in the committed file.**
The task names "PRX1 §4 (the D15 label map)". In `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`
the D15 label map is **§2 (G15)**, with §3 (G2) reading its word from D15's label; §4 is G6 (outer
globular clusters). The lane read §2 and §3. No claim is made about §4.

**D8 — `sigma_sys(b)` is held at its filed value in the primary label; its kernel dependence is information only.**
`sigma_sys(b)` is a data-side ladder object (`max(0.020, half the full spread of the rung set)`). The
primary label uses the filed `0.04124999999999912` / `0.02999999999999936`. §N re-derives it per kernel
by the D2/O12 recipe (two refittable rungs; the NSS-off entry held at the filed seed-mean `Delta_bar`,
`+0.0018` / `+0.0053`), and gets `0.03625 / 0.03875 / 0.03875` canonical and `0.0300 / 0.0300 / 0.0325`
alt (A0LINE / AQUAL / ROUTEA). The kernel-induced part is `<= 0.0025` — one grid step, the same size
as the model-MC jitter — and every resulting label is `UNDECIDED`. The 50-seed sweep itself is **not**
re-run; that is the named missing step of this channel, and it is why §N cannot govern the word.

**D9 — the estimator's own seed scatter is larger than the fit-channel kernel effect; stated with both.**
Two independent realizations of the *same* data fit already differ by 1-2 grid steps
(`1.1375 +- 0.0475` at `NM = 3e6` vs `1.1400 +- 0.0487` at `NM = 1e6`, canonical). The exact
kernel-induced shift measured in the paired driver is `+0.0000` (K-AQUAL canonical), `+0.0025`
(K-ROUTEA canonical), `-0.0025` (both, alt) — i.e. **at or below** that scatter, `<= 0.044 sigma_b`.
The lane therefore does not claim a sign for the fit channel; it claims only the bound.

**D10 — commit mechanism: private index, pathspec only, no shared-index write, no lock touched.**
`FROZEN_CRITERIA.md` was committed **alone** as `f673e46a75` with `GIT_INDEX_FILE` set to a private
index under the scratch directory: `git read-tree HEAD`, `git add -- <one pathspec>`, `git write-tree`,
`git commit-tree -p HEAD`, `git update-ref refs/heads/main <new> <old>` (with a bounded retry). The
shared `.git/index` was never written and no `index.lock` was created or deleted. `git show --stat`
confirms the criteria commit contains exactly one file (199 insertions). The result commit uses the
same mechanism. The checkout's shared index is stale from earlier sweeps (it records many record files
as deleted), so `git status --short <lane>/` may print committed lane files as `D`; the worktree file
and `HEAD:<path>` both hold them.

**D11 — the record's code was executed read-only; the full solve was not imported.**
`prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` was imported (import-safe; `main()` is guarded) and
its `main()` was called in four subprocesses (unmodified and three kernels). `dr4_outcome_map.py` was
**re-implemented verbatim in semantics**, not imported (it is a CLI scorer with a `__main__` path);
control C1 proves the re-implementation reproduces its committed JSON to `0.00e+00` on every float and
exactly on every word. `aqual_efe_full_solve_2026.py` was **not** imported (it runs a full solve at
import); it was read for the Route A kernel (`x = y*nu(y)`) and the tensor formula
(`B_par = nu`, `B_perp = nu/sqrt(1+L0)`). No record file was written.

**D12 — environment and cost.**
`/usr/bin/python3` 3.13.9 (Anaconda), numpy 1.26.4. One `derive` process, wall `499.2 s` (`real`;
`user 360.0 s`, `sys 64.7 s`), which includes four full pipeline runs (`~65-85 s` each), the paired
driver (one `3,000,000`-pair master, six median grids) and the §N ladder refits (one `1,000,000`-pair
master, eighteen fits). Peak resident memory was not measured (not a Lean lane); the largest object is
the `1,431,972`-pair master population (about ten `float64` arrays of that length, `~115 MB`).

**D13 — precision and rounding.**
Kernel quantities are printed at `9` decimals in `qw8dk.out` §A and at `6` in the label tables. The
survival rule of §5 P8 uses the record's own 2-decimal precision (`+0.38` / `+2.19`), as frozen. No
cell sits near a 3-sigma edge in a way rounding could decide: the nearest edge is the alt
screened-excluded line, `0.0141` in `gamma` (`0.246 sigma_b`) away — far outside any rounding.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
