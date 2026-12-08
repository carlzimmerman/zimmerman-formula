# SGS1 build: the script and its stage-1 controls (stage 2 NOT run)

Status: **READY.** K0, K1, K2, K3, K4 and KR pass in `sgs1_stage1.out`. MUTATE bites on both footings in
`sgs1_stage1_MUTATE.out`. No SPARC rms has been computed at any graded (n, T*) point. The only screened SPARC numbers
computed so far are K1 (S = 0), K2 and the dry run (both at the planted n = 0.5, T* = 1e-31), and the MUTATE pair, of
which only the difference was printed or stored. kappa = 1/2 and 5.41 FITTED. Changes no gate word. Adopts nothing.

## Files

- `sgs1.py`, with these modes:
  - `stage1`: K0-K4 and KR, writes `sgs1_stage1.out` / `.json`.
  - `stage1 --mutate`: writes `sgs1_stage1_MUTATE.out` / `.json`.
  - `stage2`: the graded run, writes `sgs1_stage2.out` / `.json`. It refuses to run unless `sgs1_stage1.json` has
    `ready: true` / `status: READY` and `sgs1_stage1_MUTATE.json` has `bites: true`.
  - `dry`: stage 2's code on the planted point only, writes `sgs1_dry.out` / `.json`.
- Run each mode as `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 python3 -I -B sgs1.py <mode>`.

## What PD1's P2 actually does (read from `pd1.py`, `FROZEN_CRITERIA.md`, `RESULT.md` and QX8's `qx8.py`)

- **Data.** QX8's `load_sparc()` reads all 175 `real_research/data/sparc_data/*_rotmod.dat` files and
  `SPARC_Lelli2016c.mrt`.
  - There is no quality-flag or inclination cut.
  - A point counts (`OK`) where g_bar > 0, g_obs > 0, g_bar is finite and V_obs > 0.
  - Weights are W = 1 / (max(eV, 1) / max(V_obs, 1))^2.
- **Mass-to-light.** Fitted per galaxy on a grid. Upsilon_disc runs 0.30-1.20 in steps of 0.01 (91 values), with the
  bulge at 1.4 Upsilon and the gas at 1.
  - Each galaxy takes the grid value that minimises its weighted mean squared log residual.
  - g_N = V_bar^2 / R, with V_bar^2 = sign(V_gas) V_gas^2 + Upsilon V_disc^2 + 1.4 Upsilon V_bul^2.
- **The predicted acceleration is not the bare law.** Per point and per Upsilon column, PD1 predicts
  log10 g = log10( glaw(g_N) + g_leftover ) + T_exact.
  - glaw(g_N) = g_N/2 + sqrt(g_N^2/4 + a0 g_N), i.e. g_N nu(g_N/a0) with nu = 1/2 + sqrt(1/4 + 1/y). K3 checks
    this to 2e-16.
  - T_exact = log10(g_AQUAL / (nu g_N)) is QX8's exact-field correction. It is read from QX8's
    `parts/{footing}/NNN.npz` at nodes 0.30-1.20 and interpolated in ln Upsilon.
  - g_leftover = G m_left(r) / r^2 is variant N's leftover share. It is non-zero only for the heaviest galaxies.
  - Outside R_trunc PD1 swaps glaw for g_N plus a truncated phantom. No SPARC galaxy is truncated inside its last
    point (0 %), so that branch is never used at a data point.
  - The share table is PD1's z = 0 table. It is recomputed here with PD1's code and matches `pd1.json`'s stored table
    exactly (deviation 0.0).
  - PD1's M_b per galaxy (`Mbs`) is max_R of V_bar^2 R / G at Upsilon 0.5 (bulge 0.7), floored at 1e3 Msun.
- **rms definition.** rms = sqrt( sum over galaxies of sum_i W_i r_i^2 / sum over galaxies of sum_i W_i ), with
  r = log10 g_obs - log10 g_pred, each galaxy at its own best Upsilon, pooled over the 175 galaxies.
  - The stored values are 0.05626696 (canonical) and 0.05583387 (alt), from `pd1.json`, i.e. 0.0563 / 0.0558.
- **PD1's own pass rule** (SS1 G5): rms <= L0 + 0.010, |mean| <= 0.05, and the same for the massive tail
  (Vflat >= 250).
  - L0 is the same grader with truncation off: 0.05605 / 0.05583.
  - So PD1's own line is 0.0660 on canonical and 0.0658 on alt (`pd1.out`).

## How the screen enters (the only change)

- The screen goes in through four textual substitutions in the text of PD1's `sparc` function, plus a rename to
  `sparc_S`. Each substitution is asserted to occur exactly once.
- The predicted acceleration becomes g = g_N + S (glaw(g_N) 10^T_exact - g_N) + g_leftover 10^T_exact.
  - S multiplies the law's whole extra field on the exact field, as instructed for the case where PD1 does not use
    the bare nu.
  - The leftover dust is Newtonian mass, not the law's field, so it stays unscreened, carrying PD1's own 10^T factor.
  - At S = 1 this is PD1 exactly. In K0 the reproduction differs from `pd1.json` by 0 and 2.8e-17, and PD1's
    unmodified `sparc`, exec'd beside it, agrees to the same precision.
- The other substitutions only expose the per-galaxy rows and let Upsilon be held fixed.
- S = 1 / (1 + (T / T*)^n), using four tide readings (SI units, s^-2, R in metres):
  - **T_A** = 2 |g_N| / R at each point and each Upsilon column, so the tide follows the Upsilon being evaluated.
  - **T_P** = 2 G M_b / R^3, with M_b = PD1's own `Mbs`. This is the grader's own mass, so the outermost-point
    fallback was not needed.
  - **T_x3** = 3 T_A.
  - **T_x10** = 10 T_A.
- **Primary reading (no refit):** each galaxy's Upsilon is held at its unscreened best-fit grid value.
  **Refit reading:** Upsilon is re-minimised per galaxy with the screen on. Both are computed for every point and every
  reading.

## Points (K4, printed before any SPARC number; from `tss1_grade.json`, SHA-256 0001a850e7cd24bd...)

- **Canonical, n = 0.5.**
  - 10 graded points, from the hard line 2.2443e-26 to the Cassini (Hees) edge 1.65215e-25. All 10 are window points:
    2.2443e-26, 2.3714e-26, 3.1623e-26, 3.6517e-26, 4.2170e-26, 5.6234e-26, 7.4989e-26, 1.0000e-25, 1.3335e-25,
    1.6522e-25 (edge).
  - In band: 1.0000e-25, 1.3335e-25, 1.6522e-25.
- **Alt, n = 0.5.**
  - 7 graded points, from 2.9817e-26 to the edge 1.20784e-25. All 7 are window points: 2.9817e-26, 3.1623e-26,
    4.2170e-26, 5.6234e-26, 7.4989e-26, 1.0000e-25, 1.2078e-25 (edge).
  - In band: every window point except 2.9817e-26.
- **Information rows.**
  - n = 1, every row of the map from 1e-26 to the n = 1 Cassini edge: 17 canonical, 15 alt.
  - n = 0.25 and n = 0.35 at the least-chi2 row:
    - canonical: 3.6517e-26 (chi2 2.825) and 5.6234e-26 (chi2 3.694);
    - alt: 1e-26 (3.217) and 1.7783e-26 (4.378).
    - These match TSS1's `least_chi2_any`.

## Controls (stage 1)

| control | value | line | result |
|---|---|---|---|
| pins | 14 files and 3 directory digests (175 rotmod files; 175 + 175 QX8 parts) match the SHA-256 values frozen in `sgs1.py` | exact | PASS |
| K0 canonical | S = 1 rms 0.05626696; PD1 text 0.0563 (\|d\| 3.3e-5); pd1.json \|d\| 0; PD1's own sparc \|d\| 0 | 1e-4 | PASS |
| K0 alt | 0.05583387; text 0.0558 (\|d\| 3.4e-5); pd1.json \|d\| 2.8e-17 | 1e-4 | PASS |
| K0 line | 0.0660 read from `pd1.out` [canonical] and from PD1's `RESULT.md` | = 0.0660 | PASS |
| K1 (S = 0) | canonical 0.3686 (refit 0.2499); alt 0.4008 (refit 0.2525) | must exceed 0.0660 | PASS |
| K2 (n 0.5, T* 1e-31, T_A) | canonical 0.1413 (refit 0.0914, mean S 0.379); alt 0.1471 (refit 0.0847, mean S 0.385) | must exceed 0.0660 | PASS |
| K3 nu | record, PD1's glaw / g_N and QX8's nu agree at y = 0.01, 0.1, 1, 10, 100 to 2.2e-16 | 1e-12 | PASS |
| K3 tide | UGC 4483 (fitted Upsilon 0.30): T_A 2.2e-30 to 2.4e-31 s^-2 at R = 0.08-1.21 kpc (0.30-4.5 r_M canonical); T_P 8.9e-28 to 2.6e-31; TSS1's T_line 2.2443e-26 (canonical) / 2.9817e-26 (alt) at 0.1 r_M; T_A / T_line 1e-4 to 8e-6 | printed | - |
| K4 | keys read, hard-line row and Cassini-edge row present, window non-empty, CQ1 T_line = hard line | - | PASS |
| MUTATE | T* / 1e4 at the least-chi2 window point: canonical (7.4989e-26) \|Delta rms\| 0.0091; alt (3.1623e-26) 0.0179 | >= 0.005 | BITES |
| KR | niceness 15, one thread, peak RSS 0.10 GB | < 3.5 GB | PASS |

**Compute.**

| run | wall time | peak RSS |
|---|---|---|
| stage1 | 6 s | 0.10 GB |
| stage1 --mutate | 6 s | 0.10 GB |
| dry | 7 s | 0.10 GB |

One SPARC evaluation takes under 0.1 s, so stage 2 should take well under a minute.

## Choices and ambiguities (the most literal reading was taken in each case)

1. **The line.** The criteria freeze 0.0660 on both footings. That is what is graded (rms <= 0.0660).
   - PD1's own alt line was 0.0658 (L0 + 0.010). It is printed as information.
   - PD1's other G5 conditions (|mean| <= 0.05 and the massive-tail rms) are not part of the frozen word. The mean and
     the massive rms are stored per point.
2. **The graded grader is PD1's P2 as stored**: truncation on, the leftover share and QX8's exact-field factor. S goes
   on the law's extra field on the exact field, glaw 10^T - g_N. The leftover dust (times 10^T) is not screened.
   - At S = 0 the prediction is g_N + the leftover dust, which is what K1 reads.
3. **Upsilon.** PD1 fits one Upsilon per galaxy. "Its unscreened fitted value" is read as each galaxy's own unscreened
   best grid value (primary). The refit reading re-minimises per galaxy.
4. **T_A** uses g_N at the Upsilon column being evaluated. In the primary reading that is the unscreened best fit.
5. **T_P** uses PD1's own `Mbs`. That mass is set at Upsilon 0.5 (bulge 0.7), not at the fitted Upsilon.
   - For UGC 4483 it is 5.03e7 Msun, against CQ1's 4.906e7.
6. **a0.** PD1's full-precision values are used: 9.360324825e-11 and 1.131203541e-10 m/s^2, which round to the
   criteria's 9.3603e-11 and 1.1312e-10. QX8's stored T_exact tables were built with the rounded values.
7. **Point selection.** Rows are read by key. T* comes from the key, never from the row's `T`. A row is graded if
   T* >= hard line x (1 - 1e-4) and T* <= the Cassini edge, inclusive. The edge row is tagged `cassini_edge`.
8. **ROBUST / FRAGILE** compares the word category: HOLDS AT EVERY / ON PART / FAILS AT EVERY.
   - Two ON PART words with different T* ranges both count as ON PART. Both ranges are printed.
   - The joined word is per footing, on T_A and the primary reading.
9. **Diagnostics.**
   - Mean S is the unweighted mean over every `OK` data point at each galaxy's primary Upsilon, on T_A.
   - "Ten smallest" means by PD1's `Mbs`: UGC04483, D564-8, UGCA281, UGC07577, NGC6789, CamB, UGC07232, UGCA444,
     UGC07866, UGC07559.
   - The largest per-galaxy change is the change in that galaxy's own weighted rms at fixed Upsilon, on T_A.
10. **The n = 1 information rows** are every row of TSS1's map in [1e-26, the n = 1 edge]. That includes TSS1's extra
    nodes (its SPARC floor, T_line and TWS1 T*) besides the 10^(k/8) grid.
11. **Stage 2's gate** also requires `sgs1_stage1_MUTATE.json` to say `bites: true`, because MUTATE is a control
    (criteria section 3: NOT EVALUABLE if any control fails).
12. **The `ext` reading (16 populations) is skipped.** TSS1's `ext` mode re-runs TWR1/CW1's wide-binary pipeline, which
    is not a small, safe call. Stage 2 records the skip.
13. **Not pinned.** PD1's prefix also loads X-COP, groups and KiDS data (via GB1's prefix), which P2 does not use. Those
    data files are not pinned. Every code file it execs or imports for P2 is pinned (pd1.py, qx8.py, aqual.py,
    ss1_core.py, gb1.py).
14. **Lean.** No Lean certificate was written here. Stage 2 emits a `lean_ints` block: per point and per reading, the
    primary and refit rms x 1e6, floored and ceiled, with the line 66000, plus the window and in-band flags.
15. **The dry run** grades only a planted point (n = 0.5, T* = 1e-31), flagged once as an in-band window point and once
    as an information row, to exercise the word, joined-word and Lean code. Its rms equals K2's.
