# QW5_LENS_Q2 · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_LENS_Q2/`. Frozen criteria: `FROZEN_CRITERIA.md`, commit
`f1bcbd0329` (committed alone, before any script, number or `.out` existed in the folder). Branch main;
pathspec commits only. Runs of record: `scripts/qw5lq_lens.py` → `QW5LQ_LENS.out`;
`scripts/qw5lq_twins.py` → `QW5LQ_TWINS.out`; `scripts/qw5lq_merge.py` → `QW5LQ_MERGE.out` and
`QW5_LENS_Q2_results.json`. Record inputs pinned in `SOURCES.md`; departures D1-D8 in `DEPARTURES.md`.

Information only: this lane adopts nothing, changes no gate word, edits no record file. kappa = 1/2, the
share 5.41 and L* stay FITTED. Footings never pooled: canonical `a0 = 9.3603e-11`, alt
`a1 = 1.1312e-10 m/s^2`, every table per footing. No network; no fabricated number; every value below is
printed by the committed scripts.

## 1 · The word

**PREDICTION COMPUTED + COMPARISON.** The F2K34 `q2 = -0.02` member of `QW5_Q2NEG` (`2b36579c6f`) was
taken to the frozen estimator of `QW5_MEMBER_VS_LENS` (`19349cbf6b`) — the same projection, ESD,
same-Lambda background and point-baryon dark fraction — with no fitted parameter. All six controls pass
(A0 reconstruction, A1 charge identity, A2 same-Lambda background, A3 projection vs SRH1R, A4 data read,
B baseline reproduction); 4/4 twins are caught; 5/5 controls pass. The comparisons:

- **SLACS: FAIL in all twelve cells** (six cells x two IMFs). The member's `f_DM(<R_E)` is
  **1.32%** canonical `c` / **1.39%** alt `c` with Chabrier stellar masses (16-84: 0.86-2.06% /
  0.90-2.18%) against the frozen data's **60.5%**; **0.74%** / **0.78%** with Salpeter against
  **31.0%**. Across the six cells the range is 1.246-1.439% (Chabrier) and 0.697-0.805% (Salpeter).
  `f/obs` = 0.0206-0.0260; the frozen rule (FAIL iff `f_pred < f_obs/10`) fires by 3.8-4.9x below its
  own threshold.
- **X-COP R500: GAP in all six cells.** The ported member's median `R_member` = **3.2884** (canonical
  `c`) / **3.1288** (alt `c`) against the frozen `R` = 1.6448 / 1.5153 — still short of the data by
  **2.00x / 2.06x**. The most favourable member this construction admits gives `R_member >= 1.4845`
  canonical / 1.3641 alt, i.e. at most 67% / 73% of the observed mass (27-33% short). The baseline
  `q2 = 0` member was 3.8276 / 3.7502 (2.33x / 2.47x short), so the `q2 < 0` charge improves X-COP by
  0.54-0.62 in `R_member` but cannot close it.
- **The lift toward SLACS: real, small, and insufficient.** Relative to the frozen `q2 = 0` member the
  `q2 = -0.02` charge raises `f_DM(<R_E)` by **+0.2218 percentage points** (canonical `c`, Chabrier;
  +20.2% relative; gap closed **0.373%** of the 59.4-point gap) and **+0.1138 points** (canonical `c`,
  Salpeter; +18.2%; gap closed 0.375%). Across the six cells the lift is **+0.0895 .. +0.2757 points**
  (+14.7% .. +23.7%), gap closed 0.295% .. 0.465%. It is positive in every cell and every IMF — the
  frozen P6 verdict is **NOT DISSOLVED - LIFTED**, not UNMOVED and not WORSE.
- **The central mass is still negligible by the same frozen threshold.** `f_pred/(f_obs/10)` =
  **0.218** (canonical `c`, Chabrier) and 0.238 (Salpeter), against 0.181 / 0.202 for the `q2 = 0`
  member: the margin to the FAIL threshold improves by ~20%, but every cell still sits below `f_obs/10`
  (the data sit **38.5-48.6x** above the member). The central charge is not zero — it is NEGATIVE at
  the origin (`Q_u(0+) = -4.000e-02`) — but the projected dark mass inside `R_E` remains a ~1.3% effect
  against a 60.5% datum.
- **The deeper `q2 = -0.05` row is WORSE, not better.** It fails only the frozen Z1a four-term-fit clause
  (`1.26e-9 .. 1.68e-9` against `1e-9`, the documented `QW5_Q2NEG` D2 estimator bias), and at `R_E` it
  DECREASES the dark fraction relative to the witness (canonical `c`, Chabrier **0.010214** vs
  **0.013182**, -0.002968; Salpeter 0.005476 vs 0.007387). The lift is non-monotone in `|q2|`; the
  frozen witness depth `q2 = -0.02` is the family's favourable point, not a monotone trend.

**The one-line answer to the lane's question: yes, the `q2 < 0` central charge moves `f_DM(<R_E)` toward
60.5% — by +0.22 points (1.10% -> 1.32%, canonical Chabrier), closing 0.37% of the gap — but the central
mass is still negligible by the same frozen rule: the member is 45.9x below the data (was 55.2x), so the
SLACS central-mass dilemma is NOT dissolved. It is quantified.**

## 2 · What was computed

The member is `QW5_Q2NEG`'s F2K34 witness, re-constructed in this lane by the committed read-only
construction: a quintic B-spline carrier `C_in` on `[0, u_m]`, `u_m = 0.20 x_ta`, 28 interior knots,
clamped ends, the unique minimiser of `E[C] = int (C_uu)^2 du` subject to (K1)-(K5), target
`q2 = -2.000e-02` (`Q_u(0+) = -4.000e-02`), joined with `C`, `C'`, `C''` continuous to the record's
`F[C,Q]` stationary annulus on `[u_m, 3.5 x_ta]`, record charge `Q_rec` preserved at `0.12` and
`0.20 x_ta`, `mu = 198/Mpc` (MKV1), six cells (c/m/p x canonical/alt), both footings separate. The
lensing mass is `T = 1 + Q` (never `1 + C`); the baryon is a point mass `M_b`.

The estimator is the frozen one, imported from `QW5_MEMBER_VS_LENS`'s committed module so it is the same
object the `q2 = 0` member was taken to:

    rho_member = M_b Q_u/(4 pi u^2 r_M^3)
    Sigma_dark(R) = 2 Int_R^inf rho r dr/sqrt(r^2-R^2)
    Sigma_bar(<R) = [M_b + M_2D,dark(<R)]/(pi R^2)
    DeltaSigma = Sigma_bar - Sigma_dark ;  kappa = 4 pi G D_eff Sigma_dark/c^2
    f_DM(<R) = 1 - 1/B = M_2D,dark/(M_b + M_2D,dark)

with the same-Lambda background `kappa_bg = -Lambda_nd D_eff L/6` (`-2.3215000734e-02` canonical /
`-3.3905328634e-02` alt) subtracted through `kappa_exc = kappa_lens,tot - kappa_bg = kappa_member`; the
member's column is the excess column (the scalar's stress-energy), the `Lambda` background is the
separate same-Lambda solution, and the uniform `rho_Lambda L` column contributes exactly zero to
`DeltaSigma` (A2). Geometry `z_l = 0.3`, `z_s = 1.0`, `D_eff = 0.787842292265392 Gpc`,
`L = 3.405702283363153 Gpc`. The baseline is the committed `q2 = 0` member of `QW5_INNER_MATCH`
(`0ee9ada7cc`) read by `QW5_MEMBER_VS_LENS`'s `member_stored`; control B reproduces its stored medians
to 5.8e-10 absolute (SLACS) and 0.0 (X-COP), so the lift is apples-to-apples.

## 3 · SLACS: the member's `f_DM(<R_E)`, the data, the words

The frozen data are the 70 Auger+2009 lenses (sha256 checked, A4), `f_DM,obs = 1 - f_*` with Auger's
`F_c` / `F_s`: medians **60.5%** Chabrier / **31.0%** Salpeter. Per lens the member is evaluated at its
own `u_E = R_E/r_M(M_b, IMF)` (median `u_E` = 0.2043 canonical Chabrier, 0.1539 Salpeter; 0.2246 /
0.1692 alt) with that lens's own stellar mass; prediction and data use the same IMF (T3).

| cell | IMF | f_member | 16-84 | q2=0 baseline | record (same est.) | SLX1 | data | gap [pts] | f/obs | word |
|---|---|---|---|---|---|---|---|---|---|---|
| c\|canonical | Chabrier | **0.013182** | 0.008601-0.020606 | 0.010964 | 0.102734 | 0.252278 | 0.605 | -59.18 | 0.0218 | **FAIL** |
| c\|canonical | Salpeter | **0.007387** | 0.004771-0.011636 | 0.006249 | 0.067059 | 0.177346 | 0.310 | -30.26 | 0.0238 | **FAIL** |
| m\|canonical | Chabrier | 0.013865 | 0.009055-0.021649 | 0.011248 | 0.102734 | 0.252278 | 0.605 | -59.11 | 0.0229 | **FAIL** |
| m\|canonical | Salpeter | 0.007779 | 0.005029-0.012243 | 0.006411 | 0.067059 | 0.177346 | 0.310 | -30.22 | 0.0251 | **FAIL** |
| p\|canonical | Chabrier | 0.012462 | 0.008122-0.019504 | 0.010665 | 0.102734 | 0.252278 | 0.605 | -59.25 | 0.0206 | **FAIL** |
| p\|canonical | Salpeter | 0.006973 | 0.004499-0.010997 | 0.006078 | 0.067059 | 0.177346 | 0.310 | -30.30 | 0.0225 | **FAIL** |
| c\|alt | Chabrier | **0.013892** | 0.009048-0.021751 | 0.011424 | 0.117701 | 0.279842 | 0.605 | -59.11 | 0.0230 | **FAIL** |
| c\|alt | Salpeter | **0.007766** | 0.005006-0.012257 | 0.006512 | 0.077554 | 0.199928 | 0.310 | -30.22 | 0.0251 | **FAIL** |
| m\|alt | Chabrier | 0.014386 | 0.009377-0.022505 | 0.011629 | 0.117701 | 0.279842 | 0.605 | -59.06 | 0.0238 | **FAIL** |
| m\|alt | Salpeter | 0.008050 | 0.005193-0.012696 | 0.006630 | 0.077554 | 0.199928 | 0.310 | -30.19 | 0.0260 | **FAIL** |
| p\|alt | Chabrier | 0.013407 | 0.008725-0.021009 | 0.011223 | 0.117701 | 0.279842 | 0.605 | -59.16 | 0.0222 | **FAIL** |
| p\|alt | Salpeter | 0.007487 | 0.004823-0.011826 | 0.006397 | 0.077554 | 0.199928 | 0.310 | -30.25 | 0.0242 | **FAIL** |

Measured value and threshold separately: `|f_pred - f_obs|` = 0.5918 .. 0.5925 (Chabrier) and
0.3019 .. 0.3030 (Salpeter) against the MATCH threshold 0.05; `f_pred/(f_obs/10)` = 0.206 .. 0.238
(Chabrier) and 0.225 .. 0.260 (Salpeter) against the FAIL threshold 1. Every row is FAIL: the member's
dark mass inside the SLACS Einstein radius is 1.3% (Chabrier) / 0.7-0.8% (Salpeter), while the data
require 60.5% / 31.0%.

The "record (same est.)" column is the record's own inner law `Mph` through the SAME point-baryon
estimator (10.27% canonical / 11.77% alt Chabrier; 6.71% / 7.76% Salpeter); the member is 7.8-10.0x
below it (the `q2 = 0` member was 9.4-11.9x below). The SLX1 column is the record's registered
de Vaucouleurs-star prediction; the member is 18-25x below it. Both readings are printed rather than
hidden (the estimator systematic is inherited from `QW5_MEMBER_VS_LENS` D4 and no word depends on it).

## 4 · The lift toward 60.5%: by how much, and is the central mass still negligible?

P3, the paired comparison against the frozen `q2 = 0` member (positive = toward the data):

| cell | IMF | f(q2=-0.02) | f(q2=0) | Delta f [points] | ratio | gap closed |
|---|---|---|---|---|---|---|
| c\|canonical | Chabrier | 0.013182 | 0.010964 | **+0.2218** | 1.2023 | **0.373%** |
| c\|canonical | Salpeter | 0.007387 | 0.006249 | **+0.1138** | 1.1821 | 0.375% |
| m\|canonical | Chabrier | 0.013865 | 0.011248 | +0.2618 | 1.2327 | 0.441% |
| m\|canonical | Salpeter | 0.007779 | 0.006411 | +0.1368 | 1.2134 | 0.451% |
| p\|canonical | Chabrier | 0.012462 | 0.010665 | +0.1796 | 1.1684 | 0.302% |
| p\|canonical | Salpeter | 0.006973 | 0.006078 | +0.0895 | 1.1473 | 0.295% |
| c\|alt | Chabrier | 0.013892 | 0.011424 | +0.2468 | 1.2160 | 0.416% |
| c\|alt | Salpeter | 0.007766 | 0.006512 | +0.1254 | 1.1925 | 0.413% |
| m\|alt | Chabrier | 0.014386 | 0.011629 | +0.2757 | 1.2371 | 0.465% |
| m\|alt | Salpeter | 0.008050 | 0.006630 | +0.1420 | 1.2142 | 0.468% |
| p\|alt | Chabrier | 0.013407 | 0.011223 | +0.2184 | 1.1946 | 0.368% |
| p\|alt | Salpeter | 0.007487 | 0.006397 | +0.1090 | 1.1704 | 0.359% |

The lift is positive in every cell and every IMF: `+0.0895 .. +0.2757` percentage points, `+14.7% ..
+23.7%` relative, and it closes `0.295% .. 0.465%` of the frozen data gap. For the canonical `c` cell it
moves the gap from `60.5 - 1.096 = 59.40` to `60.5 - 1.318 = 59.18` points (Chabrier) and from
`31.0 - 0.625 = 30.38` to `31.0 - 0.739 = 30.26` points (Salpeter). The data/member ratio falls from
**55.2x to 45.9x** (canonical `c`, Chabrier) and from 49.6x to 42.0x (Salpeter). A 17% reduction in the
shortfall, not a solution.

Why the lift is positive even though the charge is negative at the very centre: the `q2 < 0` core has
`Q < 0` only for `u < u_z` (`u_z = 0.295 .. 0.388` in `r_M` units, i.e. 0.263-0.315% of `x_ta`), while its
CARRIER density at the origin is positive and 1.4-2.1x the `q2 = 0` member's (`rho(0+) = 6.0e-3 ..
8.9e-3` against 4.3e-3), and its charge rises faster over the lensing-relevant range: at `u = 1`
(canonical `c`) `Q = 0.0479` against the `q2 = 0` member's 0.0184. The projection from `R_E` samples all
of that, so the projected dark fraction rises ~20% while the central charge density itself is negative.

P4, the frozen negligibility rule (`negligible` iff `f_pred < f_obs/10` in every cell, i.e. the FAIL
class): every cell is still negligible. The margins are `f_pred/(f_obs/10)` = 0.206-0.238 Chabrier,
0.225-0.260 Salpeter; the data are 38.5-48.6x above the member. So: **the central mass is lifted by
~20%, and is still negligible by the same rule.** The `q2 < 0` charge does not dissolve the SLACS
central-mass dilemma; it moves the member from "1/55 of the data" to "1/46 of the data".

## 5 · The member's lensing tables (P2) and the Einstein radius

The full 20-radius table per cell is in `QW5LQ_LENS.out` and in the results JSON (`P2`). The canonical
`c` cell (`x_ta = 112.1247 = 1.0262 Mpc`, `r_M = 9.1519 kpc`, `eta = 1.812092044`):

| R [kpc] | u = R/r_M | Sigma_dark [Msun/kpc^2] | Sigma_bar | DeltaSigma | 4G DeltaSigma [m/s^2] | kappa_member | f_DM |
|---|---|---|---|---|---|---|---|
| 1.03 | 0.112 | 6.7953e+07 | 1.7065e+10 | 1.6997e+10 | 9.4786e-09 | +3.2202e-02 | 0.00386 |
| 1.00 | 0.109 | 6.7842e+07 | 1.7966e+10 | 1.7898e+10 | 9.9809e-09 | +3.2149e-02 | 0.00366 |
| 5.00 | 0.546 | 7.3832e+07 | 7.8825e+08 | 7.1442e+08 | 3.9841e-10 | +3.4988e-02 | 0.09167 |
| 10.00 | 1.093 | 7.1236e+07 | 2.5185e+08 | 1.8061e+08 | 1.0072e-10 | +3.3758e-02 | 0.28926 |
| 30.00 | 3.278 | 4.8951e+07 | 7.7416e+07 | 2.8465e+07 | 1.5874e-11 | +2.3197e-02 | 0.74309 |
| 100.00 | 10.927 | 2.5776e+07 | 3.7247e+07 | 1.1471e+07 | 6.3972e-12 | +1.2215e-02 | 0.95194 |
| 300.00 | 32.780 | 5.0384e+06 | 1.3637e+07 | 8.5985e+06 | 4.7951e-12 | +2.3877e-03 | 0.98542 |
| 1026.16 (x_ta) | 112.12 | -1.2149e+05 | 1.9394e+06 | 2.0609e+06 | 1.1493e-12 | -5.7574e-05 | 0.99123 |
| 3591.55 (3.5 x_ta) | 392.44 | 0.0000e+00 | 8.3935e+04 | 8.3935e+04 | 4.6808e-14 | +0.0000e+00 | 0.98347 |

At 1 kpc the ESD is baryon-dominated; the convergence crosses zero at `x_ta` (the compensated shells
make `Sigma_dark` negative there); the member's total dark mass is the record's capped halo,
`Q(3.5 x_ta) = 59.486 M_b`, so the central feature is a deficit inside a genuine ~60-`M_b` halo. Across
the six cells `Sigma_dark(30 kpc) = 4.73-5.26e+07`, `kappa_member(30 kpc) = 2.24-2.49e-02`,
`f_DM(30 kpc) = 0.7353-0.7588`; at 100 kpc `f_DM = 0.9510-0.9540`; both footings are printed separately
in every row.

**Einstein-radius block** (each lens's own `R_E`, not a single representative radius; median values):

| cell | IMF | median R_E [kpc] | median u_E | Sigma_dark | Sigma_bar | DeltaSigma | kappa_member | f_DM |
|---|---|---|---|---|---|---|---|---|
| c\|canonical | Chabrier | 4.0700 | 0.2043 | 7.0512e+07 | 5.1872e+09 | 5.1167e+09 | 3.3415e-02 | **0.013182** |
| c\|canonical | Salpeter | 4.0700 | 0.1539 | 6.9311e+07 | 9.0927e+09 | 9.0234e+09 | 3.2846e-02 | **0.007387** |
| c\|alt | Chabrier | 4.0700 | 0.2246 | 7.4705e+07 | 5.1909e+09 | 5.1162e+09 | 3.5402e-02 | **0.013892** |
| c\|alt | Salpeter | 4.0700 | 0.1692 | 7.3243e+07 | 9.0962e+09 | 9.0230e+09 | 3.4709e-02 | **0.007766** |

The six-cell range at `R_E` is `f_DM = 0.012462 .. 0.014386` (Chabrier) and `0.006973 .. 0.008050`
(Salpeter); `kappa_member(R_E) = 0.03163 .. 0.03663` (Chabrier) and `0.03105 .. 0.03594` (Salpeter). The
Einstein-radius `DeltaSigma` is ~5.1e+09 Msun/kpc^2 and is baryon-dominated; the dark convergence there
is 3.2-3.5e-02, and the projected dark fraction is 1.3%, against the data's 60.5%.

## 6 · X-COP R500 (P5): a port, and the numbers

Per cluster `M_member = M_b(1 + Q_member(u_500))`, `M_obs = R_obs M_b(1 + Mph(u_500))`,
`R_member = M_obs/M_member`; `u_500 = R500/r_M(M_b)`, `R500 = 1.05-1.43 Mpc`. The member is solved at
`10.75`; the record's RGK1 grid ends at `13.0` and the compensated table at `11.3`, so this is a PORT
(D4) and is labelled as one.

| cell | median R_member | frozen R | rel | R_member/R_data | q2=0 baseline | lift in R | word |
|---|---|---|---|---|---|---|---|
| c\|canonical | **3.2884** | 1.6448 | 0.9993 | 1.9993 | 3.8276 | +0.5392 | **GAP** |
| m\|canonical | 3.1861 | 1.6448 | 0.9371 | 1.9371 | 3.7795 | +0.5933 | **GAP** |
| p\|canonical | 3.4035 | 1.6448 | 1.0692 | 2.0692 | 3.8846 | +0.4811 | **GAP** |
| c\|alt | **3.1288** | 1.5153 | 1.0648 | 2.0648 | 3.7502 | +0.6214 | **GAP** |
| m\|alt | 3.0612 | 1.5153 | 1.0202 | 2.0202 | 3.7167 | +0.6556 | **GAP** |
| p\|alt | 3.1983 | 1.5153 | 1.1107 | 2.1107 | 3.7838 | +0.5855 | **GAP** |

`lift` here is `R_baseline - R_member` (positive = the member mass rose, `R` fell toward the data).
The `q2 < 0` member is a real improvement at R500 (3.83 -> 3.29 canonical), but it is still 2.00x /
2.06x short of `M_obs`; the frozen MATCH threshold is 10%. Per-cluster rows (all 12 clusters) are in
`P5[key]['per_cluster']`; the representative canonical cells read `Q_member = 0.668 .. 1.344` against
`Mph = 2.42 .. 3.57`, i.e. the member still carries less than half the law's mass at R500.

The port-independent bound: `u_500 = 2.876-4.436`, inside the record's law branch, and the largest
inner overdensity is `Q_member/Mph = 1.1435` on `(0, 0.12 x_ta]` over the six cells, so
`R_member >= 1.4845` canonical / `1.3641` alt even in the best case: the member is at most 67% / 73% of
`M_obs` (27-33% short), and no member of this construction closes the X-COP gap in any port.

## 7 · The deeper `q2 = -0.05` sensitivity row (S1)

Same F2K34 family, target `q2 = -5.000e-02`. It passes Z2, Z3, Z4, Z5, Z6, Z8 and Z7 on all six cells
and the exact class identity to `1.7e-17`, and fails ONLY the frozen Z1a four-term-fit clause:
`|q2_fit - q2_target| = 1.26e-9 .. 1.68e-9` against `1e-9`. That is the documented estimator truncation
bias (`QW5_Q2NEG` DEPARTURES D2: the `q2 = 0` F0 control deviates 4.3e-9 in the same fit although its
exact `u^2` coefficient is zero). The row is not a witness; it is printed beside the word.

| cell | f_DM(<R_E) Chabrier | witness | Delta | f_DM(<R_E) Salpeter | witness | Delta | X-COP R_member |
|---|---|---|---|---|---|---|---|
| c\|canonical | **0.010214** | 0.013182 | **-0.002968** | 0.005476 | 0.007387 | -0.001911 | 3.3153 GAP |
| m\|canonical | 0.010900 | 0.013865 | -0.002965 | 0.005869 | 0.007779 | -0.001910 | 3.2114 GAP |
| p\|canonical | 0.009490 | 0.012462 | -0.002972 | 0.005061 | 0.006973 | -0.001912 | 3.4323 GAP |
| c\|alt | 0.010309 | 0.013892 | -0.003583 | 0.005458 | 0.007766 | -0.002308 | 3.1583 GAP |
| m\|alt | 0.010806 | 0.014386 | -0.003580 | 0.005743 | 0.008050 | -0.002307 | 3.0897 GAP |
| p\|alt | 0.009821 | 0.013407 | -0.003586 | 0.005178 | 0.007487 | -0.002309 | 3.2291 GAP |

The deeper target LOWERS the SLACS dark fraction by 0.19-0.36 points relative to the witness (and by
0.03-0.14 points relative to the `q2 = 0` baseline), and its X-COP `R_member` is slightly higher
(worse) than the witness's. The `q2 < 0` lift is therefore non-monotone in `|q2|`: the family's
positivity boundary is `q2*_Z2 = -5.37e-2 .. -6.09e-2` canonical (from `QW5_Q2NEG`), and the deep row
at `-0.05` is worse than the frozen witness at `-0.02`; the lane does not map the maximum. This is a
finding, not a second member: the frozen battery rejects the deep row on the fit clause, and the lane
does not use it to move a word.

## 8 · Controls, twins, and what is proved

| control | measured | threshold | verdict |
|---|---|---|---|
| A0 F2K34 reconstruction | worst deviation 0.0 (bit-identical); booleans equal | 1e-9 / 1e-12 | **PASS 6/6** |
| A1 charge identity + hole | worst `|Q_m - Q_rec| = 1.07e-14`; `dQ(u1) <= 7.8e-16`; `q2 = -2.000e-02`; `u_z = 0.295-0.388` | 1e-9 / 1e-12 | **PASS 6/6** |
| A2 same-Lambda background | `kappa_bg` rel 6.7e-12 / 2.2e-12; mass/potential -6.000000000; uniform column 5.4e-16 / 2.0e-15 | 1e-9 / 1e-12 | **PASS** |
| A3 projection vs SRH1R | max rel 2.40e-10 at 30/100/300 kpc | 1e-9 | **PASS 2/2** |
| A4 data read | sha256 MATCH; N = 70; +0.0007 dex / 0.0032 dex; f_obs 0.6050 / 0.3100 | as frozen | **PASS** |
| B baseline reproduction | SLACS medians 5.5e-10 .. 5.8e-10; X-COP 0.0 | 1e-6 / 1e-3 | **PASS 6/6** |
| twins T1-T4 | 4/4 caught (T1 shift 2.321500e-02; T2 displacement 4.643000e-02; T3 0.579530 f_DM points; T4 5.532e-02 / 7.280e-02) | each must fail | **4/4 FAILED AS REQUIRED** |
| controls C1-C5 | 5/5 pass (construction, projection, Lambda, data, baseline) | each must pass | **5/5 PASS** |

**PROVED (scope)**, for the exact structural statements: above `u_m = 0.20 x_ta` the member's charge IS
the record's charge (`|Q_member - Q_rec| <= 1.07e-14` at the six shell edges and `u_m`, all six cells),
so `DeltaSigma`, `kappa` and `f_DM` there are the record's; the uniform `Lambda` column contributes
exactly zero to `DeltaSigma` (5.4e-16 / 2.0e-15 of the column); and `kappa_bg = -Lambda_nd D_eff L/6`
on the frozen geometry (rel 6.7e-12 / 2.2e-12). The two `DeltaSigma` routes agree with the record's own
SRH1R implementation to 2.40e-10, so the projection is not the lane's own invention.

The `[0.12, 0.20] x_ta` band is the measured exception (D5): the F2K34 spline bridges the record's two
edge charges and departs from `Q_rec` by up to 2.65-2.87% inside the band. The band carries no SLACS or
X-COP radius used by this lane.

## 9 · Hypotheses and scope

Hypotheses actually used: the committed F2K34 construction (`QW5_Q2NEG` `2b36579c6f`, criteria
`80f3c76946`), re-constructed by its read-only code; `T = 1 + Q` and the point-baryon split
(`THEORY.md`, `fbb4b0d5be`); the record's charge `Q_rec` from the committed adopted layout and the
compensated shell table (`2b49fa87e9`, `74fbabafbb`); MKV1's `mu = 198/Mpc`; the frozen estimator and
constants of `QW5_MEMBER_VS_LENS` (`19349cbf6b`) and SRH1R (`d74922437a`); the same-Lambda background
of `QW4_LENSING_HALF` (`8868a98052`); the committed Auger+2009 SLACS table (sha256
`d78d7627...d7b6d`, pin `f33d4e86a9`); MMR1's 12 X-COP points (`ee2666f778`); SLX1's frozen medians and
registered predictions (`5ae71b2c0d`). Both footings reported separately everywhere; nothing pooled.

Not claimed: any formation history or time evolution (the member is a fixed-time snapshot); any global
minimisation of `F[C,Q]` on `[0, 3.5 x_ta]`; any cluster-mass member (the X-COP line is a PORT); any
`q2 < 0` family outside the F2K34 span; any finite-aperture, ellipticity or non-spherical correction;
any statement below the MKV1 benchmark stiffness; any change to the record's gate words; any adoption.

The dilemma reading (P6) is a finding from the frozen arithmetic, not a new gate word: **NOT DISSOLVED -
LIFTED**. The `q2 < 0` central charge lifts `f_DM(<R_E)` toward 60.5% by +0.22 points (canonical `c`,
Chabrier; range +0.09 .. +0.28 over the six cells), closing 0.30-0.47% of the gap; the central mass
remains negligible by the same frozen threshold (all twelve cells below `f_obs/10`; the data 38.5-48.6x
above the member). The SLACS central-mass dilemma survives: the q2 = 0 carrier member had essentially no
central dark mass, and the q2 < 0 member has ~20% more of essentially nothing.

## 10 · Open steps, named for the next wave

1. **A record-supplied central charge profile.** The whole SLACS failure is still decided below
   `0.12 x_ta`, where the record supplies no charge. The F2K34 `Q_in` is a carrier-first construction
   consequence; a record input with an independent `Q_in` amplitude would change the central fraction by
   the factor the construction leaves free. Until then the central mass is not a data-constrained
   prediction.
2. **The cluster-mass member.** `R_member` at R500 is a PORT; a cluster-mass construction (with its own
   `xset`, `Cin`, `x_ta`) is needed before the X-COP number is a member number rather than a bound.
3. **The `mu` ladder below MKV1.** The F2K34 member is at `mu = 198/Mpc` only; the inner carrier's
   response to stiffness is not mapped.
4. **Global stationarity of `F[C,Q]` on `[0, 3.5 x_ta]`.** Only the inner minimum-bending rule and the
   annulus stationarity are used; the joint functional is not minimised globally.
5. **The estimator systematic.** The member is compared in the point-baryon estimator; SLX1's
   registered numbers use de Vaucouleurs stars. A member-side de Vaucouleurs reading would raise the
   member's `f_DM` by the inherited ~2.4x and would still leave the FAIL (1.3% x 2.4 = 3.1% against
   60.5%).
6. **The moving solution and formation history.** `a_c != 0` at one instant; velocity, stress, charge
   current and the boundary conditions remain `CLOSURE.md` step 2.

## 11 · Files

`FROZEN_CRITERIA.md` (commit `f1bcbd0329`, alone), `SOURCES.md`, `DEPARTURES.md`, this `REPORT.md`;
captures `QW5LQ_LENS.out`, `QW5LQ_TWINS.out`, `QW5LQ_MERGE.out`; results `QW5LQ_lens.json`,
`QW5LQ_twins.json`, `QW5_LENS_Q2_results.json`; scripts `scripts/qw5lq_{common,lens,twins,merge}.py`;
twins `twins/T1_drop_lambda.py`, `T2_flip_lambda.py`, `T3_salpeter_for_chabrier.py`,
`T4_carrier_for_charge.py` and controls `twins/controls/C1..C5`. Every number above is from a rerunnable
script in this folder.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
