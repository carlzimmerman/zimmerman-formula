# EFE_MATCH: the three-way matched comparison — isolated dwarfs, satellite dwarfs, wide binaries

**Lane word: NO ENVIRONMENTAL CLASS SEPARATION SURVIVES THE MATCHED BINS — THE SCREENING
EXPLANATION DIES (canonical), NO ENVIRONMENTAL CLASS SEPARATION SURVIVES THE MATCHED BINS — THE
SCREENING EXPLANATION DIES (alt).**

The qualifier the word carries, stated first: the satellite-vs-field contrast is **+0.08 to +0.16
dex** in the three bins where the two classes overlap on canonical (+0.14 to +0.27 on alt), with
**every 95 % interval containing 0**. The wide binary, matched to SPARC at the same y, shows
**no offset at all** (-0.010 [-0.065,-0.003] canonical, +0.022 [-0.032,+0.030] alt — the sign is
footing-dependent). The one separation that does survive the matched bins is **105 minus SPARC at
the same environment**: **-0.63 [-0.74,-0.55]** over 100 rows each, canonical (-0.63 [-0.72,-0.54],
alt). That separation cannot be environmental, because both classes are field galaxies with the
same committed g_ext.

Matching also removes most of the raw satellite-field offset: MW classical against LG field is
**+0.21 dex** in the class medians (both at median log y = -1.92) but **+0.08 dex** in the
matched bin [-2.0,-1.5). The y-distribution, not the environment, carries the rest.

TEST lane. Adopts nothing. Changes no gate word. Fits nothing. kappa = 1/2 and 5.41 FITTED.
Footings canonical / alt computed separately, **never pooled**. No network; every input is a
committed file read read-only.

Run: `python3 -B efe_match.py` (~30-65 s depending on load) and `python3 -B efe_match.py --mutate`
(~30-50 s).
Outputs: `efe_match.out`, `numbers.json`, `class_rows.csv`; `efe_match_MUTATE.out`,
`numbers_MUTATE.json`, `class_rows_MUTATE.csv`.
Criteria and the blindness disclosure: `CRITERIA_AND_DISCLOSURE.md`.

---

## 0. The sample, and what is actually on record

| class | n | source | environment | estimator |
|---|---|---|---|---|
| FIELD-105 | 105 | HIW1's per-row `D_B_can_central` / `D_N_central` (the graded chain) | field, no host on record | W50 speed at R_out = 3 R_HI |
| FIELD-SPARC | 153 | keydata's committed chain, Q<3, i>=30, outer 3 radii | field, no host on record | rotation-curve decomposition |
| FIELD-LG | 13 | X1 / LVD, `host = field` | field (Local Group) | Wolf dispersion at r_1/2 |
| SAT-MW-CL | 8 | X1 / LVD, `host = mw` | MW satellite | Wolf dispersion at r_1/2 |
| SAT-MW-UF | 31 | X1 / LVD, `host = mw` | MW satellite | Wolf dispersion at r_1/2 |
| SAT-M31-BR | 25 | X1 / LVD, `host = m31` | M31 satellite | Wolf dispersion at r_1/2 |
| SAT-M31-OTH | 5 | X1 / LVD, `host = m31` | M31 satellite | Wolf dispersion at r_1/2 |
| SAT-M31-DE | 3 | X1 / LVD, `host = m31` | M31 satellite | Wolf dispersion at r_1/2 |
| SAT-INDIV | 4 | Antlia II, CVn I, Crater II, Sagittarius | MW satellite | Wolf dispersion at r_1/2 |
| WB | 1 (sample) | the committed 1.5 Msun / 20 kAU pair + DR4's 14-16 % | MW field, x_e ~ 2 | statistical velocity boost |

**What is on record.** The satellite dwarfs **are** on record, for 89 systems (76 satellites + 13
Local-Group field dwarfs), with per-object `y`, `Delta`, r_half and X1's committed host-field column
`x_e_mid`. The wide binary is on record only as a **sample-level** statement (DR4's excess and the
committed full-law bin templates); **no per-object DR4 table with velocities is on record** — the
on-disk cache (`widebinaries/wb_clean_cache.npz`, 72 726 pairs) has astrometry and separations but
no radial velocities and no masses, so a per-object Delta cannot be formed from it.

**What is not on record.** (i) A per-object g_ext for the 105 HUDs, and for SPARC outside the
2M++/MCXC join. (ii) A per-object g_ext *measurement* for the satellites: X1's `x_e_mid` is a
*modelled* column, `g_host(d)/a0` from a host-mass convention (MW 6.0e10, M31 1.0e11 Msun, 3 kpc
softening) and the measured 3D host distance — not a measured ambient field. (iii) Isolated
pressure-supported dwarfs below log g_bar/a0 = -2.3; the LG field sample stops there, so the MW
ultra-faints (median -3.1) have **no field comparison at matched g_bar at all**. (iv) A per-object
DR4 wide-binary row. These are named again in §7 as the data that would decide the question.

**The two g_ext columns are two decades apart.** SPARC's 2M++/MCXC e_N spans 0.0008-0.0388 a0
(1.7 dex, all 153 rows joined); the satellites' modelled x_e spans 0.023-0.87 a0 (1.6 dex). They
do not overlap. Any pooled `x_e` correlation across the two is therefore a between-sample
extrapolation, not a measurement, and is reported as such.

---

## 1. The class table (canonical; alt in `numbers.json` and the run)

`Delta = log10 g_obs - log10[g_bar nu]`; `depth = log10(g_bar r_meas)`; `q = g_bar/g_ext`;
`S_need = (10^Delta nu - 1)/(nu - 1)`.

| class | n | log y [min,max] | **Delta** [boot 95 %] | depth | log x_e | log q | S_need |
|---|---|---|---|---|---|---|---|
| FIELD-105 | 105 | -1.59 [-2.30,-1.01] | **-0.647** [-0.736,-0.570] | 8.82 | -2.00 | +0.41 | 0.092 |
| FIELD-SPARC | 153 | -1.15 [-1.99,+0.23] | **-0.003** [-0.017,+0.017] | 9.36 | -2.47 | +1.37 | 0.989 |
| FIELD-LG | 13 | -1.92 [-2.33,-1.20] | **+0.031** [-0.008,+0.180] | 7.48 | -1.97 | +0.18 | 1.080 |
| SAT-MW-CL | 8 | -1.92 [-3.03,-1.14] | **+0.237** [+0.048,+0.561] | 6.95 | -1.01 | -0.85 | 1.849 |
| SAT-M31-BR | 25 | -2.47 [-3.79,-1.81] | **+0.213** [+0.095,+0.331] | 6.43 | -1.10 | -1.45 | 1.693 |
| SAT-MW-UF | 31 | -3.09 [-4.15,-2.48] | **+0.592** [+0.457,+0.783] | 5.19 | -0.82 | -2.33 | 4.050 |
| SAT-M31-OTH | 5 | -2.66 [-3.18,-2.33] | **+0.734** [-0.096,+0.952] | 5.96 | -0.95 | -1.75 | 5.738 |
| SAT-M31-DE | 3 | -0.29 [-0.56,+0.15] | **-0.060** [-0.563,-0.007] | 9.05 | -0.93 | +0.81 | 0.738 |
| WB | 1 | -0.62 | **-0.013** [-0.068,-0.006] (3D reading -0.296, not used) | 4.82 | +0.33 | -0.95 | 0.89 |

Alt: 105 -0.686; SPARC -0.040; LG -0.001; MW-CL +0.194; M31-BR +0.179; MW-UF +0.529;
M31-OTH +0.672; M31-DE -0.083; WB -0.013 (3D -0.329).

Read the `S_need` column against the `log x_e` column. The record's own EFE amplitude at these
systems is **+0.74 dex** in Delta (DWF1's exact-AQUAL shift for the MW ultra-faints), which is a
*suppression* of the boost. The satellites instead need **more** boost than the law (S_need
1.7-5.7), and the two systems with the *highest* x_e do not agree: the wide binary needs S = 0.89
(a mild suppression) while the satellites at x_e 0.08-0.15 need S = 1.7-4 (an enhancement).

### The wide-binary row: not +0.12, and not -0.30 either

The pair is 1.5 Msun at 20 kAU, so g_bar = 2.224e-11 m/s^2 and **y = 0.238** (log y = -0.62). At
that y the *undiluted 3D* algebraic law would give nu = 2.612, i.e. a 62 % velocity boost. That is
**not** the number to compare with DR4, because the DR4 excess is a sample-level, projection-diluted
statistic (gamma = v_sky/sqrt(GM/s)) quoted as a ratio to the Newtonian control *with the same
geometry*. The dilution cancels in that ratio, and the record's own full-law prediction in the same
observable is the DR4 bin template: **0.1676 / 0.1673** at 15-20 and 20-30 kAU (G2_FIRST's canonical
`BARE`, from `tss1_bins.json`'s `templates_ctrl`). The like-for-like comparison is therefore

  Delta = 2 log10[(1 + gamma_obs)/(1 + gamma_law)] = **-0.013**
  (0.14 -> -0.021; 0.16 -> -0.005; the 8 % corrected end -> **-0.068**),

so the binary sits **just below** the law, at **S_need = 0.89** (0.46 at the 8 % end, 0.95 at 16 %).
The undiluted 3D reading, 2 log10(1.15) - log10(2.612) = -0.296, is carried in `numbers.json` as
`D_3d` and is **not used**: it would compare a diluted observation with an undiluted prediction.

This is also why the wave-7 brief's table, which assumes S ~ 0.14 at the binary, is too small: the
committed template already contains the full law's 16.7 %, and the data show 8-16 %. G2_FIRST's
independent arithmetic reaches the same conclusion from the same templates. The template is carried
as a literal in `efedata.py` (`WB_TEMPLATE`) with that provenance; if G2_FIRST revises its `BARE`
template, this row moves (Delta = 2 log10[(1+gamma_obs)/(1+template)]).

---

## 2. The matched-bin table

Bins of 0.5 dex in `y = log10(g_bar/a0)` (primary) and 1.0 dex (robustness). Cell = median Delta
(n). Canonical footing:

| bin | FIELD-105 | FIELD-SPARC | FIELD-LG | SAT-MW-CL | SAT-M31-BR | SAT-MW-UF |
|---|---|---|---|---|---|---|
| [-4.5,-4.0) | . | . | . | . | . | +0.16 (2) |
| [-4.0,-3.5) | . | . | . | . | +0.23 (1) | +0.62 (4) |
| [-3.5,-3.0) | . | . | . | +0.50 (1) | +0.19 (4) | +0.63 (13) |
| [-3.0,-2.5) | . | . | . | . | +0.32 (7) | +0.57 (11) |
| [-2.5,-2.0) | -0.67 (5) | . | +0.22 (2) | +0.56 (3) | +0.19 (11) | +0.59 (1) |
| **[-2.0,-1.5)** | **-0.71 (62)** | **-0.01 (19)** | **+0.15 (6)** | **+0.24 (2)** | **+0.25 (2)** | . |
| **[-1.5,-1.0)** | **-0.56 (38)** | **+0.00 (81)** | **-0.01 (5)** | **-0.07 (2)** | . | . |
| [-1.0,-0.5) | . | -0.00 (39) | . | . | . | . |
| [-0.5,+0.0) | . | -0.04 (12) | . | . | . | . |
| [+0.0,+0.5) | . | +0.10 (2) | . | . | . | . |

`WB` sits in [-1.0,-0.5) at log y = -0.62 with Delta -0.013.

**The contrasts that matter** (median difference, bootstrap 95 %):

| contrast | bin | difference | n |
|---|---|---|---|
| satellite(P-S) − field(P-S) | [-2.0,-1.5) | **+0.082 [-0.141,+0.285]** | 4 vs 6 |
| satellite(P-S) − field(P-S) | [-2.0,-1.0) | **+0.135 [-0.161,+0.332]** | 6 vs 11 |
| 105 − SPARC (same environment) | [-2.0,-1.5) | **-0.704 [-0.817,-0.551]** | 62 vs 19 |
| 105 − SPARC (same environment) | [-1.5,-1.0) | **-0.560 [-0.677,-0.405]** | 38 vs 81 |
| 105 − SPARC (same environment) | [-2.0,-1.0) | **-0.634 [-0.735,-0.552]** | 100 vs 100 |
| WB − SPARC (x_e 2.1 vs 0.003) | [-1.0,-0.5) | **-0.010 [-0.065,-0.003]** | 1 vs 39 |

Alt footing: satellite − field +0.136 [-0.197,+0.470] (13 vs 6), +0.272 [-0.055,+0.441] (35 vs 6),
+0.161 [-0.045,+0.424] (6 vs 7); 105 − SPARC -0.665, -0.520, -0.627 (all CIs excluding 0); WB −
SPARC **+0.022 [-0.032,+0.030]**.

**Reading.** At matched g_bar the pressure-supported satellite and the isolated pressure-supported
dwarf are **indistinguishable** (every interval contains 0, and the sign flips between bins on
canonical). The classes are also only partly matched: the satellite classes span 1.2 dex in median
y (MW classical sits at the field dwarfs' own -1.92; the ultra-faints are 1.2 dex lower), so the
overlap is 4-13 rows per bin, and the MW ultra-faints have **no field comparison at all** below
log y = -2.3. The one large separation at matched y is **105 vs SPARC**, two classes with the
*same* environment.

---

## 3. The partial correlations

Spearman on ranks, bootstrap 95 % (2000 resamples), both footings.

| correlation | n | canonical | alt | VIF |
|---|---|---|---|---|
| Delta vs log x_e &#124; log y, satellites | 76 | **+0.145 [-0.068,+0.369]** | +0.142 [-0.073,+0.365] | 1.1 |
| Delta vs log x_e &#124; log y, satellites + LG | 89 | **+0.153 [-0.042,+0.353]** | +0.150 [-0.048,+0.354] | 1.3 |
| Delta vs depth &#124; log x_e, satellites | 76 | **-0.498 [-0.656,-0.314]** | -0.501 [-0.658,-0.319] | 1.1 |
| Delta vs depth &#124; log x_e, satellites + LG | 89 | **-0.532 [-0.675,-0.358]** | -0.532 [-0.674,-0.359] | 1.4 |
| Delta vs depth &#124; log y, satellites | 76 | **-0.536 [-0.677,-0.351]** | -0.530 [-0.672,-0.348] | 3.5 |
| Delta vs log r &#124; log y, satellites | 76 | **-0.559 [-0.700,-0.360]** | -0.554 [-0.699,-0.357] | 1.1 |
| Delta vs log x_e &#124; log y, all classes | 347 | **+0.008 [-0.076,+0.089]** | -0.005 [-0.088,+0.077] | 1.9 |
| Delta vs depth &#124; log y, all classes | 347 | -0.144 [-0.225,-0.063] | -0.143 [-0.226,-0.063] | 4.1 |
| Delta vs depth &#124; log y, field only | 271 | +0.075 [-0.027,+0.185] | +0.078 [-0.024,+0.186] | 2.4 |
| Delta vs log x_e &#124; log y, field only | 271 | **-0.437 [-0.554,-0.319]** | -0.468 [-0.573,-0.358] | 1.3 |
| SPARC: Delta vs log e_N &#124; log y (2M++) | 153 | **-0.175 [-0.324,-0.019]** | -0.172 [-0.321,-0.015] | 1.0 |
| Delta vs log x_e &#124; log g_obs, satellites + LG | 89 | +0.387 [+0.196,+0.558] | +0.386 [+0.197,+0.559] | 1.0 |
| Delta vs log y &#124; log g_obs, satellites + LG | 89 | **-0.823 [-0.886,-0.756]** | -0.826 [-0.887,-0.758] | 1.1 |
| Delta vs depth &#124; log g_obs, satellites + LG | 89 | **-0.809 [-0.869,-0.733]** | -0.808 [-0.868,-0.733] | 1.0 |

Five readings, in order of weight:

1. **g_ext does not carry the residual at fixed g_bar.** Within the satellites the partial is
   +0.145, CI through zero; adding the isolated dwarfs (which anchors the low-x_e end at matched
   y) gives +0.153, CI through zero. The record's own EFE amplitude at these systems is 0.74 dex in
   Delta; the measured partial is 0.15 with a 95 % interval half-width of 0.20. **The EFE is not
   detected**, and the upper end of the interval (+0.37) is the largest monotone x_e trend the data
   allow.
2. **Depth does carry it inside the satellite sample** (-0.498 at fixed x_e, -0.536 at fixed y,
   -0.559 against r_meas at fixed y). But depth and y are collinear at r = +0.85 (VIF 3.5-5.2), so
   this is a size effect at fixed baryonic acceleration: **bigger dwarfs sit lower relative to the
   law.** It is a within-class statement — there is no field comparison at the same depth.
3. **The field sample's own x_e axis has the opposite sign.** SPARC's 2M++/MCXC e_N gives
   r(Delta, log e_N | log y) = **-0.175 [-0.324,-0.019]**: denser environments read *lower*,
   not higher. `log e_N` is not distance-confounded in this join (r(log e_N, log D_Mpc) = -0.040,
   r(Delta, log D_Mpc) = +0.008; partial on D_Mpc = -0.164), but the amplitude is starving: the
   committed range is 0.0008-0.039 a0, and G232's own caveat puts the expected EFE shift there at
   ~0.2 % of a0 against a 0.22 dex MAD. **A weak, wrong-signed trend is not evidence for the EFE.**
4. **The all-class x_e partial is zero when properly controlled** (+0.008). The class-median
   ordering *looks* monotone in x_e, but with y partialled out the trend disappears — the ordering
   is carried by y and by the object class, not by x_e. (The field-only partial, -0.437, is the
   SPARC/2M++ axis plus 13 modelled LG-field values and has the wrong sign for the EFE; it is
   discussed under item 3.)
5. **Matching on observed acceleration is degenerate.** At fixed log g_obs the residual tracks
   log y at r = -0.82 and depth at -0.81, against x_e at +0.39: within a g_obs bin Delta is
   -log10(g_pred), a monotone function of g_bar. The addendum's phrase "matched in internal
   acceleration" therefore cannot mean g_obs if the test is to discriminate. The g_bar match is
   the discriminating one, and it is the one used above.

---

## 4. The q diagnostic: the wave-7 band-pass against the committed q values

`q = g_bar/g_ext` with the same committed g_ext as above; `S(q)` evaluated at the wave-7 brief's
own (q1, q2, n) = (0.16, 4, 8) — not fitted here.

| class | log q | S(q) | S_need | band-pass verdict |
|---|---|---|---|---|
| FIELD-105 | +0.41 | 0.970 | 0.092 | **MISSES** (wants 0, gets 0.97) |
| FIELD-SPARC | +1.37 | 0.000 | 0.989 | **MISSES** (wants 1, gets 0) |
| FIELD-LG | +0.18 | 0.971 | 1.080 | **MISSES** |
| SAT-MW-CL | -0.85 | 0.490 | 1.849 | **MISSES** (off the map: S_need > 1) |
| SAT-M31-BR | -1.45 | 0.000 | 1.693 | **MISSES** |
| SAT-MW-UF | -2.33 | 0.000 | 4.050 | **MISSES** |
| M31-OTH | -1.75 | 0.000 | 5.738 | **MISSES** |
| M31-DE | +0.81 | 0.022 | 0.738 | **MISSES** |
| WB | -0.95 | 0.056 | 0.89 | **MISSES** (wants 0.46-0.95) |

**Why it misses in both directions.** The committed g_ext for a field galaxy is 0.01-0.02 a0
(EFR1), while the 105's outer gas sits at g_bar = 0.026 a0: **q = 1.3-2.6, inside the window**, so
the band-pass gives the 105 the full boost when the data demand a suppression. The satellites sit
at q = 0.005-0.15, **below the window**, so the band-pass gives them Newton when the data demand
2-6× Newton. The wave-6/7 table's q ~ 0.05-0.15 for the 105 requires a field of 0.2-0.5 a0, which
no field galaxy on record has (EXTFIELD: the largest hosted field on record is Pal 14's 0.2078 a0).

**The decisive cell.** The 105 and the isolated field dwarfs occupy the **same q** and need
opposite S:

| bin log10 q | FIELD-105 (S_need) | FIELD-LG (S_need) | FIELD-SPARC (S_need) |
|---|---|---|---|
| [-0.5, 0.0) | +0.15 (5) | +1.85 (2) | . |
| [ 0.0, 0.5) | **+0.08 (62)** | **+1.30 (7)** | +0.97 (3) |
| [ 0.5, 1.0) | **+0.10 (38)** | **+0.98 (3)** | **+0.95 (26)** |

At q = 1-10 the 105 read S_need 0.08-0.10 and the isolated dwarfs/SPARC read 0.95-1.30: a factor
**10-16 at the same q, the same environment and the same g_ext**. No function of q alone separates
them. (With x_e = 0.02, EFR1's high end, the median log q becomes 0.11 for the 105 and -0.22 for
the LG dwarfs — still overlapping.) This is the wave-7 hypothesis's own first kill, computed from
the committed numbers rather than asserted.

---

## 5. The two matched environmental contrasts

The two comparisons that carry real environmental leverage:

* **satellite − field**, pressure-supported on both sides, matched y: **+0.08 to +0.16 dex**
  canonical, +0.14 to +0.27 alt. Higher x_e sits **above** lower x_e, but every interval contains 0.
* **WB − SPARC**, matched y, x_e 2.1 against 0.003: **-0.010 [-0.065,-0.003]** canonical and
  **+0.022 [-0.032,+0.030]** alt — consistent with zero, and the **sign is footing-dependent**.

So there is no second environmental contrast to set against the first: the wide binary, the one
system with a field ~20× the satellites', shows **no measurable offset** from the SPARC discs at the
same g_bar. What remains is a satellite-field offset of 0.08-0.16 dex whose interval contains zero.

The amplitude is also wrong where it can be checked. The record's own EFE machinery gives **+0.74
dex** for the MW ultra-faints at x_e 0.15 and **+0.34 dex** for bright M31 at x_e 0.08 (DWF1's exact
AQUAL solve), against a measured satellite-field offset of 0.08-0.16 — **2-9× too strong**. At the
binary's x_e ~ 2 the EFE is saturated (the boost killed), which in the DR4 observable would put the
binary at 2 log10[1/1.1676] = **-0.135** against the measured -0.013: **10× too strong**.

---

## 6. What the lane's own numbers say about each branch of the addendum

| branch | what it requires | what the committed data give |
|---|---|---|
| (1) external-field screening | the anomaly tracks g_ext at fixed g_bar, monotonically, in one direction | partial +0.15 (CI through 0) within the class that has a per-object x_e; the field sample's own axis is -0.18; neither matched environmental contrast establishes a separation (satellite−field +0.08 to +0.16, WB−SPARC -0.010/+0.022). **Not supported.** |
| (2) structural screening | the anomaly tracks depth at fixed g_ext | -0.50 to -0.55 within the satellites (significant), but depth is collinear with y at 0.85 and with object class, and there is no field comparison at the same depth. **A within-class size effect, not a screen.** |
| (3) no physical screening | the surviving separations are between classes with the same environment, or track neither variable | the largest matched separation is 105 − SPARC = **-0.63 dex at the same x_e and the same y**, n 100 vs 100. **This is the branch the data support.** |

---

## 7. The data that would decide it (named, not invented)

1. **A per-object, measured g_ext for the 105 HUDs and for the field-dwarf samples** with the same
   dynamic range as the satellites' 0.02-0.9 a0. The 2M++/MCXC e_N exists for SPARC and spans only
   0.0008-0.039 a0; the HUDs have none. Without it, K2 can only be tested inside the satellite
   sample, where the 76-row partial has a 95 % interval 0.44 wide against a predicted effect of
   0.74 dex in Delta.
2. **Isolated pressure-supported dwarfs at log g_bar/a0 < -2.5.** The LG field sample (13) stops at
   -2.33; the MW ultra-faints are at -3.1. A field dSph/UDG sample with measured dispersions and
   distances outside the Local Group (ELVES/EDGE-class, or a distance-complete SOLES-like set)
   would put the ultra-faints' +0.59 dex against a field anchor at matched g_bar for the first time.
3. **A per-object DR4 wide-binary table with velocities, masses and separations.** The on-disk
   cache has 72 726 pairs and no velocities. With per-object (m, s, v_sky) the WB enters the same
   matched bins as a distribution rather than a single sample-level row, and the -0.01 dex WB
   contrast becomes a measurement instead of a template ratio.
4. **A per-object g_ext *measurement* for the satellites.** X1's x_e is a host-mass convention.
   A measured ambient field (e.g. from the host's own rotation curve at the dwarf's 3D position,
   or from an independent tracer) would convert K2 from a test of a model column into a test of
   the sky.
5. **The same estimator across two decades of size at fixed g_bar.** The depth channel's -0.50 is
   confounded with "which kind of object this is" (W50 at 3 R_HI vs a Wolf dispersion at r_1/2).
   A pressure-supported sample spanning r_half = 30 pc to 3 kpc at fixed g_bar would separate
   depth from object class.

---

## 8. Checks

| check | result |
|---|---|
| KA1 | 105 baseline reproduced: **-0.6466 / -0.6862** against the record -0.6466 / -0.6862 (line 0.002) |
| KA2 | SPARC baseline reproduced: **-0.0031 / -0.0404** against -0.0031 / -0.0404 (line 0.002) |
| KA3 | the algebraic law reproduces X1's exact solve: \|Delta_alg − Delta[iso AQUAL L*0]\| **max 0.0531, median 0.0060** dex over 152 rows (line 0.10 / 0.03) |
| KA4 | the 105 `y` recovery is exact: max \|D_N − (D_B + log10 nu)\| = **1.5e-16** over 105 rows (line 1e-9) |
| KA5 | class counts identical on both footings and sum to 105 + 153 + 76 + 13 |
| KA6 | X1's class medians reproduced to **0.0069 dex** worst (MW-UF +0.592 vs +0.596, bright M31 +0.213 vs +0.220, MW-CL +0.237 vs +0.243, LG +0.031 vs +0.036) |
| M1 plant | a planted +0.40 dex/decade x_e trend raises the satellite−field contrast to +0.38 to +0.42 canonical (+0.52 to +0.66 alt), CIs excluding 0; K2 becomes MET and the word flips to "THE SEPARATION SURVIVES AND TRACKS g_ext — THE EFE IS SUPPORTED". KA2, KA3 and KA6 **FAIL** as they must (`efe_match_MUTATE.out`) |
| M2 erase | on a copy, with every x_e set to the field value the control axis is constant and the x_e partial is **nan, not 0** (`mutate_m2 = {n 89, r null, degenerate true}`); a lane that read an erased axis as "no trend" would be confusing a dead control with a null |
| MUT | the mutate run writes only `*_MUTATE.*` and `class_rows_MUTATE.csv`; the graded arm is untouched |

The mutate arm is not a proof of correctness; it shows that the two claims this lane rests on
(the x_e partial is null; the depth partial is non-null) are not artifacts of a pipeline that
cannot see either.

---

## 9. Limits

* **Not blind** (see `CRITERIA_AND_DISCLOSURE.md`): the class medians and the two partial
  correlations had been seen in a scratch probe before the kill lines were written. The 0.30 dex
  size bar and the ±0.30 partial bars are post-hoc and are declared as such.
* **g_ext is not measured per object** for any class: X1's x_e is a host-mass convention, SPARC's
  e_N is a smoothed 2M++/MCXC field, and the 105's 0.01 a0 is an assignment. K2 is therefore a
  test of the record's modelled field column, not of the sky.
* **The classes are not the same dynamical laboratory.** 105 = W50 at 3 R_HI (a width, not a
  resolved speed); SPARC = a rotation-curve decomposition at the outer three radii; dwarfs = a
  Wolf dispersion at r_1/2; WB = a statistical velocity boost. The largest surviving separation in
  this lane (105 − SPARC) may be an estimator difference as much as a physical one — and that is
  exactly what branch (3) means.
* **No new fit.** The band-pass is evaluated at the wave-7 brief's own parameters; the depth and
  x_e partials are descriptive. Nothing here is a candidate theory.
* **The WB row is sample-level.** The -0.013 [-0.068,-0.006] band is the record's DR4 statistic
  compared with the full-law DR4 template; the undiluted 3D reading (-0.296) is in `numbers.json`
  as `D_3d` and is not used. Per-object DR4 velocities would let the binary enter the same bins as
  a distribution rather than one sample-level row.
* **The alt footing's e_N/x_e columns are the canonical ones** (X1's CSV and the 2M++ join do not
  depend on a0). Only `y`, `Delta` and `q` move with the footing.
* Footings never pooled; every table above is per footing.

kappa = 1/2 and 5.41 FITTED. No gate word changed. Adopts nothing. G10c remains FAILS.
