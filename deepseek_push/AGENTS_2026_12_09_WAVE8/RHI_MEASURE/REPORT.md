# RHI_MEASURE (2026-12-09): the 105's own HI radius, assembled from committed data, and the band-pass at it

**Lane word: G10c PASSES AT THE MEASURED RADIUS.** The 105's HI radius assembled from the
committed record is `R_HI = 10.0 kpc` median, i.e. `k = R_out/rh = 3 R_HI/rh = 10.0` (16-84
6.7-13.9; 5-95 5.6-17.4). At that radius the G10c band-pass has **3,915 feasible `(q1,q2,n)`
points**, **AUC 1.000**, and the best-loss fit leaves the four words inside their lines: 105
**+0.015**, faint **-0.016**, gas-rich **+0.041**, all **+0.008**, rms **0.027 dex <= W3**.
At the record's own convention, `R_out = 3 rh` (k=3), the band-pass has **0 feasible** points
and the best 105 median is **-0.566** — the G10C_FIRST result reproduced. The anomaly is a
**radius-convention artefact**: the committed chain's `3 rh` is `1.03 R_HI`, not `3 R_HI`
(G10C_DISP's own median `3 rh = 1.56 R50,HI` and `R50,HI/R_HI = 0.665`). The record's gate
word is **not changed** by this lane (standing rule); a direct per-object `R_HI` is the
promotion criterion, and section 7 specifies it.

TEST lane, not blind. Adopts nothing. Changes no gate word. `kappa = 1/2` and `5.41` remain
FITTED; not theory closed. Footings canonical/alt, never pooled. No network. Every input is a
read-only on-disk file; the two external-data caveats are stated in section 1.

Run:
```
python3 -B rhi_assemble.py                  # ~0.3 s; rhi_table.csv, targets_105.csv,
                                            # targets_frida_cal.csv, assembly.json
python3 -B rhi_measure.py                   # ~12 s; numbers.json, q_table.csv, rhi_measure.out
python3 -B rhi_measure.py --mutate          # plants R_out = 3 rh; exit 1 (the pass disappears)
```

---

## 0. The answer in one table

| route (committed data) | R_HI median [kpc] | k median | q(105) median | AUC vs faint | feasible | MC pass |
|---|---|---|---|---|---|---|
| record convention `3 rh` (k=3) | 9.0 (=3rh) | **3.00** | 1.729 | 0.714 | **0** | 0.000 |
| A. Wang+2016, raw (no calibration) | 8.70 | **8.70** | 0.210 | 1.000 | 3,043 | 0.278 |
| A. Wang+2016 / 0.869 (FRIDA-calibrated) | **10.02** | **10.02** | **0.158** | 1.000 | **3,915** | **0.338** |
| B. SPARC `RHI/Reff` (median 3.99) | — | **11.96** | 0.108 | 1.000 | 5,346 | 0.661 |
| C. resolved subsample (8-18 kpc, five HUDs) | 10.5 (mid) | **10.54** | — | — | — | — |
| upper bound: flat disc `Sigma=1` | 17.04 | 17.00 | 0.055 | 1.000 | 7,417 | 0.342 |

The three defensible routes land at **k = 10.0-12.0**; the raw relation at 8.7; the flat-disc
upper bound at 17.0. Every one of them passes the band-pass. The only failing radius is the
record's `3 rh`, which the record itself shows is about **one** HI radius.

*MC-pass footnote:* route A and the top-hat use the assembly q error (median 0.161 dex);
route B uses the record's k=3 q error (median 0.226 dex), the G10C_FIRST convention for the
constant-k table; route C is a range check, not a band-pass row.

---

## 1. What the record has, and what it does not

**It has no measured `R_HI` column for the 105.**

* `real_research/data/alfalfa_huds_leisman2017.tsv` (the 105 HUDs, J/ApJ/842/133 table 1) carries
  `AGC, RAJ2000, DEJ2000, cz, W50, e_W50, SdV, e_SdV, Dist, logMHI, e_logMHI, mug0, e_mug0, rh,
  e_rh, gMAG, e_gMAG, g-r, e_g-r, Ag, Ar, Set`. There is no HI radius, no HI size, no profile.
* `real_research/data/alfalfa_a100_haynes2018.tsv` (the A100 parent catalogue) carries
  `AGC, Vhel, W50, W20, HIflux, e_HIflux, SNR, rms, Dist, e_Dist, logMHI, e_logMHI, HI`. No radius.
* ALFALFA's beam is `3.3' x 3.8'` FWHM (G10C_DISP section 5). At the 105's 29-120 Mpc the
  assembled `R_HI` subtends **5.2-133.7 arcsec, median 25.8 arcsec**: unresolved-to-marginal
  (`R_HI/sigma_beam` median 0.27, max 0.45, G10C_DISP). The single-dish survey cannot measure
  the radius. This is why the record has none.

**It has three committed handles on the radius.**

1. **The Wang+2016 HI size-mass relation at `Sigma_HI = 1 Msun/pc^2`**, in the exact form used by
   the committed HIW1 forward model (`closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py`,
   `hud_R50HI`, line 183):
   `R_HI = 0.5 * 10**(0.506 * logMHI - 3.293) kpc` (the 0.5 converts the relation's HI diameter
   to a radius). HIW1 applies it to all 105 HUDs; G10C_DISP uses the same assembly.
2. **The 12 FRIDA I UDGs with measured `R_HI`**, Table 2 transcribed row for row in the tracked
   `hiw1.py` lines 48-55 (`T2`): `R_HI` 4.5-19.0 kpc at `M_HI` 2.0e8-3.6e9 Msun. This is the
   calibration set for route A, independent of the 105.
3. **SPARC Table 1's `RHI` (radius at 1 Msun/pc^2) and `Reff` (3.6 micron effective radius)**, in
   `real_research/data/SPARC_Lelli2016c.mrt`, on the committed 153-row chain. `RHI/Reff` is a
   measured ratio, no fit.

**It has a resolved subsample.** Mancera Pina+2019 (arXiv:1909.01363) observed nine HUDs with the
VLA (programs 14B-243, 17A-210; PI Leisman) and the WSRT (R13B/001; PI Adams). The names and
programs are in the tracked `hiw1_resolved.py`; the paper states the HI emission of its six-galaxy
kinematic sample extends to **8-18 kpc**. Eight of the nine observed HUDs are in the 105; the
sixth kinematic galaxy, AGC 114905, is one of the twelve FRIDA-excluded objects.

*Provenance caveat:* the `sample62.tex` source is on disk at
`_external_data/hiw1/mp2019/` (downloaded by the committed HIW1 lane, cited in its RESULT), but it
is not git-tracked. The 8-18 kpc sentence and the VLA/WSRT program IDs are read from it at run
time with a provenance check; if the file or the sentence is missing, `rhi_assemble.py` exits.
The FRIDA `T2` table and the Wang+2016 formula are in the tracked `hiw1.py`.

**The convention, exactly.** The committed chain (UDP1 -> HIW1 -> G10C_KEY) sets
`R_out = 3 * rh` (`keydata.py` line 68), where `rh` is the Leisman g-band half-light radius.
G10C_FIRST calls this "the record's 3 rh" and the brief calls the intended radius "3 R_HI". They
are not the same: G10C_DISP's own numbers give `median 3 rh = 1.56 R50,HI` and
`R50,HI/R_HI = 0.665`, hence

```
3 rh = 1.555 * 0.665 * R_HI = 1.034 R_HI          (the committed relation; 1.5549 reproduced here)
3 R_HI = 2.90 * (3 rh) = 8.7 rh                    (the brief's radius at the same median relation)
```

The record's radius is **one** HI radius, not three. The brief's `3 R_HI` is ~8.7 rh, and the
measured k below is 10.0 because the FRIDA-calibrated radius is 15 % larger than the raw relation.

---

## 2. Route A: HI mass + surface density (the Wang+2016 relation, calibrated on 12 measured HI radii)

`R_HI(W16) = 0.5 * 10**(0.506 logMHI - 3.293) kpc`, with the 105's Leisman `logMHI`. The relation
is evaluated, not fitted. Its zero point is then checked on the 12 FRIDA UDGs whose `R_HI` is
measured:

| FRIDA UDG | M_HI [Msun] | R_HI(W16) [kpc] | R_HI(measured) [kpc] | W16/measured |
|---|---|---|---|---|
| AGC 103435 | 2.00e8 | 4.04 | 4.50 | 0.898 |
| AGC 114905 | 1.00e9 | 9.12 | 11.40 | 0.800 |
| AGC 121790 | 9.20e8 | 8.74 | 9.40 | 0.930 |
| AGC 189096 | 9.20e8 | 8.74 | 10.30 | 0.849 |
| AGC 198477 | 3.58e9 | 17.39 | 19.00 | 0.915 |
| AGC 198540 | 1.76e9 | 12.14 | 15.00 | 0.809 |
| AGC 219199 | 5.70e8 | 6.86 | 7.30 | 0.940 |
| AGC 226721 | 5.10e8 | 6.49 | 7.30 | 0.889 |
| AGC 238961 | 9.10e8 | 8.69 | 9.40 | 0.925 |
| AGC 238984 | 1.11e9 | 9.61 | 11.40 | 0.843 |
| AGC 242019 | 6.70e8 | 7.45 | 8.80 | 0.847 |
| AGC 258576 | 2.21e9 | 13.62 | 16.50 | 0.825 |

Ratios: **median 0.869, 16-84 0.822-0.926, range 0.800-0.940, scatter 0.024 dex** (n=12). The
relation is low by 13 % and tight; the one-factor correction `R_HI = R_HI(W16)/0.869` is a
calibration on independent measured HI radii, not a fit to G10c. The raw route is carried
alongside so the verdict never depends on the correction.

On the 105:

| quantity | min | 5 % | 16 % | median | 84 % | 95 % | max |
|---|---|---|---|---|---|---|---|
| `R_HI(W16)` [kpc] | 2.65 | 5.05 | 6.14 | **8.70** | 11.88 | 14.10 | 16.33 |
| `R_HI(cal)` [kpc] | 3.05 | 5.81 | 7.06 | **10.02** | 13.68 | 16.23 | 18.80 |
| `k(W16) = 3R_HI/rh` | 3.25 | 4.87 | 5.78 | **8.70** | 12.10 | 15.08 | 17.68 |
| `k(cal)` | 3.74 | 5.61 | 6.65 | **10.02** | 13.93 | 17.36 | 20.36 |

`k(cal)` in [10,18]: **45.7 %** of the 105; `>=8`: 64.8 %; `>=6`: 92.4 %. The calibrated median
lands exactly at **10.0 rh**, the lower edge of the brief's 10-18 window; the raw relation at 8.7.

**A rejected upper bound.** A flat disc at `Sigma_HI = 1 Msun/pc^2` throughout,
`R = sqrt(M_HI/(pi * 1 Msun/pc^2))`, gives `R_HI` 17.04 kpc median and k=17.00. It overestimates
the Wang+2016 radius by **x1.96**, and for the five MP2019 HUDs it predicts 16.8-23.0 kpc against
the measured 8-18 kpc. It is an upper bound, not the assembly; the band-pass passes at it too
(section 6), so the verdict does not depend on rejecting it.

---

## 3. Route B: the rh-R_HI relation from SPARC

SPARC's `RHI` is defined at `1 Msun/pc^2`; `Reff` is the 3.6 micron effective radius. On the
committed 153-row chain (Q<3, i>=30, outer three radii), 149 rows have both positive:

`RHI/Reff`: **median 3.986**, 16-84 **2.643-7.283**, 5-95 2.195-11.081, full range 1.00-18.41.

Hence `k = 3 * RHI/Reff`: **median 11.96**, 16-84 7.93-21.85. This is a measured relation in a
different population (spirals), applied to the 105's `rh`; it is a cross-check, not a measurement
of the 105. It sits inside the brief's 10-18 window and the band-pass at k=12 has 5,346 feasible
points (G10C_FIRST's committed value, reproduced).

---

## 4. Route C: the resolved subsample

MP2019 observed nine HUDs. Eight are in the 105:

| HUD | rh [kpc] | logMHI | R_HI(W16) [kpc] | R_HI(cal) [kpc] | k at 8-18 kpc | k_cal |
|---|---|---|---|---|---|---|
| AGC 122966 | 7.4 | 9.00 | 9.1 | 10.5 | 3.24-7.30 | 4.26 |
| AGC 219533 | 3.7 | 9.22 | 11.8 | 13.6 | 6.49-14.59 | 11.00 |
| AGC 248945 | 2.9 | 9.01 | 9.2 | 10.6 | 8.28-18.62 | 10.99 |
| AGC 334315 | 4.2 | 9.15 | 10.9 | 12.5 | 5.71-12.86 | 8.93 |
| AGC 749290 | 3.3 | 8.95 | 8.6 | 9.9 | 7.27-16.36 | 9.00 |
| AGC 238764 | 4.3 | 9.07 | 9.9 | 11.4 | observed; excluded from the kinematic statement | 7.95 |
| AGC 749251 | 3.3 | 9.04 | 9.6 | 11.0 | observed; excluded | 10.00 |
| AGC 748738 | 1.9 | 8.61 | 5.8 | 6.7 | observed; excluded | 10.52 |

The 8-18 kpc sentence applies to the six-galaxy kinematic sample. Of those six, five are in the
105 (AGC 114905 is FRIDA). For the five: the implied k spans **3.24-18.62**, **median midpoint
10.54**, **median calibrated k 9.00**; four of the five ranges overlap [8,18] and four of five
overlap [10,18] -- AGC 122966, with the largest stellar radius (rh 7.4 kpc), sits at 3.2-7.3.
The assembled `R_HI(cal)` for those five is 9.9-13.6 kpc, inside the measured 8-18 kpc
range. This is the direct empirical check on route A: the assembly's radius for the only HUDs
with resolved HI data sits inside their measured extent, far inside the factor 3.7 the
measurement needs.

The three observed-but-kinematically-excluded HUDs (238764, 749251, 748738) are listed for the
target ledger but are not used to calibrate the radius; their extents are not in the quoted
sentence.

---

## 5. The measured k

| route | k median | 16-84 | 5-95 | how |
|---|---|---|---|---|
| record `3 rh` | 3.00 | — | — | committed chain, `keydata.py` line 68 |
| A raw W16 | 8.70 | 5.78-12.10 | 4.87-15.08 | `R_HI = 0.5*10**(0.506 logMHI-3.293)` |
| A calibrated | **10.02** | **6.65-13.93** | **5.61-17.36** | W16 / 0.869 (12 FRIDA measured) |
| B SPARC ratio | 11.96 | 7.93-21.85 | 6.59-33.24 | 3 x median `RHI/Reff` = 3.986 |
| C resolved (five) | 10.54 | 3.24-18.62 (range) | — | 8-18 kpc measured extent |
| top-hat `Sigma=1` | 17.00 | 9.56-29.40 | — | flat disc; upper bound |

The measured k is **10.0** (calibrated assembly), **10.5** (resolved subsample), **12.0** (SPARC
relation), **8.7** (raw relation). The brief's 10-18 window is bracketed; the raw relation is
0.06 dex below its lower edge, the calibrated assembly on it. The scatter is real: the 105's
`R_HI/rh` has a 16-84 spread of 0.32 dex and a full range of 0.74 dex, so individual objects run
from ~4 to ~20 rh even at the same relation.

---

## 6. The band-pass at the measured k

The band-pass, the grid, the four words, the CIs and W3 are G10C_FIRST's, unchanged. No parameter
is tuned here; the only thing that changes between rows is the radius (hence q).

`q = g_self/g_ext` with `g_self = G(M_star + 1.33 M_HI)/R_out^2`, `g_ext = 0.015 a0`;
`q(105)` median at the calibrated radius is **0.158**, at the raw W16 radius 0.210, at k=3
1.729, at k=10 0.156, at k=12 0.108, at k=18 0.048. The brief's illustrative `q_105 = 0.05-0.15`
corresponds to k=12-18 (G10C_FIRST); the measured q is 0.158-0.210, just above that window, and
the brief's `q1 = 0.16` is within 1 % of the calibrated median. The brief's band and the measured
radius agree to the accuracy of the illustration.

| route | k | q(105) med | AUC | feasible | best-loss `(q1,q2,n)` | 105 | faint | gas-rich | all | rms |
|---|---|---|---|---|---|---|---|---|---|---|
| record 3 rh | 3.00 | 1.729 | 0.714 | **0** | (2.041, 311.8, 32) | +0.011 | -0.013 | +0.097 | +0.017 | 0.281 |
| W16 per row | 8.70 | 0.210 | 1.000 | 3,043 | (0.604, 3000, 2) | -0.026 | -0.007 | +0.044 | +0.011 | 0.0325 |
| **calibrated per row** | **10.02** | **0.158** | **1.000** | **3,915** | **(0.535, 3000, 2)** | **+0.015** | **-0.016** | **+0.041** | **+0.008** | **0.0266** |
| top-hat per row | 17.00 | 0.055 | 1.000 | 7,417 | (0.179, 49.9, 2) | +0.006 | -0.066 | +0.020 | +0.005 | 0.0281 |

The CIs are: all (-0.034, +0.031), faint (-0.235, +0.032), gas-rich (-0.078, +0.084); W3 =
0.0344 dex; the 105 line is -0.10. The best-loss point already satisfies all four words in the
calibrated route (rms 0.0266 < 0.0344). The canonical zero-median fit (`q2 = 1e6`, `n = 32`,
`q1` bisected) gives q1 = 0.1776, 105 0.000, faint -0.0685, rms 0.000 at the same radius.

**Constant-k comparison** (q = `y/FEXT (3/k)^2`, the record's k=3 q errors for the MC, so this
is apples to apples with G10C_FIRST's k-table):

| k | q(105) med | AUC | feasible | canonical q1 | MC pass (4,000 draws) | G10C_FIRST (800 draws) |
|---|---|---|---|---|---|---|
| 8 | 0.243 | 0.998 | 2,651 | 0.2862 | 0.395 | 0.3575 |
| 10 | 0.156 | 1.000 | 4,155 | 0.1832 | 0.600 | 0.571 |
| 12 | 0.108 | 1.000 | 5,346 | 0.1272 | 0.661 | 0.6425 |

The per-row routes use the assembly q error (median **0.161 dex**, 5-95 0.152-0.188): the
band-pass MC pass is **0.338** at the calibrated per-row k, 0.278 at the raw W16 k, 0.342 at the
top-hat k. The constant k=10 with the same assembly error gives 0.757; with the record's k=3 q
error it gives 0.600. The difference is real: the per-row `R_HI` spreads the 105's q values across
the sharp edge, and the band-pass is a median-of-bimodal diagnostic, so the pass is central but
not razor-thin. It is at the same robustness as G10C_FIRST's k=8 row (36 %), below k=10-12
(57-66 %), and far above k=3 (0 %).

**The q precision.** The assembly's q error is 0.161 dex median, which meets the 0.17 dex
requirement. At k=3 the record's q error is 0.226 dex (my recomputation with each row's
`e_logMHI`; G10C_FIRST quotes 0.234 with the central 0.10), dominated by the g_ext 0.15. The
assembly is *better*, because `q ~ M_b/R_HI^2` and `R_HI ~ M_HI^0.506` makes the M_HI error
partly cancel: `d ln q = f_s d ln M_star + (f_g - 1.012) d ln M_HI`. The 0.15 dex g_ext is a
common field factor, so it moves all q together and is absorbed by q1; the per-row MC above
treats it as per-row, the conservative choice.

**The pass boundary.** At k=5 the G10C_FIRST scan has 38 feasible points and MC 0.1 %; at k=6,
925 and 5 %; at k=8, 2,651 and 36-40 % (G10C_FIRST's 800-draw value 0.3575; 0.395 in my
4,000-draw rerun). The boundary is k ~ 5-6, not 10. The measured k = 10.0 is well above it. The
anomaly stands only if `R_HI < ~2 rh`, which no committed assembly gives.

---

## 7. The exact measurement needed

**The specification (the brief's).** A per-object `R_HI` at `Sigma_HI = 1 Msun/pc^2` (or an
equivalent HI extent) to **<= 0.57 dex (factor 3.7)**, and **q to <= 0.17 dex**. The 0.57 dex is
the brief's stated radius precision, adopted here as the acceptance line and not re-derived; the
0.17 dex is the 105-vs-faint q separation at the record's radius (0.18 dex). The two conventions
differ by 2.9x in radius (`3 rh` to `3 R_HI` = 8.7 rh); the brief's factor-3.7 line is adopted as
the acceptance precision, not re-derived. The assembly already meets both
requirements: its `R_HI` residual against the 12 measured FRIDA radii is 0.024 dex (range
0.80-0.94), and the M_HI error adds 0.025-0.10 dex, for a total of ~0.03-0.12 dex; its q error
is 0.161 dex. What it does not do is measure each of the 105 individually: it is a relation
applied to measured M_HI, validated on 12 UDGs and 5 resolved HUDs, not 105 direct measurements.

**What is already measured.** ALFALFA (Arecibo Legacy Fast ALFA; Haynes+2018 A100; Leisman+2017
HUDs) detected all 105 and measures `M_HI` and `W50`; its 3.3' x 3.8' beam cannot measure `R_HI`
(the discs are unresolved: `R_HI/sigma_beam` median 0.27, max 0.45). The resolved HI sizes come
from interferometry: **VLA programs 14B-243 and 17A-210 (PI Leisman)** and **WSRT R13B/001 (PI
Adams)**, published in **Mancera Pina+2019** for nine HUDs, of which eight are in the 105
(122966, 219533, 248945, 334315, 749290, 238764, 749251, 748738). Those eight are the measured
part of the sample; their HI extents (8-18 kpc for the five in the kinematic sample) are what
calibrate the assembly.

**What remains.** The other **97 AGCs** have no resolved `R_HI`. They need an L-band survey at
**~10-15 arcsec** (the median assembled `R_HI` is 25.8 arcsec, range 5.2-133.7 arcsec at 29-120
Mpc): the VLA in C/D array, MeerKAT, or the GMRT at 1.4 GHz, with short baselines to recover the
extended HI. The target list, with RA/Dec, `rh`, `logMHI`, assembled `R_HI`, k and the resolved
flag, is `targets_105.csv`. The 105 AGCs:

```
322019 103796 113790 114943 113949 122966 749376 749290 198452 749401 198596 193841
208769 238764 232008 249428 749488 258471 257918 253920 749352 268200 749366 111947
219533 334315 310858 748702 321215 322320 321442 333357 748738 333366 333375 333549
333298 333410 333214 332328 103797 748801 114882 748816 122791 123953 749251 174593
188768 189167 182467 198563 193800 193798 205072 208764 749425 215277 749196 219672
219150 215141 219493 227957 223760 229110 227878 233778 233610 238692 239040 233836
239133 239062 238636 243835 249569 248937 248981 249542 749343 749368 748765 102907
102791 103857 114607 123863 749388 749279 193833 208759 215283 219487 219247 215218
229376 223555 226136 248887 749329 248945 258600 223471 253921
```

The eight already observed are flagged in `rhi_table.csv` and `targets_105.csv`.

---

## 8. Checks and the mutant

| check | result |
|---|---|
| K0 baselines reproduced | 105 median **-0.6466** (the committed HIW1 table is 4-decimal), SPARC all **-0.003098**, faint **-0.068458**; G10C_FIRST's k=3 row reproduced: **0 feasible**, best 105 **-0.566**, AUC **0.714** |
| K1 the committed x relation | `median 3rh/R50,HI = 1.5549`; G10C_DISP prints 1.56; with `R50,HI/R_HI = 0.665`, `3 rh = 1.034 R_HI` |
| K2 SPARC ratio | `RHI/Reff` median **3.9856** on 149 valid rows of the committed 153-row chain |
| K3 FRIDA calibration | `W16/measured` median **0.8687** (16-84 0.822-0.926), scatter 0.024 dex, n=12 |
| K4 resolved membership | 8 of the 9 MP2019 HUDs in the 105; AGC 114905 is FRIDA-excluded; five of the six kinematic HUDs in the 105 |
| K5 the measured radius | k=10.02 [6.65, 13.93] 16-84; 45.7 % of rows in [10,18]; 92.4 % >= 6 |
| MUTATE | `--mutate` plants `R_out = 3 rh`; the primary route flips to **0 feasible, best 105 -0.566**; exit 1 (the pass disappears) |

The mutant is a harness check, not a data result: it shows that the pass depends on the radius,
not on the code path.

---

## 9. What is proven, assumed, and not covered

**Proven on committed inputs (by the run):**
* the 105's `R_HI(W16)` and calibrated `R_HI`, and the k distributions (section 2);
* the SPARC `RHI/Reff` distribution and its k (section 3);
* the resolved-subsample k ranges and the five-HUD medians (section 4);
* the convention arithmetic `3 rh = 1.034 R_HI` from G10C_DISP's committed numbers (section 1);
* the band-pass numbers at k=3, 8, 10, 12 and at the three assembled per-row radii (section 6);
* the q error 0.161 dex and the k=3 baseline 0.226 dex (section 6);
* the eight resolved AGCs and the 105-target list.

**Assumed:**
* the Wang+2016 relation applies to the 105. It is validated on the 12 FRIDA UDGs to 0.024 dex,
  but those are not the 105; the five resolved HUDs agree at 10-20 %. The raw (uncorrected)
  route is carried so the pass does not depend on the calibration.
* the MP2019 8-18 kpc range is a population statement for the six kinematic galaxies, not a
  per-object measurement; it is applied to the five in the 105 as a range.
* the committed q chain's assumptions: `M_b = M_star + 1.33 M_HI`, MLR 0.77, point-mass
  self-gravity at `R_out`, `g_ext = 0.015 a0` (0.010-0.020), `L_ext = 4 Mpc/h` for q_T.
* the FRIDA `T2` table and the Wang+2016 formula are the committed HIW1 transcriptions; the
  MP2019 source is the on-disk arXiv source, not git-tracked (flagged in section 1).

**Not covered:**
* no direct per-object `R_HI` for 97 of the 105; the assembly is a relation, not a measurement.
* the Wang+2016 intrinsic scatter beyond the 12 FRIDA objects is not on the record; the
  calibration is a median ratio with a 0.024 dex scatter, not a full error model.
* no derivation of `q1, q2, n`; the band-pass remains a phenomenological diagnostic.
* the band-pass's central pass is robust in 34 % of the per-row q-error draws (0.16 dex); the
  constant-k=10 route gives 60-76 %. The diagnostic is median-of-bimodal at its own edge; a
  direct q to 0.17 dex does not by itself make it robust.
* no re-grade of G10c; no gate word changes. `kappa = 1/2` and `5.41` remain FITTED. Footings
  never pooled.

---

## 10. Files

`rhi_assemble.py`, `assembly.json`, `rhi_table.csv` (105 rows), `targets_105.csv`,
`targets_frida_cal.csv` (12 rows); `rhi_measure.py`, `numbers.json`, `q_table.csv`,
`rhi_measure.out`; the mutant `numbers_MUTATE.json`, `q_table_MUTATE.csv`,
`rhi_measure_MUTATE.out`; the run logs `run_assemble.log`, `run_main.log`, `run_mutate.log`;
this `REPORT.md`.

The record's G10c word is unchanged. The lane word is **PASS AT THE MEASURED RADIUS**: the
committed data put the 105 at `R_HI = 10.0 kpc` (~10 rh, not 3 rh), and the band-pass passes
there with 3,915 feasible points, AUC 1.000 and all four words inside their lines. The anomaly
at `3 rh` is the record's radius convention, not the 105's data. Adopts nothing; changes no gate
word; `kappa = 1/2` and `5.41` FITTED; footings never pooled.
