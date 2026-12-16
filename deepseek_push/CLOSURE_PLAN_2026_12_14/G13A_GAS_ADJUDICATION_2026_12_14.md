# G13a GAS ADJUDICATION — 2026-12-14 (information only)

Companion to `DATA_ASSUMPTION_AUDIT_2026_12_14.md`. This note adds one new cross-check on
G13a's gas normalisation and lays out what the FAILS rests on. No gate word moves; no criterion
is re-registered. Reproduce: `python3 -B g13a_gas_check.py` (capture `g13a_gas_check.out`).

## 1. What the record's G13a word rests on

G13a = ZN4's G-OUT-M3: Z = (meas - pred)/s on the outer shear band (1.42-3 Mpc) of the
heaviest catalogue-MGAS500 tercile (109 clusters). The prediction scales with the gas mass:
about **27 in Z per dex** (ZN4 cells: gas +0.005 -> Z +4.408/+4.074; +0.111 -> +1.532/+1.342).
The record's gas is `eRASS1 catalogue MGAS500 x 10^0.005`, where +0.005 +- 0.017 is GS4's
pointed-gas offset (45 clusters, 4 in the lensing sample). **Passing needs about +0.094 dex.**

## 2. What GS4's own table says (rebuild_2026_10_22/GS4_pointed_gas_offset/gs4_matched.csv)

- 45 unique clusters, median d = +0.005 +- 0.017, **rms 0.177 dex**; M3 (by M500) 35 rows,
  median +0.008, rms 0.115.
- **Only 2 of the 35 M3 rows are profile reads (X-COP): +0.122.** The other 33 are
  single-aperture pointed masses slope-converted to eRASS1's R500 with **s = 1.19** (X-COP's
  local 0.8-1.25 R500 slope): median +0.005, rms 0.116.
- X-COP at its own R500 reads +0.090; the other catalogues' own-radius values scatter from
  +0.085 (Eckert+16) to -0.165 (Croston+08), median -0.087. The conversion (+0.09) is what
  lifts the median to zero.
- So the record's +0.005 is the median of 33 single-aperture, slope-converted rows; the only
  profile-read catalogue in the table reads **+0.122**.

## 3. Two independent profile-read routes both read about +0.12

- **RAW13 (2026-12-09)**: gas rebuilt from the raw eRASS1 DR1 photons of the 326 clusters
  (110 tiles): d = lg(raw / catalogue) = M1 +0.186, M2 +0.128, **M3 +0.116 +- 0.006**; the same
  route on X-COP's XMM gas reads +0.010. Graded through ZN4's own grader (V1, record slope):
  **G-OUT-M3 Z = +1.32 / +1.14** (f* 0.034, h 0.672/0.686) — under the line Z <= 2. Frozen word
  NOT EVALUABLE (K1 plant recovers d but not the outer slope; the slope is not the lever:
  V2 still +4.26). One sweep crosses: line+free-bound at f_nf = 0.45 -> d +0.074 -> Z
  +2.35/+2.11.
- **New check (this note)**: the 3 X-COP clusters that carry a MATCH_NAME in the eRASS1
  catalogue (A1644, A3158, A3266): catalogue MGAS500 vs X-COP's cumulative XMM MGAS
  interpolated at the catalogue's own R500 (same physical radius):

  | cluster | z | kT | R500 cat / X-COP (kpc) | cat MGAS500 | X-COP MGAS at cat R500 | log10(cat/XCOP) |
  |---|---|---|---|---|---|---|
  | A1644 | 0.0464 | 3.92 | 1091 / 1054 | 3.393e13 | 4.668e13 | **-0.139** |
  | A3158 | 0.0587 | 4.67 | 1216 / 1123 | 5.319e13 | 6.793e13 | **-0.106** |
  | A3266 | 0.0591 | 6.18 | 1248 / 1430 | 9.001e13 | 1.004e14 | **-0.047** |

  Median log10(cat/XCOP) = **-0.106** (XMM gas higher by ~+0.106). Consistent with GS4's own
  X-COP row (+0.122) and with RAW13's raw route (+0.116).

## 4. What this means for the word

- The three readings of the M3 gas normalisation: **+0.005** (record; median of 33
  slope-converted single-aperture rows, rms 0.116), **+0.116** (raw eRASS1 photons),
  **+0.122** (X-COP profile read at eRASS1's R500).
- At +0.116 the frozen ZN4 line reads **Z = +1.32/+1.14 -> under 2 (PASS)**; at +0.005 it reads
  +4.41/+4.07 (FAILS). The line is at +0.094.
- **G13a's FAILS is therefore carried by one contested external number**: the pointed-gas
  normalisation. It is not a clean theory failure: the record's own raw-photon route and the
  only profile-read pointed catalogue both sit at the value that passes.
- Caveats that keep this an open dispute, not a pass: RAW13's K1 fails on the outer slope (not
  the lever); RAW13 is FRAGILE to f_nf = 0.45; the pointed catalogues disagree with each other
  at rms 0.165-0.177 dex; GS4's tercile is by M500 while G13a's is by catalogue MGAS500; and
  the record's rule is that a word moves only by a measurement/analysis correction or a
  criterion re-registration committed before the number.

## 5. The two honest routes to a decided G13a

1. **A new blind measurement** of the M3 gas normalisation that is not slope-converted:
   pointed XMM/Chandra profile reads for a sample drawn from the 109 M3 clusters (the X-COP
   subset is 2-3 clusters), or an APEC-emissivity rerun of the raw-photon route (the f_nf 0.45
   bracket is the crossing item). Pre-register the rule first.
2. **An owner decision** (dated) adopting the raw-photon gas normalisation (RAW13 V1) or the
   profile-read normalisation as the record's gas scale; G13a would then read Z = +1.32/+1.14
   (PASS on the frozen ZN4 line, FRAGILE to f_nf 0.45) on KiDS-1000, and the Legacy shear
   (KLC1: +3.663/+3.379 with the record gas) has not been regraded with the raw gas.

## Addendum (2026-12-14, same day): RAW13b exists — the APEC reading

After this note was first committed, the successor lane `closure_2026_12_09/RAW13b_g13a_slope_and_emissivity`
was read. It replaces the f_nf bracket with an AtomDB 3.1.3 APEC band emissivity and a PSF /
own-source forward model. Its reading: M3 d = +0.094 +- 0.006 (not +0.116; the real line
emission is larger than the 0.20 bracket) and, graded V1/PRIMARY: Z +2.069/+1.852 (f* 0.034),
+1.733/+1.534 (f* 0.0615). Its word: NOT EVALUABLE (K1 slope plant fails — depth limit) and
FRAGILE (five items cross on KiDS-1000: s+1sigma, abundance 0.5, ARF x1.1, N_H 1e20, clumping 1.5).
Corrected statement: with real APEC the raw-gas reading is d_M3 = +0.094 +- 0.006, right at the
+0.094 line; Z ~ +2.07/+1.85 on KiDS-1000 (borderline), and +1.26/+1.55 on the Legacy shear
combined with the raw gas (G13A_LEGACY_RAWGAS). The "+0.116 -> Z +1.32/+1.14" line above is the
f_nf 0.20 bracket reading, superseded by RAW13b's APEC reading.

## Addendum 2 (2026-12-14): X-COP coverage extended to 5 M3 clusters — median -0.099

`g13a_gas_check_xcop12.py` / `.out`: all 12 X-COP clusters matched to the eRASS1 primary catalogue
by position (< 3 arcmin) and redshift (|dz| < 0.02). Five match, and all five are M3 by
MGAS500 (A644 6.72e13, A1644 3.39e13, A3158 5.32e13, A3266 9.00e13, ZW1215 6.28e13):
log10(cat/XCOP) at the catalogue R500 = -0.099 / -0.139 / -0.106 / -0.047 / -0.074
(median **-0.099**, rms 0.031; at X-COP's own R500 median -0.111). The other seven X-COP
clusters (A85, A1795, A2029, A2142, A2255, A2319, RXC1825) are not in the primary catalogue.
Three independent readings of the M3 gas correction now agree: raw eRASS1 photons with APEC
**+0.094 +- 0.006** (RAW13b), 5 X-COP profiles **+0.099** (this check), GS4's 2 profile-read
X-COP rows **+0.122**. The record's +0.005 remains the median of 33 slope-converted
single-aperture rows.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
