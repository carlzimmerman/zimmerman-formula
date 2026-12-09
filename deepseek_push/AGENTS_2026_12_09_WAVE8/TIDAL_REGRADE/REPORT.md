# TIDAL_REGRADE — the compact-support edge re-graded: the 11/4/2 does not obtain; the G1 debt is traded for the seven-bin debt

**Lane word (information, not a gate word): THE COMPACT-SUPPORT EDGE DOES NOT BUY THE PASS.** The edge zeroes the
local S-prime residual at 1 AU exactly, but the solar quadrupole is not that number — it is the l = 2 integral of
S'(T) over the shell at r_s, and the edge only reduces it from 0.772 to 0.537 × Park (canonical). At the T* where
G1 and G2 both pass the seven DR4 bins fail, bin 3 (5-7 kAU) at +2.3σ; at the T* where the bins pass, G1 reads
1.30 / 1.28 × Park. The two T* intervals are disjoint by a factor **1.44 (canonical) / 1.41 (alt)**. The G2
carrier row is at the estimator's 0.90 floor at every scanned T*, and G6's central Pal-4 cell stays NEWTON
PREFERRED. The record stays **10 / 5 / 2**. No gate word is changed here; kappa = 1/2 and 5.41 remain FITTED;
footings are never pooled; no network; every input is a committed file read read-only.

Run: `tr_shape.py`, `tr_bins.py`, `tr_g1.py`, `tr_fit.py`, `tr_g2.py`, `tr_cross.py`, `tr_nscan.py`,
`tr_numbers.py` (or `./run_all.sh`). Files: `REPORT.md`, `numbers.json`, the eight scripts and their
`*.json` / `*.out` / `*.log`.

---

## 0. What was graded, and against what

The TSS1/TWR1 tidal template is A4's `S_pow(T) = 1/(1 + (T/T*)^n)` with `n = 0.7` FITTED, `T*` FITTED. SYNTH2's
compact-support edge is the one-parameter shape change `S_exp(T) = exp(-(T/T*)^n)`, so that
`S·(T/T*)^n = x^n e^{-x^n} → 0` instead of `→ 1`. Nothing else changes: same per-pair tide
`T = 2 G Mt / r3d^3 + T_host`, same ARA6 population (716,117 pairs), same sepbins harness, same chi2, same CW1
estimator.

The acceptance this lane was given: G2 in the Arm A band (1.1614-1.1814 canonical), G1 <= Park (5.2e-27 s^-2),
G6's Pal-4 word, and the seven bins inside their CIs. The table below reads each item at its own best T*, then
asks whether one T* carries all four.

| item | canonical | alt | one T*? |
|---|---|---|---|
| **G1 <= Park** | T* <= **8.1746e-26** (total 1.0000 = template 0.1526 + S' 0.8474 × Park) | T* <= **6.823e-26** (0.1388 + 0.8612) | — |
| **seven bins in their 95 % CIs** | T* >= **1.1763e-25** (bin 3, 6 kAU, crosses 1.96σ) | T* >= **9.4295e-26** (bin 3) | — |
| **G2 template in Arm A** | T* in **[5.6396e-26, 8.6216e-26]** | T* in **[below 4.217e-26, 6.6768e-26]** | — |
| **G2 carrier (template + S')** | **0.9000** (estimator floor) at all 11 scanned T* | **0.9000** at all 11 | no |
| **G6 Pal 4** | central **NEWTON PREFERRED** (+15.09), corner FORM B CONSISTENT (-0.92) | central +17.08, corner -0.62 | unchanged |
| **joint (G1 & G2 template & bins)** | **EMPTY**, gap **1.439×** | **EMPTY**, gap **1.412×** | **no** |

**Verdict. No single T\* satisfies the four conditions. The named failure is the seven DR4 bins against G1.**
At the closest joint point (T* = 8.1746e-26 canonical) G1 = 1.0000 × Park, G2 template = 1.179 (in band) and bin 3
reads +2.28σ at the neighbouring grid point 8.254e-26 (chi2 12.857, p 0.076); at T* = 1.1763e-25, where all seven
bins first sit inside their CIs, G1 = 1.3023 × Park (G2 template 1.1947, also above band). The gap is 0.158 dex
canonical and 0.149 dex alt. A second, independent failure sits beside it: the **G2 carrier row is at the 0.90
floor at every T*** (the compact edge does not remove the S' push at 20-30 kAU, where the DR4 signal lives), and a
third: **G6's central cell is NEWTON PREFERRED at every T*** (Pal 4 sits at S = 0.98-0.998, i.e. on the law).

---

## 1. The first kill: the edge's shape parameter and the S-prime residual at 1 AU

### 1.1 The shape parameter

| | power law | compact edge |
|---|---|---|
| n (A4, FITTED) | 0.7 | 0.7 |
| small-tide limit | S = 1 - u + O(u²) | S = 1 - u + O(u²) |
| 2 %-98 % width in T | **4.829 dex** | **3.261 dex** |
| 2 %-98 % width in r | 2.300 dex | 1.553 dex |
| max abs S' × T* | 0.1750 | 0.2575 |

The edge is **1.48× narrower** in T at the same n. That is the whole shape change, and it is a one-parameter
change (no new parameter). Its consequences have opposite signs: the narrower edge removes more of the screen's
inner tail (good for the solar template integral), and it removes the boost at 5-7 kAU (bad for DR4's bin 3).

### 1.2 The S-prime residual at 1 AU

`T(1 AU) = 2 G Msun / (1 AU)^3 = 7.930066e-14 s^-2`; `T/T* = 1.8804e12` at T* = 4.216965e-26; `u = (T/T*)^n =
3.9084e8` — identical on both footings (T_1AU and n do not carry a0).

| | S(T(1 AU)) | S'(T(1 AU)) [s²] | local push (dC/dr + 3C/r)/g_N |
|---|---|---|---|
| power law | 2.5586e-09 | **-2.258538e+04** | **-5.7469e-17** (canonical) / -6.9451e-17 (alt) |
| compact edge | 0.0 (underflow) | **0.0 exactly** | **0.0 exactly** |

So the edge does exactly what SYNTH2 said at 1 AU: `S'(T(1 AU))` is zero to double precision. **But that number
was never G1's.** The local push it produces is 5.7e-17 g_N — more than sixteen orders below unity. G1's S'
number is the
l = 2 quadrupole (RGT1's `tzz_sp`, TWA1 A1's integral), whose source peaks where `T ~ T*`, i.e. at the shell
`r_s = (2 G Msun / T*)^(1/3) = 12,343 AU` at A4's T* (7,167 AU at the canonical bins' best, 9,256 AU at the alt's).
At that shell `S'` is of order `n/(4T*)`, not of order zero.

| at T* = 4.216965e-26 | power law | compact edge |
|---|---|---|
| template quadrupole (RGT1 integral = the CW1 solver Q2) | 0.6567 / 0.7448 × Park | **0.0437 / 0.0559** × Park |
| S' quadrupole (`tzz_sp`) | 0.7717 / 0.8573 × Park | **0.5374 / 0.6174** × Park |
| total | 1.4284 / 1.6021 × Park | **0.5811 / 0.6733** × Park |

Control: the power-law row reproduces RGT1's stored G1 numbers to the fourth digit (0.6567, 0.7717, 1.4284
canonical; 0.7448, 0.8573, 1.6021 alt), and the template integral equals the S-patched solver's Q2 at every
scanned T* (e.g. 0.6756 vs 0.6756 at 2.371e-25).

**The first kill, stated.** The edge does not cancel G1's S' term; it reduces it by 30 % (0.772 → 0.537). The
factor-2.46 gain in G1 at fixed T* (1.428 → 0.581) is carried mostly by the *template* integral collapsing
(0.657 → 0.044), because the compact support removes the screen's inner tail. That gain is real but it is bought
with the boost at 5-7 kAU, and re-fitting T* to restore the bins (T* ≈ 1.2e-25) raises the S' shell term to
1.04-1.09 × Park on its own (1.0430 at 1.212e-25, 1.0886 at 1.334e-25). The shape parameter n = 0.7 is not free
(A4); the scan in §6 shows no n in [0.5, 2.0] closes the gap either.

---

## 2. The seven DR4 bins

Harness as TSS1: ARA6's committed population (716,117 pairs), `sepbins` and the no-offset chi2. Controls pass:
S = 1 gives **48.831 / 84.536** (the bare law), S = 0 gives **27.672** (Newton), the step at TWS1's points gives
**21.0627 / 23.3136** (TWS1's F1 exactly), and the power law at n 0.7, T* = 4.216965e-26 gives **8.1869 / 9.117**
(TSS1 addendum 1's 8.19 / 9.12).

DR4's registered bins: `[0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035]` ±
`[0.0164, 0.0155, 0.0254, 0.0280, 0.0401, 0.0643, 0.0839]` (2-3, 3-5, 5-7, 7-10, 10-15, 15-20, 20-30 kAU).

### 2.1 At the inherited point (A4: n 0.7, T* = 4.216965e-26)

| footing | template | z per bin | chi2 (p) |
|---|---|---|---|
| canonical | 0.0005 0.0032 0.0118 0.0333 0.0722 0.1090 0.1350 | +1.86 +1.67 **+2.72** +1.05 +0.01 -0.93 -0.37 | **15.783 (0.027)** |
| alt | 0.0006 0.0038 0.0144 0.0401 0.0877 0.1309 0.1629 | +1.85 +1.63 **+2.62** +0.81 -0.38 -1.27 -0.71 | **15.893 (0.026)** |

The binding bin is **3 (5-7 kAU)**, where the data read 0.0810 ± 0.0254 and the compact edge leaves 0.0118
(canonical) / 0.0144 (alt). The power law at the same T* reads 0.0366 (z -1.75): the edge is *worse* here, because
its 1.48× narrower transition has already removed the boost at 6 kAU (the mid-bin S is 2.38e-3 at A4 against
0.1453 at the bins' best).

### 2.2 At the chi2 minimum (the re-fitted T*)

| footing | T* | template | z | chi2 (p) | S at 2.5-25 kAU |
|---|---|---|---|---|---|
| canonical | **2.1544e-25** | 0.0031 0.0151 0.0488 0.0910 0.1261 0.1453 0.1562 | +1.70 +0.90 +1.27 -1.01 -1.33 -1.49 -0.63 | **10.729 (0.151)** | 5.4e-6, 0.011, 0.145, 0.395, 0.662, 0.816, 0.908 |
| alt | **1.0000e-25** | 0.0017 0.0089 0.0328 0.0749 0.1255 0.1591 0.1791 | +1.79 +1.30 +1.90 -0.44 -1.32 -1.71 -0.90 | **14.148 (0.049)** | 9.7e-10, 4.4e-4, 0.037, 0.204, 0.493, 0.706, 0.848 |

All seven bins are inside their 95 % CIs for **T\* ∈ [1.2115e-25, 4.6416e-25]** canonical (8 grid points) and
**[1.0000e-25, 1.7783e-25]** alt (4 points); the exact bin-3 crossings are **1.1763e-25** and **9.4295e-26**.
The chi2 <= 14.067 (p >= 0.05) interval is [6.813e-26, 6.813e-25] canonical and **empty on alt** (the alt
minimum is 14.148, p = 0.049, a hair under the chi2 line even though every bin is inside its own 95 % CI).

---

## 3. G1: the solar quadrupole

RGT1's two integrals with the shape swapped (template = the S-weighted `(ν-1)∇Φ·∇k` integral; S' = TWA1 A1's
double-divergence integral), 2401 radial points, range check 1e-3, plus the independent CW1/CQ1 S-patched solver.

| T* (s^-2) | template | S' | total × Park | total × Hees | solver Q2 × Park | worst planet |
|---|---|---|---|---|---|---|
| 4.216965e-26 | 0.0437 | 0.5374 | **0.5811** | 0.3358 | 0.0437 | 0 |
| 5.623e-26 | 0.0774 | 0.6651 | 0.7425 | 0.4290 | 0.0774 | 0 |
| 7.499e-26 | 0.1314 | 0.8044 | 0.9358 | 0.5407 | 0.1314 | 0 |
| **8.1746e-26** (crossing) | 0.1526 | 0.8474 | **1.0000** | 0.5778 | — | 0 |
| 1.000e-25 | 0.2126 | 0.9484 | 1.1610 | 0.6708 | 0.2126 | 0 |
| 1.334e-25 | 0.3275 | 1.0886 | 1.4160 | 0.8181 | 0.3275 | 0 |
| 1.778e-25 | 0.4810 | 1.2159 | 1.6969 | 0.9804 | 0.4810 | 0 |
| 2.371e-25 | 0.6756 | 1.3224 | 1.9979 | 1.1543 | 0.6756 | 0 |

(The template column is the solver's Q2 to the fourth digit at every point; the alt rows are in `tr_g1.out` and
`numbers.json`, with the same shape and the crossing at 6.823e-26: template 0.1388, S' 0.8612, total 1.0000.)

In s^-2: the total solar quadrupole is **3.022e-27 / 3.501e-27** at A4's T*, exactly **5.2e-27** at the crossing,
and **6.77e-27 / 6.64e-27** at the bins' all-CI edge (line Park 5.2e-27, Hees 9.0e-27).

- **G1 <= Park for T\* <= 8.1746e-26 canonical / 6.823e-26 alt.** At those points the S' term is 0.85-0.86 of the
  budget: the edge's zero at 1 AU is not what passes G1 — the shell integral is.
- **At the bins' all-CI edge** (1.1763e-25 canonical, 9.4295e-26 alt) G1 reads **1.3023 / 1.2765 × Park**
  (interpolated between the stored 1.1610 at 1e-25 and 1.3283 at 1.212e-25 canonical; 6.77e-27 / 6.64e-27 s^-2),
  i.e. 30 % / 28 % over Park and 24 % / 18 % under Hees. Hees is met; Park is not.
- **Cassini.** The template Q2 alone is 0.0437 × Park at A4 (2.27e-28 s^-2) and 0.3275 × Park at 1.334e-25; it
  crosses Park between 3.162e-25 (0.9105) and 4.217e-25 (1.1822). The S' quadrupole is what binds G1, not the
  template.
- **Planets.** The compact screen underflows at Earth/Mars/Saturn (T/T* = 3.7e11 / 1.0e11 / 4.2e8 at A4): the
  worst planet is 0.00e+00 of its line at every scanned T*. G3 is untouched.

---

## 4. G2: the Arm A band, template row and carrier row

TWR1's registered pipeline, its four PQ populations and its seeds. Controls exact: S = 1 → 1.14687 / 1.20687,
S = 0 → 0.99250 / 1.01312, the step at TWS1's point → 1.17875 / 1.22625. The power law at A4 reproduces TSS1's
1.1625 / 1.2181.

| T* (s^-2) | canonical template | alt template | canonical carrier | alt carrier |
|---|---|---|---|---|
| 4.216965e-26 | **1.1437** (below) | **1.2031** (in) | 0.9000 | 0.9000 |
| 5.623e-26 | 1.1612 (0.0002 below) | 1.2181 (in) | 0.9000 | 0.9000 |
| 7.499e-26 | **1.1762** (in) | 1.2325 (above) | 0.9000 | 0.9000 |
| 1.000e-25 | 1.1869 (above) | 1.2487 (above) | 0.9000 | 0.9000 |
| 1.212e-25 | 1.1962 (above) | 1.2575 (above) | 0.9000 | 0.9000 |
| 2.154e-25 | 1.2131 (above) | 1.2731 (above) | 0.9000 | 0.9000 |
| 4.642e-25 | 1.2162 (above) | 1.2869 (above) | 0.9000 | 0.9000 |

Band 1.1614-1.1814 canonical, 1.1917-1.2267 alt. The template row is in band only for **T\* ∈ [5.6396e-26,
8.6216e-26]** canonical (the interpolation edges) and **[below 4.217e-26, 6.6768e-26]** alt (the lowest scanned
point is already in band, so the lower edge is not resolved). At the bins' all-CI edge it is 1.1947 / 1.2454 — out
of band on both footings.

**The carrier row.** Adding RGT1's local S' push to the per-pair gamma returns **0.9000 at every one of the 11
scanned T\*, both footings** — the estimator's floor. The reason is visible in the S' profile: the compact edge
zeroes S' where `u >> 1` (at 5 kAU it is 0.014× the power law's) but at 20-30 kAU `u = 0.21-0.48` and |S'| is
**1.356× the power law's at 20 kAU (1.184× at 30 kAU)**. The DR4 signal lives exactly at 20-30 kAU, so the edge
makes the carrier row *worse* where it matters. On the record's own grading (RGT1: G2 stays FAILS on the carrier)
**G2 does not move** under the compact edge at any T*.

---

## 5. Pal 4 and G6

The compact screen leaves Pal 4 on the law: at the bins' best T*, S(Pal 4) = **0.99824-0.99340** (canonical) /
**0.99699-0.98874** (alt) across the band 2.512e-29 … 1.660e-28 s^-2; at A4 it is 0.99449-0.97948. P4R1's cells
therefore read exactly as TWR1 recorded them:

| footing | central cell | justified corner | lane word |
|---|---|---|---|
| canonical | Δ **+15.09**, p 0.000, **NEWTON PREFERRED** | Δ -0.92, p 0.325, FORM B CONSISTENT | NOT ROBUST |
| alt | Δ **+17.08**, p 0.000, **NEWTON PREFERRED** | Δ -0.62, p 0.253, FORM B CONSISTENT | NOT ROBUST |

With the carrier's field-change bound (RGT1's δ) the central cell is still rejected: δ = 0.0097 at 2.371e-25
canonical gives Δ >= **+14.61**; alt δ = 0.0211 at 1e-25 gives Δ >= **+15.93** (line +3.84). At A4's point the
bound is RGT1's own +13.48 / +14.98. **G6's Pal-4 word is the corner's FORM B CONSISTENT only; the central cell is
NEWTON PREFERRED at every T*.** The compact edge changes nothing about Pal 4 — its central tide is 1.17e-29 s^-2
(TWR1), three and a half decades below T*; u = 2e-3 to 7e-3 across Pal 4's band, so S = 0.998-0.993.

---

## 6. The shape parameter as the first kill: the (n, T*) scan

`tr_nscan.py`, 7 values of n × 17 T* (0.25 dex, 1e-27 … 1e-23) × 2 footings, each cell graded on the seven bins
(all |z| <= 1.96) and on the G1 total, with the G1 crossing bisected. **0 of 14 cells have a joint.**

| n | canonical: bins all-CI from | canonical: G1 crossing | gap | alt: bins all-CI from | alt: G1 crossing | gap |
|---|---|---|---|---|---|---|
| 0.5 | 1.000e-25 | 6.510e-26 | 1.54× | 1.000e-25 | 5.340e-26 | 1.87× |
| 0.6 | 1.778e-25 | 7.477e-26 | 2.38× | 1.000e-25 | 6.198e-26 | 1.61× |
| 0.7 | 1.778e-25 | 8.175e-26 | 2.18× | 1.000e-25 | 6.823e-26 | 1.47× |
| 0.8 | 1.778e-25 | 8.679e-26 | 2.05× | none | 7.277e-26 | — |
| 1.0 | 1.778e-25 | 9.309e-26 | 1.91× | none | 7.849e-26 | — |
| 1.5 | 1.778e-25 | 9.851e-26 | 1.81× | none | 8.347e-26 | — |
| 2.0 | none | 9.897e-26 | — | none | 8.399e-26 | — |

(The 0.25-dex all-CI edges are coarser than the fine n = 0.7 scan's 1.1763e-25; the authoritative n = 0.7 gaps
are 1.439× / 1.412×. No n closes the gap; the closest, n = 0.5 canonical, is still 1.54×.) The shape parameter is
not the escape. n = 0.5 also departs from A4's adopted n = 0.7.

---

## 7. What the lane's own numbers say

1. **The edge's G1 gain is real but smaller than claimed and bought in the wrong place.** It zeroes S'(1 AU)
   exactly (−2.26e4 s² → 0) but that number contributes 5.7e-17 g_N locally; the G1 quantity is the shell
   integral, which falls only from 0.772 to 0.537 × Park at fixed T*, and the total from 1.428 to 0.581. The pass
   at A4 comes from the template collapsing (0.657 → 0.044), i.e. from removing the screen's inner tail.
2. **The same inner tail is DR4's bin 3.** The bin-3 (5-7 kAU) template reads 0.0118 (compact, A4) / 0.0366
   (power law, A4) / 0.0488 (compact, bins' best) against the data's 0.0810 ± 0.0254; the mid-bin S at 6 kAU is
   2.38e-3 at A4 and 0.1453 at the bins' best. Bin 3 needs S ≈ 0.4. Restoring it forces T* >= 1.1763e-25, where
   G1 reads 1.3023 × Park (between 1.1610 at 1e-25 and 1.3283 at 1.212e-25).
3. **G2's carrier row never moves.** The S' push in the 20-30 kAU pairs is **1.356× / 1.184×** the power law's
   at 20 / 30 kAU (0.014× at 5 kAU); the pooled estimator sits at its 0.90 floor at all 11 T*. The template row is
   in band only in a 0.18-dex window that is disjoint from the bins'.
4. **G6 is unchanged.** Pal 4 is on the law (S = 0.98-0.998); the central cell is NEWTON PREFERRED, the corner is
   FORM B CONSISTENT. The edge cannot move it, and neither can any T*.
5. **What would change the answer.**
   - A screen that is 1 at 5-7 kAU *and* ~0 at the shell's l = 2 source: the edge is monotone in T, so this needs
     a second scale or a non-monotone key, not a shape change (SYNTH2's phase key is the named candidate).
   - A carrier whose energy does not couple S' to the Galaxy's background field energy (RGT1's named escape), so
     the 20-30 kAU push is not 3-9 g_N.
   - Pal 4's justified corner adopted as the G6 row (P4R1's own reading), which the record already carries as
     FRAGILE.

---

## 8. Limits

- **Not blind.** The EFE_MATCH reading (S_need = 0.89) and SYNTH2's A4/A5 were seen before the kill lines were
  written. No gate word is graded here.
- **The G1 S' term is RGT1's integral**, reproduced to the stored digits (0.7717 vs 0.7717 canonical, 0.8573 vs
  0.8573 alt; the template to 1.6e-5 relative). The screen shape is the only thing swapped.
- **The G2 carrier row uses RGT1's local l = 0 formula** (`dC/dr + 3C/r`), the same one RGT1 graded; it is not a
  re-solve of the binary field equations.
- **The bins are TSS1's harness**; ARA6's errors are carried. The compact edge is a *template* statement, not an
  action; no relativistic completion is built here.
- **The (n, T*) scan is coarse** (0.25 dex, 7 n). It is a diagnostic on the shape family, not a refit.
- **Footings never pooled**; every table is per footing. No network; all inputs pinned by SHA-256 and checked at
  run time.

kappa = 1/2 and 5.41 FITTED. n and T* FITTED. No gate word. Adopts nothing.

---

## 9. Files

| file | what it holds |
|---|---|
| `tr_common.py` | constants, the two screen shapes, the pins |
| `tr_shape.py` / `.json` / `.out` | the shape parameter, the S-prime residual at 1 AU, the shell/1 AU distinction, Pal 4 |
| `tr_bins.py` / `.json` / `.out` | the seven DR4 bins: controls, the compact scan, the per-bin templates and z |
| `tr_g1.py` / `.json` / `.out` | G1: RGT1's two integrals + the S-patched solver across 24 T*, the planets, Pal 4, the G6 carrier bound |
| `tr_fit.py` / `.json` / `.out` | the per-footing intervals assembled from the stage files |
| `tr_g2.py` / `.json` / `.out` | the pooled gamma: template and carrier rows, 11 T*, both footings |
| `tr_cross.py` / `.json` / `.out` | the bisected G1 crossing, the bin-3 crossing, the G2 band edges, the joint |
| `tr_nscan.py` / `.json` / `.out` | the (n, T*) shape scan |
| `tr_numbers.py` / `numbers.json` | every graded number with its source |
| `run_all.sh` | re-runs the eight scripts in order |
