# CEH1 FROZEN CRITERIA: why the Cepheid speeds run high beyond 12 kpc

2026-12-21. Committed before any script or number of this lane. Information only; no gate word moves; adopts nothing. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical / alt never pooled. Rule 6 stays ADOPTED.

## 0. Known before this file (not blind)
- Repaired OCR1 bins (OCR1C `clean5`): 227.5 / 229.8 / 226.6 / 221.6 / 219.2 km/s at 12.5 / 13.5 / 14.5 / 15.6 / 16.9 kpc. Form B canonical at s = 1 is about 216 falling to 205. Monari's
  curve has the same height and the same rise from 10.5 to 13 kpc.
- MWD1's 569,754 DR4 giants read 220 at 13.7, 212 at 16.7, 200 at 20.2 kpc, all LEVEL with form B. ODS1: their distances agree with DR4 at 13-17 kpc and run about 6 % long at 17-22.
- MWCUR1 called the record's giant curve biased low. Nobody has compared Cepheids and giants **at the same places**. That comparison is unseen.

## 1. Data and frame
Cepheids: OCR1's `ocr1_cep_dr4.csv` with OCR1C's correction column and its frozen 5-sigma CLEAN cut. Giants: MWD1's cross-match and velocity files (sha256 prefixes 4318dcaae1864c8e,
f7d645ee002eb317), MWD1's own sample and cuts, `mwd1_run.py` imported unchanged. No fetch. Both tracers in OCR1's frame: R0 8.122 kpc, z 20.8 pc, Sun (12.9, 245.6, 7.78) km/s.
OUT = 12 to 18 kpc, IN = 8 to 11 kpc. Form B = CFG553's sealed RM-v curve, five baryon scales s.

## 2. Tests
- **T1 distances.** Slope b of (parallax - Z) on 1/d_phot through zero, weights 1/(error^2 + 0.012^2) mas, per R bin and in OUT. True distance = d/b. Rebuild the curve with d/b (b in OUT),
  and with b +- the change a 0.010 mas zero-point error makes. Also +-0.05 mag.
- **T2 same places.** Cells of 1 kpc in R by 10 degrees in azimuth holding >= 5 Cepheids and >= 100 giants. In each cell V_Cep (OCR1's estimator, drift added with its own s^2 and the giants' formula)
  minus the giants' V_c, MWD1's formula with moments in the cell and h_nu 3 kpc. G = mean over OUT cells weighted by Cepheid number; error from 200 bootstraps of
  both star lists; systematics: h_nu 2 and 4 kpc, giant distances x 0.94 (half range each), added in quadrature.
- **T3 direction.** The Cepheid curve in OUT for Galactic longitude below and above 180 degrees; the giants the same way.
- **T4 streaming.** Mean radial and vertical speed of both tracers in the same OUT cells.
- **T5 age and method (information).** Cepheids above / below the median period; stars with and without a radial velocity.
- **T6 form B.** Excess of each tracer over form B's band in OUT, per footing, and the extra baryonic mass that would lift the canonical s = 1 curve to each.

## 3. Words
E = mean of V_Cep - form B (canonical, s = 1) over OUT bins. A cause's share = the part of E it removes.
- **DISTANCE** explains if T1's rebuilt curve removes >= half of E; contributes at 20 to 50 %; else no.
- **TRACER GAP** is real if G >= 5 km/s and G >= 3 sigma (statistics and systematics together). Then the Cepheids do not trace the same circular speed the giants do, and the share is G/E.
- **DIRECTION**: the two halves differ by >= 5 km/s and >= 3 sigma: the outer disc is not axisymmetric and no single curve describes it.
- **FORM B LOW** on a footing if BOTH tracers lie above its s-band by >= 2 sigma in OUT with the systematics above; if only the Cepheids do, the record says so and no more.
- Lane word: the causes that explain or contribute, or **CEH1-UNEXPLAINED**.
A gap says the tracers differ. It does not by itself say which is right; T3 and T4 may say.

## 4. Checks
KA1: MWD1's pipeline in its own frame reproduces `curve.json` to 0.01 km/s. KA2: the CLEAN rows reproduce OCR1C's to 1e-6. KA3: Cepheids replaced by giants drawn in the same cells give
abs(G) <= 2 sigma. M1: +10 km/s added to the Cepheids along rotation must return G + 10 within 1. M2: d x 1.15 must return b x 1.15 within 1 % (T1). M3: longitude labels shuffled must kill any T3 difference.
Lean: the word rule on the read values; a false twin must fail.
