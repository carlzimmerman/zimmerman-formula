# KRR1 AMENDMENTS

## A1 (written 2026-11-24 after the known-answer-only runs `krr1.py KAONLY`, BEFORE any graded number)

1. **Point count.** Section 1 says "11 radii x 4 bins = 44". The rule that governs is R >= 0.08 Mpc, which is 12 B21 radii
   (0.089 to 2.604 Mpc) and 48 points; the five groups list exactly those 12 radii (2 + 2 + 2 + 3 + 3). The count 44 was a
   miscount. The global chi2 uses the 48 points.
2. **Projection code fix (caught by KA4 and KA6).** The first projection took Sigma(R) as the numerical derivative of a
   shell-sum cylinder mass; that biased Sigma by +2 to +3 % (SIS test) and the NFW check by 3.7 %. Replaced by
   Sigma(R) = 2 int rho(R cosh u) R cosh u du and M2 = M_pt + int 2 pi R Sigma dR. After the fix: point mass 2.5e-4,
   NFW vs Wright & Brainerd 1e-3.
3. **KA4 reference.** The frozen SIS reference v^2/(4 G R) omits the law's exact far-field term: X(x) = x - 1/2 + O(1/x),
   so the phantom carries a constant -M_b/2, i.e. an ESD of -M_b/(2 pi R^2) (1.4 % at 0.5 Mpc for log M_b 10.9). Against
   the frozen reference KA4 reads 1.25e-2 (FAIL by the 1 % line); with the -M_b/2 term 5.8e-4 (PASS). KA_OK uses the
   corrected reference; both numbers are printed. This is a reference correction, disclosed as such.
4. **Neighbour IMF share.** Section 3 (c) does not say how the early-type IMF shift applies to neighbours (whose type is
   not in ex230). Neighbours get +0.095 + 0.5 x the IMF shift.
5. **KA6 (reported only).** sigma_8 from A_s with the EH no-wiggle transfer reads 0.845 (both footings), just above the
   0.78-0.84 window; the (a2) two-halo term is therefore about 9 % high (favourable to every model that uses it). Not
   rescaled.

## A2 (POST HOC, written after the graded numbers; changes no word)

1. **(a1) at G3M is edge-driven.** SLS1's ex230 counts stop at 3 Mpc and are mostly a deficit at 0.6-3 Mpc. A deficit
   lying near R gives a POSITIVE ESD (Sigma(R) < 0), so the measured-neighbour term raises every model at 1.9-2.6 Mpc and
   makes some per-bin model values negative at ~1 Mpc. With each theory's own neighbour halos the same term overshoots the
   data by 1.0 dex (LCDM) and 1.4-1.5 dex (form A, linear law halos). So (a1) is not a credible correction at G3M; form B's
   CENTRAL G3M pass (-0.02 to +0.06 dex) is not robust. The form B word does not depend on G3M: G200, G300 and G1M fail
   at CENTRAL, and G1M and G3M fail at FAVOURABLE.
2. **LCDM's FAVOURABLE corner.** The frozen rule picks, per correction, the end that RAISES the model at 1-3 Mpc. The
   LCDM comparator is already above the data at 0.1-0.4 Mpc (-0.09 to -0.14 dex) and the EMR1 mass shift through the
   Moster relation raises it further (-0.48 to -0.62 dex), so its frozen FAVOURABLE corner moves it the wrong way. The LCDM
   comparator is an unfitted Moster 2013 + Duffy 2008 halo; its FAIL says nothing about LCDM in general (B21 fit halo
   models to these data). Reported, not used.
3. **T1 lowers the outermost group.** Adding NDT1's T1 reference dust (mass between R_s and r_ta, 0.7-1.4 Mpc) raises the
   model at 0.3-1 Mpc but lowers its ESD at 1.9-2.6 Mpc (mass just outside R enters Sigma(R) more than the mean inside).
   The frozen favourable corner for form B includes T1 as written; the a2-only variant is printed beside it.
