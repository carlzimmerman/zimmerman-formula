# SPS5 FROZEN CRITERIA: SPS4's action (calm cold dark energy ignores the host's stirred halo) against shear

2026-12-27. Carl asked for this test. Written and committed alone, before any number of this lane is computed.
Information only. Adopts nothing. Nothing joins the record; adoption is Carl's call. No gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings canonical and alt, never pooled. Cold dark energy, never a particle; LCDM is the rival's name.

## 0. Question

SPS3 excluded SPS1's action: outside a host's splashback radius r_sp the calm fluid answered the host's whole mass, stirred halo included (KiDS-Legacy +2472 / +3416, DES Y1 +910 / +958). SPS4 reworked the action so that calm reads only ordinary matter (and, in a3, itself), never the stirred halo. Two working versions: a1 (QUMOND type) and a3 (a second long-range potential felt only by the dark sector; eps > 0 a free number, gamma = 1 + 1/eps). SPS5 asks: is SPS4's action, in a1 and in a3, excluded, strained or allowed by the same shear data?

## 1. Lensing mass from SPS4's equations (frozen)

Light reads the metric potential only.
- a1: ordinary matter and light read chi + Phi_ph: Newton of ordinary + stirred + calm mass. Light does not read Psi (the auxiliary potential of ordinary matter alone).
- a3: ordinary matter and light read phi1: Newton of ordinary + stirred + calm mass. Light does not read phi2 (the dark-only potential).
- So in both, the lensing mass inside r is M_lens(r) = M_b(<r) + M_s(<r) + M_k(<r), with M_k the calm mass (rho_k = -div Pi), and no slip (static action).

Calm mass round a host (round, static, calm share S(r)). With q the calm response and g_k = G M_k / r^2 = S q (SPS4, from W'(|Pi|/S)):
- general form: q^2/(a0 - q) + gamma (1 - S) q = y_b + G_sc y_s, with y_b = G M_b(<r)/r^2 and y_s = G M_s(<r)/r^2 the Newtonian pulls of the host's ordinary matter and stirred halo.
- a1: gamma = 0, G_sc = 0, so q = h(y_b) and g_k = S h(y_b).
- a3: gamma = 1 + 1/eps, G_sc = 0. At S = 1, q = h(y_b) for every eps; in the switch region the calm self-pull lowers q.
- SPS1 (the control and mutation 1): gamma = 1, G_sc = 1. This is exactly SPS3's A(S, x) x = y.
- Extra lensing mass over Newton's web: dM(r) = M_k(<r) = r^2 S q / G, for r_sp <= r <= r_out, held constant beyond (as SPS3).

Host make-up (as SPS3, with the split SPS4 needs):
- Newton's web halo: NFW, colossus `diemer19` (200m), planck18 numbers with h = 0.6736. Host: M >= M_min, headline M_min = 1e13 Msun.
- Mass that sources the host's pull: M_N(<r) = M_NFW(< min(r, r_sp)), as SPS3. Ordinary share f_b = 1/6.41 (the cosmic ratio, 5.41 FITTED): M_b = f_b M_N, M_s = (1 - f_b) M_N. Ordinary matter outside r_sp left out (small; as SPS3).
- r_sp: colossus `more15` mean, headline. S(r): 0 inside r_sp, smoothstep 3t^2 - 2t^3 up to 1 at r_sp + w, headline w = r_sp/2. r_out = 2 r_sp headline. a0 canonical 9.3603e-11, alt 1.1312e-10 m/s^2.

Calm shells elsewhere, and the cosmic cold amount:
- Lone (field) galaxies, halos below M_min: calm, sourced by their own ordinary matter. As in SPS3, their lensing is taken to be what Newton's web gives (the record's premise that the law stands in for their halos). SPS4 does not change the law round a lone galaxy, so this premise is the same as SPS3's and is not tested here (WLS1 and LSP1 are the record on it).
- Hosts: stirred inside r_sp (Newton's web halo, unchanged). Calm outside r_sp: the calm mass M_k above. Headline: M_k is added on top of Newton's web (as SPS3). V9: the cold matter Newton's web already puts in the shell [r_sp, r_out] is taken away from M_k (the calm shell replaces it), floored at zero.
- The share of all matter in hosts above M_min (stirred) and the calm shell mass per unit volume are reported at z 0.3, no vote.
- Not modelled: the stirred halo's own response to a3's (1 + eps) stirred self-pull (Newton's web halos are kept as they are); satellites inside hosts (stirred, no law).

Halo model for R(k, z) = P_lens / P_mm: SPS3's `sps3_lib.R_table` unchanged (Tinker08, Tinker10, colossus linear power, 1e8 to 1e16 Msun/h, NFW truncated at R200m, extra profile Fourier transformed on [r_sp, r_out], comoving k), with SPS3's extra-mass function replaced by the one above. SPS3's code is imported read-only; nothing is written in its folder.

## 2. Versions and variants (all registered now)

- **a1**: headline of a1.
- **a3**: headline eps = 0.1 (gamma = 11); also eps = 0.01 (gamma = 101) and eps = 1 (gamma = 2). This is the stated eps range. a1 is the limit eps -> infinity of the same formula (gamma -> 1, not 0; a1 is gamma = 0 as SPS4 wrote it, the two differ only in the switch region).
- Variants, run on a1 and on a3 (eps 0.1): SPS3's V1 to V10 (r_out 1.5, 3, 5 r_sp; w = r_sp; diemer20 p50 / p90 r_sp; M_min 1e12, 1e14; V9 replace; V10 1-halo only); V11 half the extra (in the robust set); new **V12**: host ordinary share halved, f_b = 0.5/6.41 (groups and clusters hold fewer baryons than the cosmic share; kind to the theory).
- **Control row**: SPS3's own extra-mass function (SPS1's action) through this lane's code path. It must give back SPS3's floored d +2472.0 / +3416.3 to within 1.0.

## 3. Data and statistic

(a) Raw KiDS-Legacy xi+- (357 points), TTG1's route (`ttg1_shear.py`, OVL1's `ovl1_light.py`) exec'd read-only, as SPS3. d = chi2(SPS4) - chi2(Newton's web), each at its best fit, amplitude tied to the CMB (sigma8 prior 0.811 +- 0.02, as the harness). Robust set: amplitude free, n(z) priors twice as wide, no alignment, large scales only, half the extra.

**sigma8 floor (learned from SPS3, frozen now).** TTG1's harness lets sigma8 fall only to 0.40 (the edge of its HMcode table). Two fits are made for every row:
- **"lowered" (HEADLINE)**: sigma8 may fall to 0.15. HMcode-2020 tables for sigma8 0.15, 0.20, 0.25, 0.30, 0.35 are made with CAMB with exactly OVL1's settings (same cosmology, same three feedback values and none, same k and z grids), joined below the harness's table; the CMB prior is paid in full. Check K6: my CAMB at sigma8 0.40 gives back the harness's table entry to 1 per cent. If a lowered fit sits on 0.15, that is said and its d is a bound.
- **"floored"**: the harness unchanged (sigma8 >= 0.40), for comparison with SPS3 and TTG1.
The headline is the lowered fit, chosen before any number. The floored word is reported beside it.

(b) DES Y1 redMaPPer Delta Sigma, 12 stacks lambda >= 20, 0.2 to 30 Mpc, SPS3's `sps3_dy.py` route (SPL1's digitised points, boost, miscentring, errors x 1.3, M200m fitted per stack and per model, grid 13.0 to 15.6), with the phantom from section 1. D = sum over stacks of [min_M chi2(SPS4) - min_M chi2(Newton)]. Robust: errors x 1.5, R <= 5 Mpc, boost off, miscentring off. Run for a1, a3 (eps 0.01, 0.1, 1), and mutation 1.

## 4. Lines (SPS3's, unchanged)

KiDS (OVL1's `klass`, renamed): **EXCLUDED** d >= 9 and every robust d >= 9; **STRAINED** d >= 4 (not EXCLUDED); **ALLOWED** d < 4 and every robust d < 9; **CANNOT TELL** otherwise. DES Y1: the same lines with its robust set.

**Verdict per version and footing** = the KiDS word of the lowered headline fit. **FRAGILE** is appended if any of: the floored fit, any of V1 to V10 and V12, DES Y1, or (for a3) eps 0.01 or 1, gives a different word on that footing. Footings never pooled.

Also reported: d against SPS3 (SPS1's action) and against TTG1 (+458.3 / +501.5, floored), R(k, z = 0.3) at k 0.1, 0.3, 1, 3.

Expected beforehand (not a line): EXCLUDED for a1 and a3 on both footings, d of order +300 to +1500 lowered; the calm shell round a 1e14 Msun host inside 2 r_sp still weighs about 2.7 times the host (SPS4's table), against 6.6 in SPS1. I put 0.75 on EXCLUDED for both versions.

## 5. Checks

- K1: R = 1 gives Newton's web chi2 416.5 (floored) and the same to 0.5 lowered.
- K2: TTG1's own R gives back +458.3 / +501.5 to 1.0 (floored).
- K3: the extra-mass function with S = 1 at r_sp (step), a0 = 1.2e-10, point host: a1 gives SPS4's table, M_eff(<2 r_sp)/M = 3.70 for 1e14 Msun at r_sp 1.2 Mpc and 2.39 for 1e15 at 2.0 Mpc, to 2 per cent; a3 at S = 1 gives the same for every eps.
- K5: R -> 1 as dM -> 0, to 1e-10.
- K6: the sigma8 extension, as above.
- Control row, as section 2.

## 6. Mutations (lines from computed values, one-sided, wide margin)

- **Mutation 1** (`--sps1-coupling`): in this lane's extra-mass function set G_sc = 1, gamma = 1 (SPS1's total-potential coupling put back). Lines: floored d >= 0.5 x SPS3's floored d, i.e. >= +1236 (canonical) / >= +1708 (alt); lowered d >= 0.5 x SPS3's second program's d, i.e. >= +586 / >= +618; DES Y1 D >= 0.5 x SPS3's, i.e. >= +455 / >= +479. Outputs `sps5_shear_mut_sps1.*`, `sps5_dy_mut_sps1.*`.
- **Mutation 2** (`--zero-extra`): extra set to zero. Lines: R = 1 to 1e-10, |d| < 0.05 on both footings in both fits, DES Y1 D = 0 to 1e-6. Outputs `sps5_shear_mut_zero.*`, `sps5_dy_mut_zero.*`.
- No output name equals another ignoring case. Caches removed before every rerun.

## 7. Second program (blind)

A separate Opus agent gets only this file, SPS4's RESULT.md and the data paths (KiDS-Legacy release, SPL1's digitised DES Y1 points). It writes its own code and its own likelihood; it must not read this lane's scripts or outputs, SPS3's scripts, outputs or second program, or TTG1's and OVL1's code. It computes the lowered headline KiDS d (sigma8 down to 0.15, CMB prior 0.811 +- 0.02 paid, HMcode-2020 with free feedback logT 7.3 to 8.3, free alignment amplitude, n(z) shifts with the survey's prior) for a1 and a3 (eps 0.1) on both footings; also its floored d (sigma8 >= 0.40). It writes its numbers to a file in `review_second_program/` and does not put them in its reply. I do not open them until my headline is committed (neutral message).
Agreement: the same word for each version and footing, and its lowered d within a factor 1.5 of mine (or within 15 if both are below 30). Otherwise the verdict carries "SECOND PROGRAM DISAGREES" and both numbers are printed.

## 8. Red team (to be written in RESULT.md)

Behind a fail: KiDS scale cuts against where the extra lives (1 to 5 Mpc, z 0.1 to 1); baryon feedback (free, at its edge?); intrinsic alignments (fitted amplitude physical?); n(z); the halo model's R at the size found; DES Y1 digitised points with no published covariance; the 2-halo term on LCDM's bias. Behind a pass or a weak d: does the data have power where SPS4 differs from Newton's web (compare R(k) with the scales the kept xi+- points weigh; the "teeth" test: shear made by SPS4, fitted by Newton's web).

## 9. Not tested, said now

SPS4's satellite price (stirred clumps ignore calm mass: star-halo offsets); the cosmology of the action (calm fluid on linear scales); a3's extra dark-sector pulls (stirred self-pull 1 + eps, calm self-pull 1 + 1/eps) outside the static round case; the stirred halo's own reshaping; non-round hosts (a1 and a3 differ there); Planck lensing; galaxy-galaxy lensing of lone discs.
