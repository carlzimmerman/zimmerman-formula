# SPS3 FROZEN CRITERIA: splashy cold dark energy (SPS1's action) against shear, with the double counting kept to host outskirts

2026-12-27. Carl asked for this test. Written and committed alone, before any number of this lane is computed.
Information only. Adopts nothing. Nothing joins the record; adoption is Carl's call. No gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings canonical and alt, never pooled. Cold dark energy, never a particle; LCDM is the rival's name.

## 0. Question

SPS1 (closure_2026_12_27/SPS1_splash_action_calm_to_stirred) wrote an action where cold dark energy is calm (the law) or stirred (inside a host's splashback radius r_sp: a plain Newtonian halo, no law). Its untested weak point (D12): outside r_sp the calm fluid answers the TOTAL pull, so the law runs on the host's whole mass, stirred halo included. TTG1 found the law on top of full halos EVERYWHERE excluded by raw KiDS-Legacy shear (+458 / +502). SPS3 asks: with the double counting only in host outskirts, is SPS1's action still excluded by shear data?

## 1. The model (frozen)

Everything not named here is Newton's web, unchanged: OVL1's HMcode-2020 matter power with free feedback, as TTG1 used it. Lone galaxies (halos below the host line) are calm and sourced by ordinary matter only; their lensing is taken to be what Newton's web gives (the record's premise that the law stands in for their halos). So the ONLY change from Newton's web is the extra lensing mass round hosts, outside r_sp. Setting it to zero gives back Newton's web exactly (that is the "pure-law web" of this lane: no double counting).

Per halo of mass M = M200m at redshift z (physical lengths; a0 acts on physical pull):
- Host: M >= M_min. Headline M_min = 1e13 Msun.
- Newtonian host: NFW, concentration colossus `diemer19` (200m), planck18 cosmology in colossus with h = 0.6736.
- r_sp: colossus `more15` (mean relation from peak height, Gamma from nu), headline.
- Calm share S(r): 0 for r <= r_sp; smoothstep 3t^2 - 2t^3, t = (r - r_sp)/w, up to 1 at r_sp + w. Headline w = r_sp/2 (SPS1 D7: the edge must be at least r/2 wide).
- Stirred source: M_N(<r) = M_NFW(< min(r, r_sp)) (the stirred halo; ordinary matter outside r_sp is left out, small).
- Pull: A(S, x) x = y with A = 1 - S/(1 + x), x = g/a0, y = G M_N/(r^2 a0); solved x = [-(1 - S - y) + sqrt((1 - S - y)^2 + 4y)]/2. a0 canonical 9.3603e-11, alt 1.1312e-10 m/s^2 (ttg1_lib.A0).
- Lensing mass M_lens(r) = r^2 a0 x / G (light feels the same potential; SPS1's static action has no slip). Extra mass dM(r) = M_lens(r) - M_N(<r) for r <= r_out, held constant beyond (the phantom density ends at r_out). Headline r_out = 2 r_sp (SPS1's own table).
- Halo model for R(k, z) = P_lens / P_mm, both from the same halo model: Tinker08 mass function (200m), Tinker10 bias, colossus linear power, masses 1e8 to 1e16 Msun/h; Newton's 1-halo profile NFW truncated at R200m; the extra profile u_x(k|M) = Fourier transform of the phantom density on [r_sp, r_out] (comoving k, r_com = r_phys (1 + z)). Fluctuations about the mean: the mean phantom density is removed.
  P_mm = P_1h + P_2h with the usual integrals; P_lens: replace M u_m by M u_m + dM_tot u_x in both terms. Missing low-mass part of the 2-halo integral added in the lowest mass bin for matter only (no phantom there). R is multiplied onto HMcode by TTG1's harness, the same way TTG1's R(k, z) was.
- z grid 0 to 3.5 (the harness's grid); the extra is computed at every z of that grid (no hand cut-off in time).

Kind variants (each is a published-range or by-hand choice that lowers the extra), all registered now:
- V1 r_out = 1.5 r_sp; V2 r_out = 3 r_sp; V3 r_out = 5 r_sp.
- V4 w = r_sp.
- V5 r_sp from colossus `diemer20`, `sp-apr-p50`; V6 the same with `sp-apr-p90` (where diemer20 masks a mass out, more15 stands in, counted and said).
- V7 M_min = 1e12; V8 M_min = 1e14.
- V9 "replace": the cold matter Newton's web puts in the shell [r_sp, r_out] is taken away from the extra: dM(r) minus (Omega_c/Omega_m) rho_m_mean (1 + b(M) xi_lin(r)) times the shell volume; floored at zero.
- V10 extra in the 1-halo term only (none in the 2-halo term).
- V11 the half-pull rule of TTG1: R -> 1 + (R - 1)/2 (already in the harness's robust set).

## 2. Data

(a) Raw cosmic shear, KiDS-Legacy xi+-, 357 points after the harness's cuts: TTG1's `ttg1_shear.py` route, i.e. OVL1's `ovl1_light.py` functions (`fit`, `klass`, grid `KK`, `Z`, `KEEP`, `ROW`, `IS`) exec'd read-only, nothing written in their folders. Inputs: `_external_data/kl1_kids_legacy_2026_11_10/` (as OVL1). No LCDM halo mass is used as truth here: the halo model is Newton's web's own make-up (unavoidable: it is the rival frame in which "stirred halo" has a mass).

(b) Stacked galaxy-cluster lensing out to many r_sp: DES Y1 redMaPPer Delta Sigma (McClintock et al. 2019, arXiv 1805.00039), the 12 stacks with lambda >= 20 as digitised by SPL1 (`closure_2026_11_19/SPL1_outer_shape_high_sn_stacks/spl1_extracted.json`), boost correction from SPL1's frozen table, miscentring as SPL1 (f 0.25, Gamma(k=2), tau 0.17 R_lambda), errors x 1.3 (SPL1: covariance not published). Bins 0.2 to 30 Mpc physical. The host mass is NOT taken from the paper: M200m is fitted per stack (grid in log M, 13.0 to 15.6), separately for each model, so the probe asks only about SHAPE out to many r_sp. Newton's model: miscentred NFW (diemer19) + 2-halo (Tinker10 bias x SPL1's `ds_lin`). SPS model: the same + the phantom (projected, same miscentring applied to the total Sigma).
Lensing of lone lenses by Li et al. (DESI): not used (their RAR follow-up is unpublished; never quoted).

## 3. Statistic and lines (fixed now)

KiDS: d = chi2(SPS) - chi2(Newton's web), each at its best fit with the amplitude tied to the CMB (TTG1's "tied"). Robust set (harness): amplitude free, n(z) priors twice as wide, no alignment, large scales only, half the extra. Word by OVL1's `klass`, renamed:
- **EXCLUDED**: d >= 9 and every robust d >= 9.
- **STRAINED**: d >= 4 (and not EXCLUDED).
- **ALLOWED**: d < 4 and every robust d < 9.
- **CANNOT TELL**: anything else.
Also reported: d - TTG1's d (+458.3 / +501.5), i.e. chi2 against TTG1's full-everywhere version.

DES Y1: D = sum over the 12 stacks of [min_M chi2(SPS) - min_M chi2(Newton)]. Same lines (9, 4) with robust set: errors x 1.5, bins R <= 5 Mpc only, boost off, miscentring off.

**Verdict per footing** = the KiDS word. DES Y1 is reported beside it. **FRAGILE** is appended if any of V1 to V10, or DES Y1, gives a different word on that footing.

Expected beforehand (not a line): EXCLUDED on both footings, d of order +100 to +1000; V1 and V8 the kindest; I put 0.8 on EXCLUDED surviving every variant.

## 4. Checks (known answers, must pass or the lane says so)

- K1: R = 1 gives Newton's web chi2 416.5 (harness record).
- K2: TTG1's own R (from ttg1_web.json) gives back +458.3 / +501.5 to 1.0.
- K3: the pull solver gives SPS1's table: point mass, S a step at r_sp, a0 = 1.2e-10: M_lens(<2 r_sp)/M = 4.2 (1e15, 2.0 Mpc) and 18.1 (1e12, 0.3 Mpc) to 2 per cent.
- K4: halo-model P_mm over HMcode (no feedback) at z 0.3 within a factor 2 for 0.1 < k < 5 /Mpc (reported; the ratio R is what is used).
- K5: R -> 1 as dM -> 0, to 1e-10.

## 5. Mutation

Run with the extra mass set to zero (`--zero-extra`): R must be 1 everywhere and d must be 0 to within 0.05 on both footings; DES Y1 D must be 0. Outputs named `sps3_shear_zero_extra.*` and `sps3_dy_zero_extra.*` (no name equal to another ignoring case). A second mutation that must bite: S set to 1 inside r_sp as well (the law on the full halo everywhere for hosts, `--calm-inside`): d must rise above the headline d.
Caches removed before every rerun.

## 6. Second program

An independent agent (Opus), given only this file and the data paths, writes its own code without reading this lane's scripts or numbers, and computes the headline KiDS d on both footings (it may use CAMB and the survey's files; it must write its own likelihood). Agreement: the same word on both footings, and its d within a factor 1.5 of mine (or within 15 if both are below 30). If it disagrees, the verdict carries "SECOND PROGRAM DISAGREES" and both numbers are printed.

## 7. Red team (to be written in RESULT.md)

KiDS scale cuts against the scales the outskirts touch (1 to 5 Mpc at z 0.1 to 1); intrinsic alignments; baryon feedback (free in the fit); masks; whether the halo model's R is trustworthy at the size found; DES covariance unpublished.

## 8. Not tested, said now

Cosmology of the action itself (SPS1 D11, open), the calm fluid on linear scales, non-round hosts, the calm layer's own dynamics, Planck lensing, galaxy-galaxy lensing of lone discs.
