# AMW1 FROZEN CRITERIA: is the amount wall W2 shared with LCDM, or specific to form B? (2026-11-20)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Untracked (commit freeze until Gaia DR4); nothing committed.
Cold dark energy is a gravitating field component, never a particle. Footings canonical / alt (a0kit.footings()), never
pooled. Owner's frame (11-19): same rules of engagement on both sides; a number fitted to data is a fit on both sides.
Written and sealed (SEAL.md) before any AMW1 script exists and before any AMW1 number is computed.

## 0. Question and the identity both sides share

W2 (SLR1 REQUIREMENTS.md, rows B.R14-B.R17): form B's own halo holds X_s = 59.5 M_b of cold charge to 60 r_M (AMT1, ONE1);
the cosmos holds R = 5.41 per baryon; the clock's flow delivers ~1. The 11-12 identity (combined_route DERIVATION eq. 1):
for one initial region with baryons B_i and cold R B_i, and a final aperture holding B = F_b B_i, C = F_c R B_i,
**Y = C / B = R F_c / F_b**. With F_c = 1: F_b = R / Y, F_out = 1 - F_b. LCDM obeys the same identity with its own dark
mass and its own R (Planck 2018 omega_c/omega_b = 0.1200/0.02237 = 5.3643, on the record; also at 5.41).

## 1. Inputs (all on disk; reused, nothing rebuilt; nothing downloaded)

- KiDS stage `real_research/data/lensing_rar/`: `lr_lenses.npz` (181,477 lenses: z, logM, Mgal, typ), `cfg110_perlens.npz`
  (WG, WW, 15 g_bar bins, edges 1e-15 to 5e-12 m/s^2), `cfg96_stack.npz` (50 jackknife patches).
- Host-free set: `closure_2026_11_19/LTP1_late_type_lensing_prediction/evidence/hostfree.npz` (dmin >= 230 Mpc; KO1's
  1.0 R_h veto; 40,667 lenses), the set of ILC1 (law vs LCDM on KiDS). Late = typ 0, early = typ 1 (u - r split).
- Pipeline (copied, not imported): ILC1 `evidence/ilc1.py` (exact law projection `law_profile`, R^2-uniform 24-node cell
  quadrature capped at 3 Mpc, stack and Hartlap-corrected jackknife covariance, Wright-Brainerd NFW DeltaSigma, Dutton-Maccio
  2014 c(M), Moster 2013 and Behroozi 2013 SHMRs, Tinker bias + linear 2-halo term, h 0.7, Om 0.3). ONE1 `one1_kids.py`
  `dsig(u, X)` (the law's halo truncated where nu = 1 + X, baryons a point). Share X per footing from ONE1 `one1.json`
  (59.4861 / 59.5029).
- Record numbers quoted, not recomputed: AMT1 (59.5 at 60 r_M; X(x) = (sqrt(1+4x^2)-1)/2); GAS1 (lines G1-G4, x_b^2 =
  R(1+R) = 34.6781, rho_b = 6.204e9 Msun/Mpc^3, G4 = 0.039 / 0.032); SLR2a K1 (Q_ta/M_b <= 1.121 ramp, 1.584 instant,
  1.727 with self-gravity, scale-free); COL1 1.06; VSH1 1.4; SLR2a: self-gravitating CMB-cold clock ceiling R per retained
  baryon, blocked by W1.

## 2. Census sources (read before freezing; web numbers PROVISIONAL, read through WebFetch summaries)

| id | source | numbers used |
|---|---|---|
| CN | Connor et al. 2025, arXiv:2409.16952v2 (Results; Methods "Clusters", "Massive groups", "CGM", "Stars") | f_IGM 0.76 (+0.10/-0.11); halos f_X 0.15 (+0.11/-0.10); ICM 0.0375 +- 0.005; groups 0.054 +- 0.010; CGM 0.08 (+0.07/-0.06); stars 2.5-6.5 % (Chabrier, 90 %), 4-11 % (Salpeter); cold gas 0.011 (+0.003/-0.002) |
| FF | Khrykin et al. 2024 (FLIMFLAM DR1), arXiv:2402.00505, abstract | f_igm 0.59 (+0.11/-0.10); f_gas 0.55 (+0.26/-0.29) in 1e10-1e13 halos |
| MQ | Macquart et al. 2020, arXiv:2005.13161 | Omega_b from FRBs agrees with CMB/BBN (no partition); cited, no number used |
| ZH | Zhang et al. 2024 (eRASS), arXiv:2401.17308 | depletion inside R_vir; budget near cosmic within ~3 R_vir (abstract); MW-mass f_b,hot+star(<R_vir) = 0.12 +- 0.06, M_hot(<196 kpc) ~ 1.0e11 (record X77, from the TeX) |
| BR | Bregman et al. 2022, arXiv:2107.14281 (ApJ 928, 14) | L* spirals: hot gas 9.8e10 +- 2.8e10 Msun inside 250 kpc; stars 5e10 + disc gas 1e10 (record L45); 1.4e11 still missing, "likely to 400-500 kpc" |

Derived census inputs (frozen): f_cold = 0.011. f_*,Chab = 0.045 +- 0.012 (midpoint of CN's 90 % range; 1 sigma = half-range
/ 1.645). KiDS masses are LePhare MASS_MED + 0.15 dex; MASS_MED is taken as Chabrier (FROM MEMORY, flagged), so on the
KiDS anchor **f_gal = 0.045 x 10^0.15 + 0.011 = 0.0746 +- 0.017** (primary); brackets: Chabrier without offset 0.056;
Salpeter midpoint 0.075 + 0.011 = 0.086. Group + cluster gas f_gc = 0.0375 + 0.054 = 0.0915 (CN). Measured hot gas per
inventory baryon: BR h = 9.8e10 / 6e10 = 1.63 +- 0.47 inside 250 kpc; ZH h = (0.12 M_vir - M*) / M_b, quoted as
M_hot 1.0e11 / 6e10 = 1.67 +- 0.83 (50 % error from f_b) inside 196 kpc.

## 3. Task A: same arithmetic, both sides, same lenses (script `amw1_arith.py`)

Data: g_obs = 4 G DeltaSigma stacked in the 15 g_bar bins (ILC1 `stack`). Classes: all / late / early (host-free).
**Windows. PRIMARY = bins 6-14** (g_bar >= 3.017e-14, i.e. inside x = sqrt(a0/g_bar) ~ 56 / 61 r_M: where each side's own halo
dominates); both sides OWN HALO ONLY (no 2-halo, no neighbours) in the primary. BRACKET = bins 1-14 (LTP1's statistic; bin 0
out by the record's taper rule): LCDM with the Tinker 2-halo term; form B own halo only (ONE1's neighbour kernel is not run
here, disclosed).

**Form B.** (a) AMT1 count (primary, no fit): Y_B(x) = X(x) for x <= x_t (x_t^2 = X_s(X_s+1)), = X_s beyond; at 60 r_M:
59.48 / 59.49. (b) data-normalized bracket: amplitude A_B of the exact projected truncated halo + point baryons, fitted with
the full covariance; Y_B,dn(x) = A_B (1 + X(x)) - 1. Form B's own R200 (mean density 200 rho_c(z), h 0.7, Om 0.3) reported.

**LCDM.** NFW (Wright-Brainerd) + baryon point mass. PRIMARY: M200c = 10^Delta x M_Moster13(M*, z); c = 10^delta x
c_DM14(M200, z); Delta and delta FITTED (grid step 0.05 then Nelder-Mead; chi^2 with full jackknife covariance, Hartlap).
Brackets: (i) M200c = mu M_b, c free (no LCDM calibration); (ii) Moster13 and Behroozi13 with DM14, no fit (PROVISIONAL,
LCDM-calibrated, as coded in ILC1). Dark mass = the NFW 3D enclosed mass, M200 m(r/r_s)/m(c), m(y) = ln(1+y) - y/(1+y).
Y_L(x) = lensing-weighted mean over lenses (weight = sum of WW over the window bins) of M_NFW(< x r_M,i) / M_b,i.
Speed: lenses compressed into cells of 0.02 dex in log M* and 0.02 in z, cell value = WW-weighted mean; KA7 bounds the error.

**Apertures:** x = 10, 30, 60 r_M (r_M,i = sqrt(G M_b,i / a0) per footing), each side's own R200c. **Deciding aperture: 60 r_M,
class all.** F_out = 1 - R/Y with R = 5.41 (both sides) and R = 5.3643 (LCDM, Planck 2018). Errors: delete-one-patch
jackknife (50), the LCDM fit redone in every sample (primary); A_B's error from its covariance fit.

## 4. Task B: same census, both sides (script `amw1_census.py`)

**B1 (inside the aperture, GAS1's lines applied to both sides' need, at 10 / 30 / 60 r_M and at 196 / 250 kpc for the
class's median lens):** need L3 (data-driven, any model) = M_tot/(1+R) - M_b with M_tot = M_b (1 + Y_side); form B's own
need L1 (law-driven, the law responds to gas in g_bar) = M_b (x^2 / x_b^2 - 1) for x > x_b. G1: need / (rho_b 4/3 pi r^3),
fires if > 1. G2: need / M_tot(LCDM primary fit, i.e. the data's mass there), fires if > 1. G3: need / measured hot gas (BR at
250 kpc, ZH at 196 kpc), fires if need exceeds measured by > 2 sigma. G4: the stack's amplitude with the needed gas put in
g_bar (KO1-convention cells, untruncated law, bins 1-14, class all), fires if < 0.891 (the record's line); for LCDM G4 is
NOT APPLICABLE (its halo does not respond to g_bar; the fit re-partitions) and is stated so.
B1 verdict per side: CLOSED if G3 fires at 60 r_M (or the side's G4 fires); else OPEN.

**B2 (outside the aperture; population closure, the lead's test).** Each galaxy's region holds B_i = Y M_b / R. Over the
population, Q = f_gal Y / R (= f_gal / (1 - F_out)). **ALLOWED iff Q <= 1 - f_gc = 0.9085 at central f_gal** (room for group
and cluster gas, which need their own regions); else NOT ALLOWED. Q also reported at f_gal +- 1 sigma, the two brackets,
LCDM's own R200 and form B's data-normalized Y; lost baryons Q - f_gal compared with f_IGM (CN, FF), reported.
Census verdict per side = B2 at the deciding aperture with Y from the primary (form B: AMT1 count; LCDM: primary fit).

## 5. Task C: delivery (in `amw1_census.py`)

Form B's action (A) delivers at most q_A = 1.727 cold per baryon present during infall (SLR2a A1, the largest record value;
scale-free). Most generous reading (mine, flagged): all of the region's baryons are present during infall, so delivered
Y_del = q_A / F_b. At the smallest F_b the census allows, F_b,min = f_gal / 0.9085: Y_del,max = q_A / F_b,min. **Delivery
SHORT if Y_del,max < Y_B (59.5)**; equivalently Q_A = f_gal Y_B / q_A > 0.9085. LCDM's delivery: collisionless collapse of
the whole region, F_c ~ 1 (FROM MEMORY, N-body; not computed here). The self-gravitating clock (ceiling R per retained
baryon) is blocked by W1 in the record and is not counted as (A)'s delivery.

## 6. Labels (per footing; frozen order)

1. **NO VERDICT** if any known answer fails, or a census input is missing (state it).
2. **W2 FORM-B-SPECIFIC [ARITHMETIC]** if B2 ALLOWS LCDM's need and NOT form B's.
3. If B2 treats both alike (both ALLOWED or both NOT ALLOWED): **W2 SPLITS** if form B's delivery is SHORT (section 5);
   **W2 SHARED** if not.
4. If B2 allows form B's need and not LCDM's: NO VERDICT (outside this label set), stated.
Qualifiers reported with the label, never changing it: "size differs" if |F_out,B - F_out,L| > max(2 sigma, 0.02) at the
deciding aperture (sigma = LCDM jackknife, form B count exact); "FRAGILE" if form B's data-normalized Y (bracket) or the
f_gal brackets flip either side's B2 verdict; B1 verdicts both sides.
**LCDM's own grade (reported, no label):** (1) what the raw data require at 60 r_M (both fits, and the data's isothermal
mass R^2 D / G at bins 4-6); (2) whether LCDM's distinctive claim is tested here (the fitted Delta, delta against 0, i.e.
SHMR normalization and DM14 concentration; the baryon ejection being a feedback fit); (3) the framework's native account.

## 7. Known answers (all must pass)

KA1 AMT1: X(59.9979) = 59.50 and 59.5/5.41 = 10.998, 5.41/59.5 = 0.0909244 (combined_route) to 1e-4. KA2 GAS1: a0/(pi G
x_b^2) = 6.1627 / 7.4477 Msun/pc^2 with the record's a0 (9.3603e-11 / 1.1312e-10) to 1e-4. KA3 host-free count 40,667.
KA4 ILC1's host-free law amplitude, all 15 bins, record a0: 1.636 +- 0.070 / 1.493 +- 0.064 within 0.002 (per-lens, exact
projection; the error ILC1 printed). KA5 ONE1's dsig with X = 1e8 equals ILC1's law_profile at u = 1, 10, 100 within 2e-3.
KA6 NFW closed form against numerical projection < 1e-4 (ILC1 KA3) and M_NFW(< R200) = M200 to 1e-10. KA7 compressed cells
against per-lens evaluation, class all, every bin of the window, law and NFW (Moster13, Delta = delta = 0): max relative
difference <= 3e-3. KA8 planted NFW (Delta = +0.30, delta = -0.20, noise-free, all) recovered: |Delta|, |delta| errors
<= 0.02 and Y_L(60 r_M) within 1 %. KA9 R_Planck = 0.1200/0.02237 = 5.3643. KA10 planted law x 1.3 recovers A_B = 1.300.

## 8. MUTATE (separate outputs `*_MUTATE.json/.out`; each must read its expected label, different from the primary)

M1: q_A := R = 5.41 (form B's clock delivering like CDM, F_c = 1). Expected: W2 SHARED wherever the primary is SPLITS.
M2: shear data x 0.25 (LCDM refitted) and f_gal := 0.12. Expected: W2 FORM-B-SPECIFIC [ARITHMETIC] (form B's AMT1 count does
not move with the data; Q_B = 0.12 x 11.0 = 1.32 > 0.9085 while LCDM's need falls with the data).

## 9. Seen before freezing (disclosure) and hand estimate

Seen: AMT1, GAS1, ONE1, SLR1, SLR2a, COL1, CSD1 headers; combined_route; ILC1's printed results (host-free law A 1.64 all,
1.02 late, 1.75 early; Moster13 central halos A 0.85 all, 0.58-0.67 late, 0.93 early); X77 / L45 literature numbers; CN,
FF, ZH, BR web summaries. Not computed: any NFW fit, any Y_L, F_out, Q or label. a0kit.footings() gives 9.3542e-11 /
1.13557e-10, not the record's 9.3603e-11 / 1.1312e-10; graded numbers use a0kit, known answers the record's values.
Hand estimate (not trusted): LCDM's fitted own halo at 60 r_M ~ 35-60 M_b (F_out ~ 0.85-0.91), form B 59.5 (0.909); both
census-ALLOWED at Fc = 1 with form B near the line (Q ~ 0.8); (A)'s delivery needs Q ~ 2.6: expect **W2 SPLITS / SPLITS**,
possibly "size differs" and "FRAGILE" (form B's data-normalized Y ~ 100 for all types would read NOT ALLOWED).
