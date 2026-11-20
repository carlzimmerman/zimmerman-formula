# GLC1 frozen criteria: does the required cold charge depend on the gas a system has lost?

Written 2026-11-19 before any required charge, q, d or p was computed in this lane. Not blind: the level results of CAG2, CAG3,
CAG5, CAG6, ESH1, GPC1, SBC1, K2B1 and K2S1 are known (form B passes gas-rich clusters and falls short in step with the measured
gas fraction). What was looked at before freezing: the column headers of the on-disk sources (Mahdavi 2013 tables 1-2, Mulroy 2019
observables table, Donahue 2014, Eckert 2016, Chiu 2018, ESH1's cluster list, X-COP per-cluster gas and HSE mass in SBC1) and the
graders' function signatures. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle.
Not theory closed. No scorecard row, no `project_apeiron`, nothing committed, nothing downloaded. One light process.

## Record facts used (read, not changed)
- Clusters (form B, X73 chain via OCS1 `ocs1_formb.py`): the cold dark energy share is fixed by the RETAINED baryons
  (gas extrapolated from the measured M_gas500 with the record's shape, times 1 + f*), fair share X_nat = 5.2715 per retained baryon,
  spread to turnaround.
- Galaxies (FRZ1 / FZS1 / PD1 layout, `codex_mass_budget_2026_11_14/calculation/README.md`): C_patch = (1 - FB) M_ta and
  M_b,ret = C_patch / Xsh with Xsh = 59.49 (z 0) / 55.72 (z >= 1), the median of PD1's Lagrangian-share tables. So the galaxy
  branch charges X_nat / eta per retained baryon with a FIXED eta_lagrangian = [(1 - FB)/FB]/Xsh = 0.0902 (z 0). In this lane's
  language: both branches are "charge = X_nat x retained baryons / d_assumed", with d_assumed = 1 on clusters and 0.090 on
  galaxies. Neither branch measures d per object.

## Quantities (per object, at the stated aperture; masses in the paper frame, record distance conversion as in CAG2 / CAG5)
- M_N(<ap): the record's retained-baryon profile inside the aperture: measured gas (record's shape normalised to the paper's gas
  mass at its gas radius) x (1 + f*), f* = SBC1's PRIMARY measured-stars rule (A22c + 7 % ICL, Chabrier; LoCuSS 0.75 L_K,tot;
  SPT Chiu+18 M* x 1.07; X-COP SBC1 `fs_primary`). SBC1's IMF and ICL brackets are reported for the headline only.
- M_B(<ap): form B with the same input (canonical footing, h 0.672 central; h 0.686 and the alt footing reported).
- C_rec = M_B - M_N: the record's cold charge inside the aperture. k = C_rec / M_N (the record's charge per retained baryon there).
- C_req = M_lens - M_N: the REQUIRED cold charge.
- q = C_req / C_rec (q = 1 is the record). Also reported: q_X = C_req / (X_nat M_N).
- For the band (shear) samples (SPT x HST 0.5-1.5 Mpc, eFEDS 0.714-3.05 Mpc) the same three quantities are taken on the band-mean
  Delta Sigma, which is linear in mass: q = (DS_data - DS_N) / (DS_B - DS_N); DS_data = NFW band of the published lensing mass,
  exactly as CAG5.
- f_cosmic = 0.157 (Omega_b / Omega_m, as CAG2 / CAG5; the record's halo grid 0.1571 is the same to 0.1 %).
- **d_nl (primary) = M_b,ret(<R_nl) / (f_cosmic M_nl)**: retained baryons over the cosmic share of a NON-LENSING total mass in its
  own aperture: CCCP M_hydro at r500,WL (Mahdavi 2013 table 2); CLASH M2500,X hydrostatic (from Donahue's r2500,X); XXL M500,MT
  (from the M-T relation radius r500,MT); SPT M500,SZ (Chiu 2018); ESH1 clusters M500cat (eRASS1 count-rate mass) with MGAS500;
  eFEDS: the relation's own M500 and M_gas(M500); X-COP: M500,HSE. LoCuSS has no non-lensing total mass on disk: d_nl NOT EVALUABLE.
- d_lens = M_N(<ap) / (f_cosmic M_lens(<ap)) (reported only; see the identity below).

## The identity (stated before any number)
With d_lens, q is not data versus d: q_i = (1 / (f_cosmic d_lens,i) - 1) / k_i exactly. Every object sits on a curve fixed by the
record's k_i; a "fit" of q = d_lens^-p returns roughly p = 1 to 1.2 wherever d_lens spans a range, for ANY data, and shuffling
d_lens bites trivially. d_lens is therefore reported as LCDM-style bookkeeping (the missing-baryon fraction), never as a test of p.
KA6 checks the identity numerically. X-COP (HSE is both the total mass and the d mass) is identity-only.

## Hypotheses (frozen)
Model(p): M_pred,i(p) = M_N,i + C_rec,i x d_nl,i^-p (band analogue for SPT / eFEDS).
- **H0: p = 0** (the record: charge per retained baryon).
- **H1: p = 1** (charge counted on the patch's cosmic baryons, M_pred = M_N + k f_cosmic M_nl M_N/M_b,ret: an LCDM-like closure).
- **HS: no single p** (scale-dependent).

## Statistic
- Per scale: p_hat = root of L_S(p) = log10(sum M_lens / sum M_pred(p)) = 0 on p in [-3, 6] (equal weights, as CAG2); sigma_p by
  bootstrap over objects (2000, seed 11); eFEDS bins: sigma_p from CAG5's Monte Carlo draws of the relations (draw-by-draw root).
  No root in range -> the bound is reported and the scale has no power.
- Power: sigma_p <= 0.5.
- Scales (each is one sample, chosen now): CCCP (massive, z 0.2-0.5, HSE); CLASH (massive, r2500, HSE); SPT x HST (massive,
  z 0.6-1.1, SZ); XXL (groups / low-mass clusters, M-T); ESH1's 62 gas-bearing clusters (intermediate, count-rate);
  eFEDS pivot 2e14 at z 0.35 (relation level). The other eFEDS bins (5e13, 1e14, 5e14; z 0.15 / 0.6 / 0.9) are reported, not pooled
  (they share the relations). XXL and ESH1 halves at their median gas mass are reported, not pooled.
- Pooled p: inverse-variance mean of the scales with power; chi2 of the per-scale p_hat about it.

## Decision lines (frozen)
- Per scale with power: "H0 consistent" if |p_hat| <= 2 sigma_p, "H0 excluded" if |p_hat| > 3 sigma_p; the same about 1 for H1.
- **ANSWER H1 (charge on the cosmic share)**: every scale with power is consistent with p = 1, H0 is excluded on at least one scale
  with power, and the pooled p is within 2 sigma of 1.
- **ANSWER H0 (record holds)**: every scale with power is consistent with p = 0 and the pooled p is within 2 sigma of 0.
- **ANSWER HS (no single p)**: the pooled chi2 has probability < 0.01, or two scales with power differ by more than 3 sigma.
  HS takes precedence over H1 / H0.
- Otherwise **UNRESOLVED** (pooled p and its error reported).
- A scale's p_hat with |p_hat| < 0.5 sigma of both 0 and 1 is "cannot tell" (expected for d_nl near 1).

## Per-object secondary (reported, no word)
chi2 of log10 M_lens about log10 M_pred(p) for p = 0 and p = 1, sigma_i = lensing (+ gas) error / ln 10 in quadrature with a 0.10 dex
floor; objects with sigma_i > 0.5 dropped (as CAG2). Delta chi2 = chi2(p=0) - chi2(p=1) per sample.

## Proxies (non-lensing, already on disk; zero free constants)
- A rule is **PREDICTIVE** only if its inputs are baryonic or other non-mass observables with no constant calibrated on lensing or
  total mass. It is a **STATEMENT** if it needs a total-mass estimate (lensing, HSE, SZ, M-T, count-rate M500: all calibrated on or
  equal to a total mass). H1 with d_nl is a STATEMENT by this rule (stated now).
- Proxy screen: Spearman rho of log10 q_i against each proxy within a sample: f*_measured (stars / gas), T_X (LoCuSS, CCCP, XXL),
  L_K,BCG and L_K,BCG / L_K,tot (LoCuSS), richness lambda (LoCuSS, ESH1), K0 central entropy and D_BCG (CCCP), z; permutation p
  (5000, seed 29). "Tracks q" at p < 0.01. Objects with q_i <= 0 or sigma_i > 0.5 are dropped from the screen.
- A zero-constant PREDICTIVE rule from these proxies must map the proxy to d with no fitted number. If none can be written without
  a cosmic-share or calibration constant, that is reported plainly ("no predictive rule constructible").
- No BH masses are on disk for these samples: NOT EVALUABLE.

## LCDM, same rules
- Missing-baryon fraction per scale: m = 1 - d_lens,S / Y_b with d_lens,S = sum M_N / (f_cosmic sum M_lens), Y_b = 0.90 (r500,
  bands) and 0.85 (r2500), LCDM's simulated depletion (as CAG2). Raw 1 - d_lens,S also reported.
- LCDM given the non-lensing total mass: L_S = log10(sum M_lens / sum M_nl-in-aperture) per scale (CCCP, CLASH same aperture;
  XXL NFW lens at r500,MT vs M500,MT; SPT band M_eq vs M500,SZ; ESH1 M500WL vs M500cat). That is the analogue of H1 for LCDM.

## Galaxies and groups (tabled, not fitted)
CAG6's ledger is in the bare-law currency, not form B charge, and no non-lensing total mass exists for its isolated-galaxy rows.
Tabled: ILC1 late / early A (1.02 / 1.75) and the q they imply if the law's mass at 200 kpc is all charge, against the galaxy
branch's built-in d_assumed 0.090. d for galaxies NOT EVALUABLE without a total mass.

## Hand estimate (before running)
- ESH1: FGAS500 ~0.079, measured stars f* ~0.23 -> d_nl ~0.62; L ~+0.12 in aperture -> q ~1.35 -> p ~0.6.
- eFEDS pivot: d ~0.054 x 1.37 / 0.157 ~0.47; L +0.28 -> q ~2 -> p ~0.9.
- XXL: d_nl ~0.4-0.7 at the low end, ~0.85 at the high end; p ~1 with sigma ~0.4.
- CCCP / CLASH / SPT: d_nl ~0.85-1.0, q ~0.9-1.0 -> cannot tell.
- Expected answer: H0 excluded on eFEDS / ESH1; pooled p ~0.6-1.0; H1 or UNRESOLVED; HS possible if ESH1 and eFEDS differ.

## Known-answer checks (frozen)
- KA1: CAG2 LoCuSS L_S at f* 0.034, h 0.672 = +0.0158 (+-0.001) with this lane's wrapper.
- KA2: eFEDS pivot base (f* 0.034, h 0.672) = +0.4398 (+-0.002) (CAG5).
- KA3: p = 0 with measured stars reproduces SBC1: LoCuSS -0.0216, CCCP -0.0223, CLASH -0.0406, XXL -0.0249, SPT -0.0182, eFEDS
  pivot +0.2818 (each +-0.002).
- KA4: ESH1's 62 clusters at f* 0.034 reproduce CAG2 A4's +0.206 (+-0.002).
- KA5: SPT base +0.0075 (+-0.001).
- KA6: the d_lens identity q_i = (1/(f_cosmic d_lens,i) - 1)/k_i holds to 1e-9 on every mass-aperture object.
- Footings: alt = canonical (fs mode) checked on one sample.
- **MUTATE (must bite)**: d_nl shuffled across objects within each per-object sample (CCCP, CLASH, XXL, SPT, ESH1; seed 23). The
  sum statistic hardly moves by construction, so the bite is judged on the per-object chi2 of the H1 model: summed over those
  samples it must rise by >= 9. If it does not bite, the per-object reading is NOT EVALUABLE and only the sum-level p stands.
