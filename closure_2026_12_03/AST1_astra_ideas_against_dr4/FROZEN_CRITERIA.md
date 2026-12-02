# AST1 frozen criteria: Astra's ideas against the Gaia DR4 wide-binary result

Committed alone, before any number in this lane is computed from the DR4 catalogue. Everything below is POST HOC (the DR4 numbers were released on 2026-12-02 and the registered pooled fit and binned r_b were already read by the lane lead) and INFORMATION ONLY. No test here can confirm or support a theory; nothing is adopted. kappa = 1/2 FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2). Rule 6 stays ADOPTED.

Inputs (read-only): `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` (registered primary catalogue, 7,416 pairs); DP8's registered r_b code `dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py` (model population N = 1.5e6, seed 20261216, bootstrap 100, seed 5); Astra's proxy code `sol61_push/cold_final_mile_2026_10_13/run_076/check.py` (re-implemented here, not executed, since it writes into its own folder). Code and outputs are written only in this folder. One process, `nice -n 10`, under 2 GB.

## T1. Self-similar screen versus fixed-length screen (mass split)

Idea tested: Astra's P2 filter family (AZ1 / AZ9-AZ13, KT25 lineage) keys the filter length to the system, xi = epsilon r_M with r_M = sqrt(G M / a0) (epsilon = kappa = 1/2 in KT25 / AZ1). Any acceleration-keyed law (the bare law, MOND, xi = kappa r_M) makes the boost a function of x = s_proj / r_M(M_tot) only. A fixed-length screen (the A14 chain's heat filter, ARA5's M3 distance screen, form B with a moved screen in ARA6) makes it a function of s_proj at fixed length.

- Split data and DP8's model population at the data's median total mass M* (same M* for both).
- For each half, r_b per bin with DP8's `sepbins_data` (unchanged), in (i) the registered s_proj edges [2, 3, 5, 7, 10, 15, 20, 30] kAU and (ii) x-edges = those s edges / r_M(M*) applied to s_proj / r_M(M_tot) per pair (the model population binned the same way). With x defined against r_M(M*), bin membership does not depend on a0: the two footings give identical T1 numbers; this is stated, not double-counted.
- Bins with fewer than 30 pairs in either half are dropped (same rule for both binnings; dof reported).
- D_s = sum_b (r_b^hi - r_b^lo)^2 / (sig_hi^2 + sig_lo^2) over s-bins; D_x the same over x-bins. Delta = D_s - D_x.
- Rule: Delta >= +4 reads "halves line up better in s / r_M than in s (acceleration-keyed shape reads better than a fixed length), post hoc"; Delta <= -4 the opposite; otherwise NOT DIAGNOSTIC. If either power twin (below) fails its line, the real reading is NOT DIAGNOSTIC (NO POWER) whatever Delta is.
- Power twins (planted signals on a random subsample of the model population with the data's size and mass median, cuts as DP8): P1 fixed length: vtilde x (1 + 0.06) for s_proj >= 7 kAU; P2 self-similar: vtilde x (1 + 0.06) for x >= 7 kAU / r_M(M*). Lines: P1 gives Delta <= -4 and P2 gives Delta >= +4. The amplitude 0.06 is the mean registered r_b over 5-30 kAU rounded, fixed here.

## T2. The 2026-09-04 coherence-length table against the registered r_b

Source: `hunt_2026/SUPPORT_BRIEF_FOR_ASTRA_2026-09-04_ADDENDUM.md` lines 144-150 (a brief written for Astra; its table is a monopole-phantom ratio scaled to 1.21, not a pipeline run; superseded for scoring by Amendment 14's chain). Rows xi = 0, 0.04, 0.05, 0.07, >= 0.3 pc, values at 2, 4, 6, 10, 21, 31 kAU.
- Prediction per registered bin: the row interpolated linearly in ln s at the bin's median catalogue s_proj (ends clamped at 2 and 31 kAU).
- Compared with 1 + r_b (the DR4HIS1 S7 convention, stated as the session's choice: the table does not define its estimator). chi2 = sum over the 7 bins of ((1 + r_b - pred) / sig_b)^2, no free offset, plus per-bin pulls. Footing-independent table: one comparison. No verdict word; history only. Newton (r_b = 0) chi2 printed beside.

## T3. One screen length for the binaries and for globulars / dwarfs (Astra's CE-FM-076 proxy)

Astra's proxy: sigma_pred = sigma_N sqrt(1 + S (nu - 1)), S = screen(x), x = r 2 r_M / L^2 (Astra's interpolation table), nu the exponential kernel; 3 primary outer globulars (CFG820, M/L 1.6, external field on) and 11 dwarfs (M/L 2.0, isolated and law+EFE), both footings.
- Known answer K3: reproduce Astra's run_076/results.json shared-L best, joint chi2 and dwarf / globular chi2 at that L to 1e-8 relative, both footings, both branches.
- The binary length: L_WB = the L at which the same proxy screen S equals 0.5 for a pair of mass M* at s_proj = 10 kAU (r = s). Reported with S at 5, 10, 20 kAU.
- Statistic: Delta chi2_GC = chi2_GC(L_WB) - min over L of chi2_GC (grid 0.01 pc to 1e5 pc, 2000 log points, Astra's grid), and the dwarf chi2 at L_WB beside its own minimum. Rule: Delta chi2_GC >= 9 reads "a single proxy screen length short enough to leave the 5-30 kAU binaries unscreened costs the outer globulars >= 9 in chi2 (proxy, post hoc)"; < 9 reads "no such cost in this proxy".

## T4. The kappa-tied filter length for the catalogue's pairs (a number, no label)

xi_i = (1/2) r_M(M_tot,i) per pair, both footings; median and 16-84 % range, fraction below Amendment 14's Solar-System floor (0.0243 pc canonical / 0.0268 pc alt) and the registered xi-hat (0.02428 / 0.02683 pc, on that floor). Not a test of any law: the A14 chain's xi is one length for all pairs, while xi = kappa r_M varies per pair.

## Checks and twins

- K1: DP8 code path: r_b over the full catalogue on the registered edges reproduces DR4HIS1's W5 rows (wb_score_dr4.out) to 4 decimals.
- K2: T2's interpolation returns the table's own values at the tabulated separations to 1e-12.
- K3: as in T3.
- K4: T1's x-binning with M_tot set to M* for every pair (data and model) reproduces the s-binning rows exactly (identical masks).
- Error twins that must be caught: E1 T2 table shifted by one column (values assigned to the next separation): K2 must fail. E2 T1 with the mass column of the data replaced by M1 only (wrong mass): K4-style identity still holds, so instead E2 is the sign twin: Delta computed as D_x - D_s must flip the P1 / P2 lines (both power-twin lines fail). E3 T3 with Astra's screen table shifted by one entry: K3 must fail.
- Ceiling: about 75 minutes; anything not run is written as NOT RUN with the reason.
