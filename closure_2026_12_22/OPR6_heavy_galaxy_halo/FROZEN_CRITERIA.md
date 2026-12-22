# OPR6 frozen criteria: do real heavy galaxies allow the extra pull of a clock with mu_K of about 2 to 6 per Mpc?

2026-12-22. Committed alone, before any script of this lane exists. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10) graded apart, never pooled. Cold dark energy, never a particle. No download. mu_K in physical units per Mpc.

## 1. The question

OPR5 A1: lone pairs need mu_K of at least 2.28 (canonical) / 2.58 (alt). CLF2: the action holds up a halo of a 1e11 Msun galaxy with at most 10 per cent extra pull at its edge only up to 1.98 / 1.89. That 10 per cent is a choice. Here data replace it.

**Known before this freeze (not blind).** OPR5, CLF2, WGH1 and MK1's results. The released lensing profile of mass bins 3 and 4 was on my screen as a table of numbers, and so were NWT32R's group residuals for the law with no edge: at the published masses the data lie ABOVE it by 0.13 to 0.19 dex (canonical) and 0.09 to 0.15 dex (alt) between 0.1 and 0.45 Mpc, all four bins together. So I expect lensing to like some extra pull, and to trade it against mass. MK1's row (share fixed by a cap) liked less than 1.00 / 0.77; its halo is not the one used here. CLF3's heading: 153 SPARC galaxies end at a median of 0.29 of R_3, the farthest at 0.87. **Not seen:** any prediction of this lane's model, any fit with mu_K, any SPARC galaxy by name or mass against R_3.

## 2. The model

Constants: G = 6.6743e-11, Msun = 1.98892e30 kg, kpc = 3.0856776e19 m. R_3 = 52.7 kpc (M_b/1e10 Msun)^(1/3). mu(g) = g/(1+g) with g in units of a0; law(n) = n/2 + sqrt(n^2/4 + n) inverts mu(g) g = n.

Round body of mass M_b at the centre, clock standing inside R_3, no charge outside (CLF2 section 2). Lengths kpc, pulls a0, GM in a0 kpc^2, k = mu_K/1000 per kpc:
- r < R_3: F = r^2 mu(g) g, F' = -k^2 Xi r^2, F(0) = G M_b, Xi' = g.
- r > R_3: H = r^2 (1 - mu(h)) h = r^2 h/(1+h), H' = +k^2 Xi r^2, Xi' = h.
- Xi and Xi' continuous at R_3 (so H jumps from F: H(R_3) = r^2 g/(1+g)); Xi -> 0 at infinity (Xi ~ -C exp(-k r)/r).
- mu_K = 0 is the law itself: g = law(G M_b/r^2) inside.
**Pull and mass.** Inside, the pull is g. The clock's charge plus stiffness is what light and stars feel, so the mass inside r is M(r) = g r^2/G. Outside there is no charge: M(r) = M(R_3) for every r > R_3, and the pull is Newton's. Light and motion feel the same mass.
**Excess source,** used for real discs: N(r) = [F(r) - G M_b]/r^2, from the point body of the same M_b.

Grid: mu_K = 0, 1, 1.5, 1.89, 1.98, 2.28, 2.5, 2.58, 3, 3.5, 4.2, 5, 6.3, 8, 10. Floor: 2.28 canonical, 2.58 alt. **V** = grid values from the floor to 10.

**Known answers, before any data:** CLF2's table (pull at R_3 5, 10, 20 per cent above the law): canonical 1e9: 4.39/6.24/8.85; 1e10: 2.47/3.52/5.00; 1e11: 1.39/1.98/2.82; alt 4.19/5.95/8.43; 2.35/3.35/4.77; 1.32/1.89/2.69. Each to 0.02. If one fails, no data are read.

## 3. Heavy galaxies, chosen by mass alone

Heavy: baryonic mass of at least 5e10 Msun.
- **Lenses:** mass bins 3 and 4 of Brouwer et al. 2021, isolated lenses (log stellar mass 10.6 to 10.8 and 10.8 to 11.0). Bin 2 (mean 10.57) is under the line.
- **SPARC:** quality 1 or 2, inclination 30 degrees or more, M_b = (0.5 L[3.6] + 1.33 M_HI) x 1e9 Msun of at least 5e10. `real_research/data/SPARC_Lelli2016c.mrt`, rows with 19 fields split on blanks, counted from 0: 0 name, 2 distance (Mpc), 3 its error, 5 inclination, 6 its error, 7 L[3.6] (1e9), 13 M_HI (1e9), 17 quality. Curves `real_research/data/sparc_data/<name>_rotmod.dat`: radius (kpc), Vobs, errV, Vgas, Vdisk, Vbul (km/s), disc and bulge at mass-to-light 1; rows with Vobs > 0.

## 4. Lensing

**Data.** `real_research/data/lensing_rar/brouwer2021_rar/Fig-3_Lensing-rotation-curves_Massbin-{3,4}.txt`: column 0 radius (Mpc, H0 = 70), 1 ESD, 4 bias; ESD/bias in Msun/pc^2. Covariance `Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt`: column 4 / column 6, order (bin m, bin n, radius i, radius j), 4 x 4 x 15 x 15, with both bins and the terms between them.
**Points that vote:** the first 7 radii (0.035 to 0.223 Mpc, to about 2 R_3) of both bins, 14 points. Farther out, surroundings matter more than the halo.
**Mass.** Published definition: log10 of the mean stars + cold gas is 10.775 (bin 3) and 10.953 (bin 4) (NWT32R `BLIND.md` part c, `r32_blind.out` line "lensing-weighted mean log M_gal"). One round body of that mass per bin. The other definition, shown beside: the gate's 10.868 and 11.042, and with its early-type addition 10.971 and 11.161 (`r32_blind.out`, last table).
**Free:** one shift d (dex) of both masses together, prior 0 +- 0.2 (the authors' stated common error; R_3 moves with the mass). Nothing else. d is searched from -0.6 to +0.6.
**Prediction.** Mass in shells; a shell dM at r puts dM [1 - sqrt(1 - R^2/r^2)] inside projected R < r and all of it at R >= r. With M2(R) the projected mass, and ring edges geomspace(0.03, 3.0, 16) Mpc, ESD of a ring R1 to R2 is [integral of M2(R)/(pi R^2) 2 pi R dR - (M2(R2) - M2(R1))]/(pi (R2^2 - R1^2)).
**Statistic.** chi2_L(mu_K) = least over d of (r C^-1 r + (d/0.2)^2).

**What lies outside the edge, and neighbours.** Main arm: nothing outside R_3, no neighbours. Lenses have no neighbour above a tenth of their own mass within 3 Mpc, and ENV1 finds their company as simulated. Two more arms, each a fixed addition without a free number:
- **arm N:** measured neighbour counts (ISO1, `iso1_nb_iso.npz`, through the gate's own projection `nb_esd` in `krr1.py`), each neighbour with this lane's halo at the same mu_K;
- **arm E:** rule 6's adopted layout outside R_3 (RGK1 `rgk1_layout.npz`, variant c, z nearest 0.3): the mass it puts between R_3 and r is added for r > R_3.
Their added ESD per ring is written to a file, so another program can use it without the harness. Mass and mu_K also make neighbours heavier; that is a change of shape the arms carry only through the same mu_K, not through d.

## 5. SPARC

N(r) from section 2 at the galaxy's M_b. Pull = law(g_bar + N) with g_bar = [Vgas |Vgas| + Yd Vdisk^2 + Yb Vbul^2]/r. dV2(r) = r [law(g_bar + N) - law(g_bar)] at Yd = 0.5, Yb = 0.7 and the catalogue distance. Model: V^2 = r law(g_bar) + A dV2: **A = 0 is mu_K = 0, A = 1 is that mu_K.**
- **Points:** only radii where sqrt(1 + dV2/V0^2) - 1 is above 0.01 at mu_K = 6.3 (own footing); a galaxy needs 3 of them. All radii stay inside R_3; any beyond are dropped and named.
- **Free:** log10 Yd and Yb (prior 0.1 dex round 0.5 and 0.7), distance (catalogue error; r and each baryonic V^2 scale with D; dV2 stays with its point). Inclination is not fitted: it enters the covariance as a common error Vobs cot(i) e_i. C = diag(errV^2) + that term. A has no prior.
- Error of A per galaxy from the curvature at the minimum, times sqrt(max(1, chi2/(n - 1))).
- **Together:** weighted mean with an added scatter between galaxies (DerSimonian and Laird). A +- s per mu_K.
- D_S(mu_K) = (1 - 2A)/s^2: chi-square of A = 1 less that of A = 0.
- The number of points, r/R_3 at the last point and the size of dV2 are printed. If s > 1/3 at every mu_K up to 6.3, the text says: the curves stop too far inside R_3.

## 6. Grading, per footing

T(mu_K) = chi2_L(mu_K) - chi2_L(0) + D_S(mu_K), with D_S(0) = 0. **Z(mu_K) = sqrt(T - least T on the grid).** Always printed beside it: T itself (against mu_K = 0), chi2_L, its p-value (14 points, d has a prior so 14 degrees of freedom), and d.
- 5 or more RULED OUT, 3 to 5 STRAINED, less ALLOWED. Within 0.05 of a line: the weaker word, and FRAGILE.
- **Forecast Zf(mu_K):** the same with data equal to the model at mu_K = 0, d = 0 (lensing) and A = 0 with the same s (SPARC).

**Mocks first,** before the real lensing profile or any A is fitted: 400 lensing mocks (seed 20261222; d drawn from 0 +- 0.2, noise from C) and SPARC's A drawn from its s, planted 0 and planted 2.5. Reported: how often planted 0 puts 2.5 at 3 and at 5; how often planted 2.5 puts 0 at 3 and at 5; how often the planted value itself is put at 3 (must be at most 2 per cent, else the lane has no word). For SPARC's s the real curves' errors are needed; the script that gives s prints no A.

**Words, first that applies:**
1. **NO POWER:** Zf < 3 at every value of V up to 6.3.
2. **CANNOT TELL:** the best mu_K on the grid still fails the lensing profile (p < 0.0027) in the main arm; or one arm (main, N, E) says SHUT and another GAP LEFT.
3. **HEAVY GALAXIES SHUT IT:** every value of V RULED OUT.
4. **STRAINED:** every value of V at least STRAINED.
5. **GAP LEFT:** the rest. The range of allowed values from the floor up is given (straight lines in Z between grid values). Add **[NO TEST THERE]** if Zf < 3 at every allowed value: then the gap is left by weak data, not by agreement.

**FRAGILE** if the word changes in any of these: either lens bin alone; any one of the 14 points out; either other mass definition; prior 0.1 dex in place of 0.2; arm N; arm E; lensing alone; SPARC alone; any one SPARC galaxy out; a tie. Information only: 9 radii (to 0.41 Mpc); prior 0.3; all SPARC radii inside R_3.

## 7. Controls

1. Table of section 2. 2. The projection against a point mass and against a singular isothermal sphere cut at R_3 (closed forms), 0.5 per cent. 3. mu_K = 1e-3 returns the law to 1e-4. 4. Mass table: interpolation against a direct solution, 0.3 per cent. 5. SPARC: a planted A = 1 on noiseless curves comes back within 0.05. 6. **Sabotage,** separate output file `opr6_planted_wrong.out`: the lensing profile is replaced by the model at mu_K = 0, d = 0 with errors a tenth as large, and SPARC left out; the word must change. If the real word is SHUT, the replacement is the model at mu_K = 3.5 instead.

## 8. What each outcome means, written now

- **SHUT:** the 10 per cent is not needed: form B's equation cannot make its own heavy halos with one clock that also obeys the pairs.
- **GAP LEFT:** the collision of OPR5 A1 came from the tolerance. It does not show that such a clock exists: any missing matter round lenses looks the same as extra pull. If mu_K = 0 fits lensing worse than a value in V, that is said, with the mass shift that would do the same job.
- In no case is form B as adopted touched: its halos are put in by rule and it uses no soft clock.

Expected: SPARC no power up to about 4 (0.8). GAP LEFT 0.5, CANNOT TELL 0.25, NO POWER 0.15, STRAINED or SHUT 0.1.

Termination line: OPR6; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
