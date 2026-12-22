# SYN12 CANDIDATES: committed alone, before any script or number of this lane

Criteria: `../FROZEN_CRITERIA_SYN12.md` (6e39b417ce). Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt never pooled.

## Record check (git grep over every tracked folder)

- 2610.24618, disc warps, discs off the centre of their halo, unequal fall of stars and cold: only SYN6 and its lead check (order of magnitude), MX1 P4 (groups, plain arithmetic), NWT9 and SYN4 (ratio of the two pulls).
- The words "edge-on disk warps" in AG4 (three copies) ask for the surface density of a sheet, another question. Nobody computed a bend for lone discs. **Go on.**
- Field of neighbours: EFT1 used the Kourkchi and Tully (2017) groups as points and Chae et al. (2021) values. Reused here as a cross-check.
- NWT28 has no RESULT yet. Its counted budget exists as an uncommitted file (`nwt28_budget.out`): M_200/M_b = 35.6, 30.3, 25.1, 29.1, 39.3, 36.0, 27.3 at lg M_b 9.5, 10, 10.5, 10.75, 11, 11.3, 11.5. Used as the heavy halo, PROVISIONAL.
- Seen before this file: the lead's hand estimate (in the criteria) and one of mine: w1 a few 1e-4 after stiffness.

## 1. Neighbours and the extra pull

- **Source:** the galaxy table of Kourkchi and Tully 2017 on disk (`campaign_fresh_gravity/CFG393_group_catalogue_rar/data/kt2017_table2.tsv` and `table3.tsv`): galaxies inside 3500 km/s. Chosen over the DESI groups on disk because it is dense in faint galaxies and has
  measured distances. Chosen over 2MRS (Tully 2015) for the same reason. The paper's discs lie further away (to 250 Mpc); the local volume stands in for their surroundings.
- **Baryons:** M_star = 0.6 L_K, gas from M_b = M_star (1 + 10^(6.63 - 0.69 lg M_star)), capped at 10 M_star. Hot gas and everything unseen left out (kind to the theory). Missing L_K: from Ksmag and the group distance.
- **Positions:** group distance (measured, else V_LS/H0 with H0 from the catalogue), members at their sky offset plus a random line-of-sight offset of the same size as the group's projected radius / sqrt 2.
- **Targets (lone discs):** type 1 or later, M_star 1e10 to 5e10, alone or brightest of their group, 6 to 30 Mpc, more than 20 degrees from the Galactic plane. Their own satellites are placed on them, so satellites do not pull (kind to the theory). Attack: M_star 1e9 to 1e10; and discs that are group members.
- **The theory's equations** (NWT9 section 2, static, K = 3H, with NWT26's xi E^n): lap phi = 4 pi G (rho_b - mean) + c eta, lap eta = div((nu - 1) grad phi), c = 4.5 xi E(0.03)^n (H0/c)^2, the sign fixed so that a lone mass reproduces `nwt26.py`'s `profile`. (nu - 1)(y) = sqrt(1/4 + 1/y) - 1/2.
  xi at NWT26's lens edge: n = 8: 1.29e4 / 1.17e4; n = 10: 1.05e4 / 9.5e3; and c = 0 (no reach limit).
- **Solve:** all galaxies at once on a periodic grid with Fourier transforms and damped iteration. Each galaxy is a small Gaussian blob. dA on a disc = its own blob's average of -grad eta, so its own mass takes part in the nonlinear sum and no self force remains. The mean density inside the catalogue sphere is
  subtracted inside that sphere. Two cell sizes for convergence.
- **Known answers:** a lone blob feels zero; two blobs far apart give the deep-regime two-body force (2/3) sqrt(G a0)/r [(M1+M2)^1.5 - M1^1.5 - M2^1.5] and its action equals its reaction; a small mass near a large one gives the closed form for a point neighbour; a lone mass with c > 0 gives `nwt26.py`'s profile.
- **Stated error of dA, one sigma, in dex:** mass scale 0.05 (half of 0.10 because the pull goes as the root), distances along the line of sight 0.07, local volume not typical 0.08, grid 0.05. Together 0.13. **"Lowered by 2 sigma" means times 0.55.** Reported beside: the field with 2.5 Mpc of extra line-of-sight scatter.

## 2. The bend

- Disc: all baryons in one exponential disc, sech^2 thickness 0.2 R_d, R_e = 1.678 R_d. R_e on the major axis = 1.35 times the Shen et al. 2003 late-type relation 0.1 M^0.14 (1 + M/3.98e10)^0.25 kpc (typed from memory, PROVISIONAL). Attack: R_e times 0.75 and 1.33 (the paper's example disc has 5 kpc).
- **Push on each ring and stiffness, both from the law:** an axisymmetric solve (Legendre series on a logarithmic grid) of the same equations for the disc alone. (a) A uniform outside baryon field on top of the disc gives the shape E(R) of the extra pull, scaled to mean dA. (b) Small ring shifts give the
  restoring force between rings, Newton plus the law. The law's stiffening is printed as a factor against Newton.
- Balance on each ring: S z + nu_h^2(R) z = E(R) - a_sys, with nu_h^2 = G M_cold(<R)/R^3 and a_sys = dA M_b/(M_b + M_cold), the common fall of disc and halo together. Only the component of dA along the disc's axis counts; axes random.
- Sign for a force on stars: the disc is pushed toward the neighbour's extra pull and the halo pulls back, so z has the sign of dA, not the opposite as in the paper. Size: the paper's formula with (DeltaG/G) a5 replaced by dA.
- Seen edge-on: the light-weighted mean of z(R) along the line of sight. Seeing left out (2 per cent in the paper). Then w1 with L = 3 R_e.
- Halos: cold mass (i) 5.41 M_b (fair share, total 6.41 M_b), (ii) NWT28's budget. rho = rho_s (r/r_s)^-g (1 + r/r_s)^(g-3), g = 0.5 and 1, r_s = R_200/c, c = 10^(0.905 - 0.101 lg(h M_200/1e12)) (Dutton and Maccio 2014).
- **When the disc has left its halo:** (a) dA - a_sys exceeds the largest pull the halo can give the whole rigid disc at any offset, or (b) the linear offset exceeds 3 R_e, beyond which the straight-line balance above is meaningless. With g = 1 the pull at the centre is 2 pi G rho_s r_s, finite; with g = 0.5 it goes to zero there and
  the disc settles further out.

## 3. Cases and the word

Cases = 2 halos x 2 slopes x 3 reaches, stiffness by the law. Most favourable = the lowest median w1. Words as frozen. For the second word: template = the paper's kind of field, a Yukawa sum (8 Mpc; also 2 Mpc) of total group masses (`logMK`), with its own 2.5 Mpc line-of-sight scatter because the authors do not know true
distances either. Correlation = the lower of Pearson and Spearman between the two axis components over targets and random axes. sum w1^2 is taken with |w1| clipped at 5 medians, so that a few extreme discs do not set the word. The 2 sigma lowering applies to both words.

## 4. Controls

As in section 4 of the criteria. Also: the ring stiffness matrix is symmetric, a rigid shift costs nothing, the average of E(R) returns (nu - 1) g_e, and with Newton stiffness and the paper's kind of halo the reduction is compared with its 0.27 (range 0.05 to 0.39).

**Limit known now:** the halo is held rigid, as in the paper. A real cold halo's centre would partly follow the disc, which lowers the bend. Not computed.

Expected: BENT TOO MUCH IF ALIGNED 0.5, SURVIVES 0.3, BENT TOO MUCH 0.12, LEAVES ITS HALO 0.03, NOT EVALUABLE 0.05.

Termination line: SYN12; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
