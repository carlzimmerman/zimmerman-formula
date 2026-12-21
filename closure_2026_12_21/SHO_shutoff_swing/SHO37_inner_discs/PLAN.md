# SHO37 plan: round relation or true disc field in the inner discs of SPARC (written before any number of this lane; not edited afterwards)

Governing files: FROZEN_CRITERIA.md, ADDENDUM_A7.md (rules 1 to 9), ADDENDUM_A10.md (words and conditions). Information only; no gate word moves; no kappa trial; kappa = 1/2 is FITTED.
**Not blind.** Known: SHO23's sign (disc field worse by 506 +- 120 in -2 ln L, ln a0 inside minus outside +0.362), QX8's sign, and the published paper (read in full before this plan): inner points at
-0.031 +- 0.004 dex, outer at -0.010 +- 0.002, called consistent with the field equation. No amplitude A has been seen for real data.

## 1. The two hypotheses in one number
For galaxy k and radius i: gN = [g_gas + U g_disc + B g_bulge], round pull g_r = nu(gN/a0) gN with nu(s) = 1/2 + sqrt(1/4 + 1/s) (mu = x/(1+x)).
T_i(U,a0) = ln(g_field/g_r) from SHO23's tables (non-linear Poisson equation; read only). Prediction **ln V = 1/2 [ln(g_r R) + A T_i] + distance and inclination terms.** A = 1: full field equation. A = 0: round relation.
A may leave the range 0 to 1; a value outside it, or in the middle, says that neither hypothesis describes the data.

## 2. Own estimator
- Nuisances per galaxy, Gaussian priors, integrated out (Laplace): disc and bulge mass-to-light 0.10 dex around 0.5 and 0.7, distance and inclination with catalogue errors.
- Noise in V, correlated: C_ij = e_i^2 delta_ij + f^2 V_i V_j r^|i-j| (V = fitted speed at A = 1/2, the same C for every A). f and r are fitted once at A = 1/2, the neutral point, then held.
- -2 ln L per galaxy on a grid in (A, ln a0), summed, minimised. a0 free is the baseline (the same for both footings). For each footing a0 is also held at its adopted value:
  canonical 9.36e-11, alt 1.131e-10 m/s^2 (H0 = 67.4). Never pooled.
- Error of A: 2000 resamples of whole galaxies, f and r held; half the 16 to 84 per cent range.
- Points: quality 1 or 2, inclination >= 30 deg, SHO23's rule for disc centres (|T| <= 0.3 dex, finite at all nodes; it uses no speed). **No cut on e_V/V** (SHO23 had 0.10): the cut uses the
  observed speed, so it removes low-scattered inner points and keeps high ones. The cut is a listed variant.
- Isolated galaxies; flow distances at H0 = 67.4 as in SHO23.

## 3. Pass lines (copied from A10, made exact)
"Sign" = sign of A - 1/2 (for a Gaussian likelihood the same as the sign of -2 ln L round minus field). "3 sigma" = |A - 1/2| >= 3 sigma_A.
FIELD-FAVOURED (all above 1/2) or ROUND-FAVOURED (all below 1/2) only if this holds in: (1) the own estimator; (2) the published estimator; (3) each single change of the own estimator:
gas-rich half and star-dominated half (gas share 1.33 M_HI/(1.33 M_HI + 0.5 L), limit 0.5); high and low disc central surface brightness (sample median); inner points removed (R < larger of 1 kpc and
one beam); mass-to-light prior 0.05 and 0.20 dex; external field on and off; barred galaxies removed. Else NOT DECIDED. For a footing's word the own estimator must pass with a0 free and with a0 held at that footing.
- Beam: SPARC does not list it. Proxy: two times the median spacing of the first five radii (curves are usually sampled twice per beam). A flat 30 arcsec is a second, harsher version, reported only.
- External field on: factor of equation 6 of the paper with Newtonian field 0.0061 a0 (its mean), applied to the round pull; T unchanged. T's own change is checked with a mu that sees sqrt(|grad Phi|^2 + g_ext^2).
- Bars: S4G classes on disk (real_research/data/s4g_morph_buta2015_cvrhs.tsv), family index F >= 0.5 is barred. Galaxies without an entry stay in and are counted.
Reported beside: Hubble type (0 to 4, 5 to 7, 8 to 11), points inside and outside two disc lengths, e_V/V <= 0.10, quality 1, table of A per galaxy.

## 4. Published estimator (a version of it; differences in METHOD_COMPARISON.md)
152 galaxies as published (UGC06787 dropped), all points with positive gN, catalogue distances, mass-to-light 0.5 and 0.7 fixed, gas 1.33, a0 = 1.2e-10, no nuisance fitted.
Orthogonal distance of (log gbar, log gobs) from the round relation; median over points, all points equal; D = inner median minus outer median.
Inner and outer were split by eye in the paper. Proxy: turn-over radius = first radius with V >= q Vflat, all points inner if the catalogue gives no Vflat; q (0.80, 0.85, 0.90, 0.95) is
chosen by the published median turn-over radius of 2.6 disc lengths, before any residual is looked at. Second proxy without any observed speed: R < 2.6 disc lengths.
Conversion to A: the same D from simulated data (quoted errors, mass-to-light scatter 0.10 dex, external field on) with the round relation (D0) and with the field (D1), A_pub = (D - D0)/(D1 - D0); error by resampling galaxies.
Second statistic: the paper's equation 6 fitted to the stacked inner and outer points (external field as a free number), for the data and for the simulations.

## 5. If the two disagree
One change at a time, from the published settings towards the own ones and back: e_V/V cut, disc centres, a0, distances, external field, helium, definition of inner, between-galaxy against within-galaxy comparison, nuisances off,
noise independent, weights. The change that moves A across 1/2 is named. If it takes more than one, that is said.

## 6. Systematics inside two disc lengths (shift of A, by calculation; own estimator refitted, a0 free)
Beam smearing (each fitted model curve smeared with its gas map, beam = proxy; the difference added to the data); pressure support 8 km/s with the gas length; non-circular motion (random elliptical streaming of 7 % inside two
lengths, 20 draws: mean and scatter); star thickness x2 and x0.5; gas thickness x2 and x0.5; mass-to-light gradient (0.1 dex per disc length, higher inside, held between -0.1 and +0.1 dex; and the reverse); gas profile unsmoothed; gas beyond the data;
asymmetric errors (likelihood in ln V in place of V); quasi-linear equation; molecular gas following the stars 7 %; law shape (usual relation).

## 7. Controls
- **Independent solution:** own cylindrical-grid solver (other coordinates, other layout) on every 30th galaxy (five); median |difference of T| below 0.005 dex and 95th percentile below 0.02 dex.
- **Blind mocks:** 24 mocks; the kind (field or round) and a0 (0.8 to 1.4 e-10) of each drawn from the system's random source and sealed with a printed hash; noise quoted errors plus 6 per cent correlated 0.7 per point. Verdict per mock by
  A above or below 1/2, for both estimators. Pass for the own estimator: 24 of 24 right, mean A within 0.15 of the truth for each kind. The published one: reported, "told apart" if at least 22 of 24.
- SHO23's direct-solution mocks (field kind, not blind) as a second check of A = 1.
- **Mutation:** the sign of T reversed in the analysis; the mock test must fail.
- Scripts use at most 2 processes. No Lean: the question is a measurement and holds no theorem; the scaling identities used are certified in SHO23.lean.
