# HGE1 FROZEN CRITERIA: can measured hot gas lift the law onto KiDS's early types? (2026-11-19)

Written before any HGE1 script or number. Scratch (commit freeze until DR4); sha256 printed by the script. Follows ILC1
(host-free early types: law amplitude 1.75; late types 1.02). Adopts nothing. Footings never pooled; canonical primary,
alt reported. kappa = 1/2 FITTED; not theory closed.

## Model
Baryons per lens = Mgal (point, as ILC1) + hot gas, a beta model rho ∝ [1 + (r/r_c)^2]^(-3 beta / 2), beta 0.43 (Zhang+2024,
X77), r_c 5 kpc (Zhang+2025 fits 1-5 kpc), cut at k R_vir with R_vir 200 kpc (Zhang+2024 MW-mass bin 196 kpc), k in
{1 (primary: the measured range), 2, 3}. Gas mass inside the cut M_gas = f M* (same f for every lens of a set).
Law: g^2 / (a0 + g) = G M_b(<r) / r^2; M_dyn = g r^2 / G; projected to 4 G DeltaSigma (ILC1's cylinder formula, with an
analytic tail); ILC1's cells, stack, covariance, one-parameter amplitude fit. Grid f in {0, 0.1, 0.25, 0.5, 0.75, 1, 1.5,
2, 3, 4, 6}; f_need(type, k) = the f where the fitted amplitude A = 1 (linear interpolation on the grid).
Amplitude window for "fits": A in [0.89, 1.12] (0.05 dex, the record's KiDS line, both ways: stellar-mass calibration).

## Measured gas (from the record; not re-fetched)
- M1, X-ray ceiling inside 100 kpc (CFG836 from Zhang+2025 quiescent L_X 1.1 +- 0.4 e40): M_max from 1.7e10 (Z 1, kT 0.13)
  to 9.0e10 Msun (Z 0.1, kT 0.10). Generous ceiling = 9.0e10.
- M2, stack mass inside R_vir (X77 from Zhang+2024, all centrals log M* 10.5-11): 1.0e11, range 2.3e10 to 1.8e11.
- M3, type parity (Zhang+2025 Table 3, 10.5-11.0): L_QU / L_SF = 1.1 / 0.8; gas mass scales as sqrt(L) at fixed profile;
  95 % upper bound on M_gas,QU / M_gas,SF from a Monte Carlo of the two Gaussians (positive draws).

## Gates (canonical; alt reported)
- G1 (ceiling): for early types, the gas inside 100 kpc at f_need (k = 1) must be <= 9.0e10 per lens at the sample's median
  M*. Reported for k = 2, 3.
- G2 (parity): there exists f_E (early) and f_L (late) with A_E and A_L both in the window AND f_E / f_L <= the M3 bound
  (f_L = 0 allowed only if f_E = 0). Searched over the grid per k.
- G3 (stack mass): f_need M* (early, k = 1) <= 1.8e11 (M2's generous end).

## Labels
- NO VERDICT: a check fails (K1 gas mass integral vs closed form at beta = 2/3; K2 f = 0 reproduces ILC1's law amplitudes
  1.75 / 1.02 to 0.01; K3 a point mass added as "gas" with r_c -> 0 behaves as a bigger Mgal).
- GAS LIFTS THE LAW: G1, G2 and G3 all pass for k = 1.
- GAS CANNOT LIFT THE LAW: G1 or G2 fails for every k in {1, 2, 3}.
- NOT DECIDED: otherwise (say which gate and which k).

## Pre-data estimate (untrusted)
Deep regime A ∝ sqrt(M_b) suggests early types need M_b ~ 3 Mgal, i.e. f ~ 2 inside the lensing radii; the ceiling at
100 kpc is 0.28-1.4 M*; parity says the same gas in late types, which would push their A to ~0.6. I expect GAS CANNOT LIFT
THE LAW on parity, with G1 borderline.
