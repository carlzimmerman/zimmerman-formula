# ARM1: how many spiral arms should a disc grow, under the law and under a dark halo? (criteria, frozen before any ARM1 number)

Owner, 2026-12-08, in chat: "queue a spiral arm lane". Kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
On-disk data only (no download): SPARC rotation-curve mass models (`real_research/data/sparc_data/*_rotmod.dat`,
Lelli+2016 table `SPARC_Lelli2016c.mrt`) and the S4G arm classes of Buta+2015 (`real_research/data/
s4g_morph_buta2015_cvrhs.tsv`, column AC: G grand design, M multi-armed, F flocculent). Not blind: I know the
SPARC-S4G name match gives 76 galaxies, 38 with an arm class (G 4, M 22, F 12); I have not read which galaxy has which.

## Prior art (lookup 2026-12-08, web pages and abstracts only)
Swing amplification sets the preferred arm number m = kappa^2 R / (2 pi G Sigma_d X), X ~ 1 to 2 (Toomre 1981;
Carlberg & Freedman 1985; D'Onghia 2015). Hart+2018 (MNRAS, arXiv 1805.01782; 7,611 Galaxy Zoo 2 spirals) found the
halo-model prediction overshoots the counted arms by 2 to 3 and needs near-maximal discs. No published MOND-vs-halo
arm-number test was found. This lane is that test on SPARC's mass models.

## The two predictions (per galaxy, at R = 2.2 R_disk)
- kappa^2 = (2 V / R)(V / R + dV/dR) from the observed curve (Vobs; dV/dR from a straight-line fit of V on R over the
  three points nearest R, interpolated to R). Same for both theories: both must reproduce the observed rotation.
- Sigma_d = Upsilon_disk x SBdisk(R) (rotmod column, interpolated in log), Upsilon_disk = 0.5 at 3.6 micron; bulge light
  excluded from Sigma_d (it does not swing-amplify); gas not in Sigma_d (rotmod gives no gas surface density; stated).
- **Halo (LCDM):** m_H = kappa^2 R / (2 pi G Sigma_d X). The halo raises kappa, not the disc's response.
- **Law (QUMOND, nu(y) = 1/2 + sqrt(1/4 + 1/y)):** a disc perturbation's own pull is boosted. Linearising
  div[nu(|g_N|) g_N]: a wave whose wavevector lies along g_N (tightly wound arms: radial) is boosted by nu (1 + L),
  L = dln nu / dln y; one across g_N by nu. Bracket: m_L = m_H / [nu (1 + L)] (radial, primary) and m_H / nu (across).
  y = g_N / a0, g_N = (Vgas^2 + 0.5 Vdisk^2 + 0.7 Vbul^2) / R at R (SPARC's own convention). Both footings:
  a0 = 9.3603e-11 (canonical), 1.1312e-10 (alt) m/s^2.
- X = 1.5 primary; X = 1 and 2 as a bracket (all words must hold across it to stand).

## Sample cuts (before reading AC values)
SPARC Q <= 2, inclination 30 to 80 deg, the rotmod curve spans 2.2 R_disk (a point beyond it), AC present.

## Stage 1: power, before any arm class is read
For each galaxy, the observed class bin is G -> m in [1.5, 2.5], M -> m in [2.5, 6]; F is not swing-amplified
(information only). Power P = fraction of the cut sample (classes unread) where m_H and m_L (X = 1.5, primary
bracket, each footing) fall in different bins of {< 2.5, 2.5 to 6, > 6}. **If P < 0.3 on either footing: word
UNPOWERED, and the classes are not read for a word** (they are then read and printed as information, labelled so).

## Stage 2: words (only if powered)
Hit = the prediction lies in its galaxy's class bin (G or M galaxies). h_L, h_H = hit fractions. D = h_L - h_H,
bootstrap over galaxies (10,000, seed 20261208).
- **LAW PREFERRED**: D >= 0.25 and the bootstrap 2.5th percentile > 0, on both footings, primary bracket, X 1 / 1.5 / 2.
- **HALO PREFERRED**: D <= -0.25 and the 97.5th percentile < 0, same conditions.
- **NO WORD**: otherwise. Beside: the across-g bracket, the median of log(m_pred / m_mid) (m_mid 2 for G, 4 for M), the
  G-vs-M ordering (do G galaxies get lower predicted m?), and the F galaxies' predictions.

## Controls
- K1: exponential disc with a flat rotation curve (analytic kappa, Sigma): the script's m_H equals the analytic value
  within 1e-3 relative.
- K2: the law's nu (1 + L) against a finite-difference derivative of nu within 1e-6; deep-field limit nu (1 + L) ->
  nu / 2 within 1 %.
- K3: at least 15 galaxies pass the cuts with a G or M class, else NOT EVALUABLE.
- MUTATE (`arm1.py --mutate`, separate outputs): (1 - L) in place of (1 + L) must FAIL K2 -> exit 1.

## By-hand expectation (before any number)
At 2.2 R_disk SPARC spirals sit near y ~ 1, so nu (1 + L) ~ 1.1 to 1.5: the law lowers m by 10 to 35 %. With 4 G
galaxies and M's wide bin, the most likely outcome is UNPOWERED or NO WORD; LAW PREFERRED needs the halo prediction to
overshoot as Hart+2018 found. Low confidence.

## Lean
`decide` on integer instances of the hit counts, P x 1000 against 300, and D x 1000 against 250; a MUTATE file that
must fail.

## Not covered (stated)
Gas in the disc's response; arm counts (only classes); stellar velocity dispersion beyond X; bars; Upsilon other than
0.5; the screened theory's local terms (inert at these scales); galaxies without an S4G arm class.
