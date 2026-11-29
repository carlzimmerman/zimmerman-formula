# ICD1 frozen criteria: IC 1613's stars as an axisymmetric thick disc / oblate spheroid (JAM-type Jeans) and as a
# vertical-equilibrium disc, with the same treatment applied to NGC 185, Fornax and NGC 6822

2026-11-19, 15:30 EST. Written before any ICD1 script exists and before any disc model is computed against data. Not blind:
the author has read LGJ1's RESULT.md / AMENDMENTS.md / lgj1.py, Taibi et al. 2024 (MUSE IC 1613: Tables 1, 2, 3, observing
log, Sects. 3-5), Leaman et al. 2012 (WLM), the Leung et al. 2021 WLM JAM paper's data statement, and the Kirby et al. 2014
per-star catalogue header. TEST lane: adopts nothing, relabels no lane, changes no scorecard word. kappa = 1/2 FITTED; not
theory closed. Cold dark energy is a gravitating field component, never a particle. Footings canonical (a0 9.3603e-11
m/s^2) and alt (1.1312e-10), graded separately, never pooled. Form B: no external field. No git actions.

## 0. Why

LGJ1 (A3 reading) modelled IC 1613's stars as a spherical, constant-beta Jeans system: B predicts V_rms 18-20 km/s rising;
MUSE gives 12.1 / 10.4 / 9.0 falling; Delta_J -0.509 / -0.547 (STILL FAILS LOW). IC 1613 is a dIrr with an HI disc
(i 38-48 deg) and Taibi et al. detect stellar rotation (1.1 km/s/arcmin along the HI axis). If its stars are a flattened,
partly rotating body seen at intermediate inclination, the line of sight weights sigma_z (cos^2 i) and the in-plane
motions (sin^2 i) differently from a sphere. ICD1 asks whether that geometry moves the row.

## 1. Gravity

Same laws and constants as LGJ1 (code copied): Newton; form B g = g_N nu(|g_N| / a0), nu(y) = 1/2 + sqrt(1/4 + 1/y),
applied ALGEBRAICALLY to the Newtonian VECTOR field of the axisymmetric mass (g = nu(|g_N|/a0) g_N) -- the same algebraic
choice LGJ1 made for its gas curve; QUMOND's curl correction is not modelled (disclosed limit); constant-a0 MOND twin (a0
1.2e-10). Satellites (NGC 185 of M31, Fornax of the MW) get LGJ1's tidal cut: r_J from LGJ1's spherical model of the same
masses; beyond the spherical radius r_J the phantom part is frozen and radial: g = g_N + P(r_J) r_J^2 / r^2 r_hat, with
P(r_J) = (g_B - g_N)(r_J) of the spherical model. IC 1613 and NGC 6822 (field): no cut. No external field.

## 2. Mass and tracer model (mass follows light + gas)

- Stars: the published sky profile (major-axis radius, apparent axis ratio q' = 1 - eps) is expanded in Gaussians (MGE,
  NNLS fit on a log radius grid, 18-24 components) and each Gaussian is deprojected as an oblate spheroid with intrinsic
  axis ratio q_j = sqrt(q'^2 - cos^2 i) / sin i (all components share q' and i). Tracer nu = stellar luminosity density;
  stellar mass = Upsilon_V x light (SFH Upsilon, LGJ1 code, prior 0.15 dex).
- Inclination rule (all objects): i follows from the adopted intrinsic q and the observed q' (oblate):
  cos^2 i = (q'^2 - q^2) / (1 - q^2). Primary q = 0.45; brackets q = 0.30 and q = 0.60 (the dIrr intrinsic-shape bracket;
  for IC 1613 q' = 0.80 these give i = 42.2 / 39.0 / 48.6 deg, i.e. the brackets ARE Read 2016's i 39 and Oh 2015's i 48).
- Gas (IC 1613): face-on surface density from LGJ1's LITTLE THINGS moment-0 ring profile (LGJ1 code, Oh centre / PA 73.7 /
  i 48 for the deprojection), mass 1.33 M_HI (LGJ1 primary: LVD flux mass 8.107e7 at 731 kpc), expanded in Gaussians and
  placed as an oblate layer with intrinsic q_gas = 0.15 in the STELLAR symmetry plane, concentric with the stars
  (disclosed: the HI centre is ~1.5' from the optical centre; bracket below). Brackets: q_gas 0.45; gas mass Oh 2015 and map
  flux x 1.33 (as LGJ1).
- Gas (NGC 6822): M_gas = 1.33 x 2.356e5 D_Mpc^2 x 2619 Jy km/s (LVD / Putman 2021 flux), exponential face-on profile with
  R_d,gas = 2 R_d,* (R_d,* = r_h / 1.678), q_gas 0.15, in the stellar symmetry plane (disclosed: NGC 6822's HI disc is
  misaligned with its old spheroid; an axisymmetric model cannot hold both). Brackets R_d,gas = 1 x and 3 x R_d,*.
- NGC 185 / Fornax: no gas (as LGJ1).

## 3. Model A: axisymmetric Jeans (JAM-type, primary)

Cylindrically aligned velocity ellipsoid, sigma_R^2 = b sigma_z^2, b = 1 / (1 - beta_z), sigma_phi = sigma_R:
  nu sigma_z^2 (R, z) = int_z^inf nu (-g_z) dz'
  nu <v_phi^2> = b [nu sigma_z^2 + R d(nu sigma_z^2)/dR] + R nu (-g_R)
Line-of-sight second moment at sky point (x' along the line of nodes = photometric major axis, y' along the minor axis):
  Sigma V_rms^2 = int nu [ sin^2 i (sigma_R^2 sin^2 phi + <v_phi^2> cos^2 phi) + cos^2 i sigma_z^2 ] ds.
Compared with the observed V_rms = sqrt(V^2 + sigma^2) per field / bin (the total second moment, as LGJ1).
Primary beta_z = 0; brackets beta_z = -0.3 and +0.5. Reported (not graded): the mean velocity at kappa = 1
(v_phi_mean = sqrt(<v_phi^2> - sigma_R^2)) against the observed field offsets, and the kappa the observed offsets imply.

## 4. Model B: vertical-equilibrium disc (graded as a bracket of model A for FRAGILE; also reported on its own)

Stars as a thin exponential-in-z layer of scale height h_z = q R_d (R_d = major-axis r_h / 1.678; for non-exponential
profiles the same r_h rule), at the deprojected disc position of each field:
  sigma_z^2 = 1.5 pi G Sigma_dyn h_z  (the density-weighted value for a self-gravitating exponential layer),
  Sigma_dyn = nu_law(|g_N| / a0) (Sigma_* + Sigma_gas), |g_N| = sqrt(g_R^2 + (2 pi G Sigma)^2) in the plane (Newton: nu = 1),
  sigma_R^2 = b sigma_z^2, <v_phi^2> = V_c^2 + sigma_R^2 (1 + dln(Sigma sigma_R^2)/dlnR), V_c^2 = R g_R(plane, law),
  V_rms^2 = cos^2 i sigma_z^2 + sin^2 i (sigma_R^2 sin^2 phi + <v_phi^2> cos^2 phi).

## 5. Data and geometry (frozen)

**IC 1613 (graded).** MUSE (Taibi et al. 2024 Table 3, main sample) exactly as LGJ1: V = v_F - (-230.9), sigma per field,
same error propagation. Field positions from the observing-log centres (F1 01:04:49.00 +02:07:15.9; F2 01:04:40.70
+02:04:45.6; F3 01:04:29.42 +02:03:35.6) relative to the optical centre 01:04:47.8 +02:07:04 (LVD), rotated to the stellar
PA 90.49 (LVD / Higgs 2021). Photometry: exponential, r_h 7.57' (major), eps 0.20, M_V -15.12 at 731.14 kpc; D 731.14 +- 14.
Brackets: q 0.30, q 0.60; beta_z -0.3, +0.5; [M/H] -1.71, -0.71; D 759; eps 0.15 and 0.25 (at q 0.45; i re-derived);
PA 72 (HI kinematic axis, Read 2016); centre = HI centre 01:04:50.2 +02:08:26; q_gas 0.45; gas Oh 2015 / map x 1.33;
drop F1; drop F3; Model B.
**IC 1613 minor-axis sample (reported, not graded).** Kirby et al. 2014 per-star catalogue (VizieR J/MNRAS/439/1015),
members (Mmb = Y), 3 equal-number bins in elliptical radius; per bin ML mean and dispersion with the measurement errors;
V_rms^2 = sigma^2 + (V_bin - v_sys)^2 with v_sys = -230.9; model V_rms^2 averaged over the bin's stars at their sky
positions. Reported: Delta_J and the model's major/minor V_rms ratio against the data's.
**NGC 185 (control).** Geha 2010 Table 5, 14 major-axis bins (LGJ1 input file), placed on the major axis (y' = 0);
Crnojevic Sersic r_eff 2.94' (major) n 1.78, eps 0.22, M_V -15.5 at 620 kpc moved to D; D 616 +- 26; bracket 648.6.
**Fornax (control).** LGJ1's Walker 2023 M2FS members and 8 elliptical-radius bins (LGJ1 code), each star placed at its
own (x', y') (PA 42.7, eps 0.29); model V_rms^2 averaged over the bin's stars; Plummer r_h 19.9' major; D 142.56 +- 3.2.
**NGC 6822 (dIrr control).** Kirby 2014 members, 4 equal-number elliptical-radius bins, per bin ML mean + dispersion,
V_rms^2 = sigma^2 + (V_bin - v_sys)^2, v_sys = ML mean of all members; stars at their own (x', y'); centre and structure
from LVD (296.2358333, -14.78916667; PA 66.88; eps 0.28; Sersic r_h 11.95' n 0.73; M_V -15.68 at 570.16 kpc; D error
13 kpc from the 0.05 mag modulus error); Weisz 2014 SFH Upsilon. Brackets as IC 1613 where they exist (q, beta_z, [M/H],
gas scale 1x / 3x, Model B, inner 3 bins).
WLM (Leaman 2012) was the first choice; its per-star velocities are not public (Leung 2021: "by request"), so NGC 6822
replaces it.

## 6. Statistics and words (as LGJ1)

Delta_J = log10 of the weighted least-squares scale on V_rms^2 (weights 1/(2 O e)^2); stat x sqrt(chi2_red) if > 1;
s_J = sqrt(stat^2 + (k_U 0.15)^2 + (k_D sigma_logD)^2). Shape p from chi2 at the best scale (N - 1 dof).
STILL FAILS LOW: Delta_J + 2 s_J < 0. FAILS HIGH: Delta_J - 2 s_J > 0. PASSES: neither and p_shape >= 0.001.
NO VERDICT: p_shape < 0.001, or 2 s_J > 0.5, or a known-answer check fails. FRAGILE: one single bracket changes the word.
Corners (all brackets toward / away from the law together) reported, not graded. Newton and MOND twins: same numbers,
reported. Shape question answered separately: does the B disc model's V_rms FALL from F1 to F3 (yes / no, and p_shape)?
One-sidedness: Delta_J(ICD1 Model A) - Delta_J(LGJ1 A3) for IC 1613 and each control.

## 7. Known answers (must pass before any word is read)

- KA1 MGE fits: projected profile within 1 % at 0.05-4 r_h (exponential, Sersic n 1.78 / 0.73, Plummer); IC 1613 gas
  map: total mass to 1 % and enclosed-mass curve within 3 %.
- KA2 MGE field, spherical (q = 1): g_N(r) within 0.5 % of G M(<r) / r^2 (analytic Gaussian enclosed mass), 0.05-10 sigma.
- KA3 thin-disc limit: MGE of an exponential disc at q = 0.02: in-plane g_R within 3 % of Freeman at 0.5-5 R_d.
- KA4 spherical limit, stars only: q = q' = 1, beta_z = 0, Model A V_rms within 1 % of LGJ1's spherical Jeans (copied
  code, Abel nu) at IC 1613's three field radii, Newton and B canonical.
- KA5 full-pipeline spherical limit: q = q' = 1 (gas also q = 1), beta_z = 0, LGJ1's point-radius placement: Delta_J within
  0.05 dex of LGJ1 A3 for IC 1613 (-0.509 / -0.547) and within 0.03 for NGC 185 (+0.151 / +0.117) and Fornax (+0.048 /
  +0.008).
- KA6 cold thin disc: exponential stellar disc only, q = 0.05, beta_z = 0, Newton, i = 60: Model A V_rms on the major axis
  at 2 R_d within 5 % of V_c sin i.

## 8. Mutation (`--mutate`, separate outputs)

MU1 data V_rms x 1.5: Delta_J rises by 0.352 to 1e-3 (bites if any control word changes). MU2 Newton in B's slot (bites if
words change). MU3 IC 1613's fields rotated 90 deg on the sky (onto the minor axis): Model A's Delta_J must move by more
than 0.02 dex at q = 0.45 (geometry enters) and by less than 0.005 at q = q' = 1.

## 9. Hand estimate (frozen, before computing)

IC 1613 Model A form B: the disc geometry lifts Delta_J by at most ~0.15 dex (to about -0.40): STILL FAILS LOW on both
footings, not FRAGILE, because the in-plane second moment must carry B's V_c^2 (~35 km/s) at sin^2 i ~ 0.45 on fields
near the major axis. Model B about -0.3 to -0.4. The falling shape is not reproduced. Newton moves toward 0. Controls move
by less than 0.1 dex and keep their LGJ1 words.
