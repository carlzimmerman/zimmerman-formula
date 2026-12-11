# MMR1 FROZEN CRITERIA: is form B's mass shortfall one function of one physical variable?

Written and committed alone, before any MMR1 script or number. Carl's decision (2026-12-11). Information only: adopts
nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled (canonical a0 = 9.3603e-11,
alt a0 = 1.1312e-10 m s^-2). No network; only inputs already on disk; no raw data committed. Cold dark energy is the
record's gravitating field component, never a particle.

## 1. The ratio

R = M_obs / M_B, where M_B is form B's law on the baryons alone, with no cold charge (no rule-6 layout, no share X, no
cap S), no external field: the dynamical (= lensing, no slip) mass M_B(<r) = M_b(<r) nu(g_N/a0), nu(y) = 1/2 +
sqrt(1/4 + 1/y), g_N = G M_b(<r)/r^2 from the enclosed baryons. For lensing sets M_B enters through the set's own
projection and estimator, so R is the set's own data/model amplitude at its measurement radius. Per set:

| set | objects / stacks | measurement radius r | M_obs | M_B (law on baryons only) | sigma(log R) |
|---|---|---|---|---|---|
| SPARC (control) | each galaxy with Q <= 2 and Inc >= 30 deg, QX8's loader and mask, Upsilon_disk 0.5, Upsilon_bulge 0.7 fixed (no fit) | outermost point passing the loader's mask | V_obs^2 r / G | V_bar^2 r nu(V_bar^2/(r a0)) / G | (2/ln 10) max(eV, 1)/V_obs |
| SLACS | SLX1's 70 lenses (Auger+2009 table, SHA-256 as SLX1), V band | R_E | M_E (lens data) | SLX1's own cylinder mass F_* B M_E (B = SLX1's boost with nu_B, de Vaucouleurs stars), so R = 1/(F_* B) | eF_*/F_*/ln 10 |
| KiDS-ISO | B21 KiDS-1000 isolated lenses, 4 stellar-mass bins x windows G100, G200, G300 (12 points) | the window | B21 ESD | G11R1's harness (ISO1 build, W1 counts, CENTRAL, a1 neighbours, c_F 0.013), with NS["M3_formB"] replaced by the law alone, Mb (1 + Xlaw(r/r_M)), for the lens, its neighbours and the host term | R = per-bin, per-window amplitude A of G11R1's `per_bin` (B21 covariance); sigma = (1/sqrt(w))/A/ln 10 |
| KiDS-G11a | same harness, windows G1M, G3M (8 points) | the window | as above | as above | as above |
| G13a | ZN4's chain through OTA1's driver (FXG13 A6's route), cell f* 0.034, h0672; the X73 line `V[i] = dvecN(int(i), foot, hk, pp["Mb"] + Mh)` replaced by `dvecN(int(i), foot, hk, Mb nu)` with Mb = pp["Mb"] (gas x (1 + f*)) on the chain's radius grid | OUTER band | the grader's measured amplitude A_meas (key G-OUT-M1, -M2, -M3: three stacks by MGAS500 tercile) | the grader's predicted amplitude A_pred for the law-only model | R = A_meas / A_pred; sigma = s / A_meas / ln 10 |
| X-COP | the 12 X-COP clusters (record files real_research/data/xcop) | R500 (header) | hydrostatic M_FORW(<R500) | Mgas(<R500) (1 + f*) nu, f* 0.034 (the chain's convention) | EM_FORW/M_FORW/ln 10 |

A KiDS window amplitude <= 0 drops that point (listed). Points with non-finite inputs are dropped (listed).

## 2. IMF and brackets

- Primary cell: SLACS Chabrier; clusters f* 0.034, h0672; KiDS as the harness stands.
- Brackets (each changes one input; the word gains FRAGILE if a bracket changes it): (B1) SLACS Salpeter; (B2) clusters
  and X-COP f* 0.0615 (G13a re-run at f* 0.0615); (B3) X-COP stars from the measured MSTAR profile where the file
  exists (7 clusters), f* 0.034 for the rest.
- Beside, no word: G13a INNER (G-IN-Mall) and MID (G-MID-T1..3) keys; h0686; SLACS I band.

## 3. Variables (every point, every footing)

r_ta = xta(lg M_b,tot, z) r_M from the record's layout table (RGK1 rgk1_layout.npz, variant c, nearest z; xta is an exact
power law in M_b, extended in that law beyond the table's 1e13 Msun), r_M = sqrt(G M_b,tot/a0).

| variable | definition |
|---|---|
| V1 M_b,tot | SPARC 0.5 L[3.6] + 1.33 M_HI (Lelli 2016 table, the whole L[3.6] at the disk Upsilon); SLACS M_* (per IMF); KiDS the bin's median M_gal (the harness's 10^lmG_med); clusters and X-COP M_b(<R500) (gas (1 + f*)) |
| V2 Sigma_b | M_b(<r) / (pi r^2), M_b(<r) the 3-D enclosed baryons at the measurement radius (KiDS: the point mass M_gal; SLACS: M_* times SLX1's de Vaucouleurs 3-D fraction at R_E) |
| V3 y_N | g_N/a0 = G M_b(<r) / (r^2 a0) |
| V4 V_b | sqrt(G M_b(<r)/r), the baryonic potential-depth speed at r |
| V5 r/r_ta | measurement radius over r_ta |

For a stack the variable is the stack's own weighted value (KiDS: the bin median mass at the window's log-centre
radius; G13a: the clusters weighted by their OUTER-band reference sums, the record's fbar weighting, log-mean).

## 4. The curve test (one footing at a time; x = log10 X, y = log10 R)

1. Joint monotone fit over all six sets: piecewise linear in x with 5 equally spaced knots spanning the pooled x range
   (linear beyond), slopes all >= 0 or all <= 0 (the better of the two by -2 ln L), and one intrinsic scatter sigma_int
   fitted by maximum likelihood. Per-point variance sigma_i^2 + sigma_int^2 / N_obj, with N_obj = 1 for an object and
   the number of objects in a stack (KiDS bin lens count; G13a stack cluster count).
2. ONE CURVE for variable X needs all of:
   - (a) sigma_int <= 0.20 dex;
   - (b) every set's mean pull |z_s| <= 3, z_s = sum w (y - f) / sqrt(sum w), w the inverse per-point variance;
   - (c) leave-one-set-out: refit on the other five sets and predict the held-out set; |z_LOO| <= 3 (same formula,
     sigma_int from the five-set fit) for every set with at least half its points inside the other sets' x range;
     a set with fewer is "extrapolated" and its LOO is information only;
   - (d) Spearman rank over the pooled points: |rho| >= 0.3 and p < 1e-3.
3. Reported, no grade: chi2/dof at sigma_int = 0; per-set Spearman.
4. If several variables pass, the word names the one with the smallest sigma_int; the others are listed.

## 5. Words (per footing)

- **ONE CURVE (variable X; shape)**: some variable passes 4.2.
- **NO SINGLE CURVE (sets that disagree)**: no variable passes; for each variable, the sets failing (b) or (c).
- **NOT EVALUABLE (missing inputs, listed)**: fewer than 5 of the 6 sets computed, or a K0 below fails.

FRAGILE is added when a bracket of section 2 changes the word.

## 6. Checks

- K0-SLACS: medians of F_* B over the lenses equal SLX1's M_pred/M_E: 0.537 / 0.559 (Chabrier), 0.857 / 0.884
  (Salpeter), canonical / alt, to 0.002.
- K0-KiDS: the unpatched harness (rule-6 layout, W1) gives KRR1-grade chi2 199.1117588282 / 195.8266541520 (rel 1e-9).
- K0-G13a: the unpatched chain gives G-OUT-M3 Z 4.408134 (h0672) / 4.073681 (h0686), canonical, f* 0.034, to 1e-6;
  X-COP line mean 0.0129 to 1e-4.
- K0-law: the law-only patch with nu = 1 (Newton) gives R_KiDS = data / (baryons-only Newtonian ESD) and SLACS B = 1
  exactly (SLX1's K0b).
- K-SPARC (control, reported, no gate): median R of SPARC.
- K-XCOP: M_FORW(<R500) / header M500 median, reported.
- MUTATE: 200 random permutations of (y, sigma, N_obj) across all pooled points, primary cell, both footings, the
  best variable's test re-run. BITES if at most 5% of permutations still read ONE CURVE.
- Lean: none planned (no algebra here beyond R = 1/(F_* B)); if any is added it is standard axioms, zero sorry.
- Peak RSS 4-6 GB at most; one chain at a time.

## 7. If ONE CURVE

State M_extra/M_b = (R - 1) M_B/M_b(<r) as a function of X; compare with rule 6 (share 5.41 of M_b(<r_ta), laid out to
the turnaround region) at the same radii, and with the one-stiffness requirements of the record; say whether rule 6 has
the right shape. No new physics beyond naming the target.
