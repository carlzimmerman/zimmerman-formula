# FXG13 A1 frozen criteria: does action (A)'s held-charge constraint force hot systems into a concentrated layout?

2026-12-10. Carl's decision (2026-12-10): fix the gates; frozen data tests decide; Lean certifies. **Committed alone,
before any FXG13 A1 script, run or number.** Information only: adopts nothing, changes no gate word. kappa = 1/2,
5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component. No network. Peak RSS
under 6 GB.

## 0. Question and record read before freezing

FXG13 (origin 0f3e6365a1) found that a counted-once cold layout with ~0.75 of the share inside 0.2 r_ta (and ~1.4 x
the mean out to r_ta) closes G13a on all 15 keys, and that the same layout on galaxies breaks G11a. The question here:
do action (A)'s cold equations force such a layout in hot systems (faster than v*) and not in groups? Is there a
derived threshold that plays v*, or does it need a fitted number?

Read (no A1 number exists yet):
- The charge N = rho + P_x is conserved and has no outlet (DJN1). Rule 5 counts the share once.
- SHELL1 (`deepseek_push/AGENTS_2026_12_10/SHELL1`, `shell1_model.py` lines 196-214): on a held zone at frozen Phi,
  H = rho Phi + K rho^2/(2m) is constant (T3), with K = 4 pi G. The stiffness falls from mu_E = 17.02 to
  mu_L = 0.912 (canonical) / 0.759 (alt) per Mpc (CTS1 window [0.912, 1.00] / [0.759, 0.765]). The static root at
  m_L exists iff DIS = Phi^2 + (2K/m_L)(rho0 Phi + K rho0^2/(2 m_E)) >= 0. In G11a's bin-1 host, 9 of 15 shells
  (50.07 of 59.49 M_b) have no root. SHELL1 D7: unheld charge free-falls inward.
- FXG10 `shallow_root`: the root exists in shallow wells.
- OTA1's driver (`ota1_grade.py`) wraps ZN1's `zn1_fn` (ZN4's chain: the cold enclosed mass per cluster, X-COP
  included) and regrades all 15 keys, X-COP and groups in the four cells.
- G11R1's harness hook (as FXG13 and CCB1 used it).
- By hand before freezing (disclosed): dividing DIS by (K rho0 / m_L)^2 gives u^2 - 2u + r with u = m_L |Phi| / (K rho0)
  and r = m_L / m_E. For a singular isothermal sphere u = mu_L^2 r^2 (1 + ln(r_t / r)), and sigma cancels. This
  shaped T2 and T3 below.

## 1. Derivation (Lean, Mathlib, reals)

- **T1 (window).** For K, m_L, m_E, rho0 > 0 and m_L < m_E, the static root is absent iff
  u in (1 - sqrt(1 - r), 1 + sqrt(1 - r)), with u = m_L |Phi| / (K rho0) and r = m_L / m_E. Equivalently, the quadratic
  u^2 - 2u + r is negative. Roots exist for shallow wells (small u) **and** for deep ones (u >= 1 + sqrt(1 - r)).
- **T2 (no velocity key).** For a singular isothermal sphere truncated at r_t, rho = sigma^2 / (2 pi G r^2) and
  |Phi| = 2 sigma^2 (1 + ln(r_t / r)). Then u = mu_L^2 r^2 (1 + ln(r_t / r)), which does not depend on sigma, so no
  speed threshold comes out of the constraint.
- **T3 (scaling).** At fixed lambda = r / r_t, u = mu_L^2 r_t^2 lambda^2 (1 + ln(1 / lambda)), which rises with r_t.
  The window's upper edge is reached at a length set by 1/mu_L. Larger systems therefore leave the window (hold their
  charge) at smaller lambda than groups do.
- Linear Z algebra: reused from FXG13.

## 2. The derived layout and its grading

For each host, from its record layout (cold enclosed mass Mc(r) and baryons Mb(r)):
- total M(r) = Mb + Mc, and spherical Phi(r) = -G M(r)/r - integral_r^r_end G dM / r';
- rho_c(r) = dMc / dr / (4 pi r^2), the charge density, as SHELL1;
- u(r) = m_L |Phi| / (K rho_c);
- a shell inside r_ta with rho_c > 0 and u in T1's window is **unheld**.

Two brackets:
- **(F) frozen.** Nothing moves; this is the record, and SHELL1's best case.
- **(C) collapse.** The unheld charge falls inward to the centre: Mc'(r) = Mc_held(< r) + M_unheld for r > 0, and
  Mc'(r_ta) = Mc(r_ta) (counted once). This is the most concentrating outcome the constraint allows.

The derived truth lies between F and C.

Per host I report the unheld fraction of the charge inside r_ta, and r_* (the outermost unheld radius in units of
r_ta and in Mpc). Hosts: KiDS M1 / M2 / M3 clusters and X-COP (ZN4's chain, through OTA1's wrapper pattern) and
G11a bins 1-4 (G11R1's hook). Reported for both mu_L edges; the deciding values are mu_L 0.912 canonical / 0.759 alt.

Grading:
- (C) on ZN4's own chain, through OTA1's driver with a new wrapper `mode = "shell"`: all 15 keys, four cells
  (f* x h), both footings, and X-COP (pass: |mean| <= 0.05, rms <= 0.10).
- (C) on G11a with G11R1's harness: W1 CENTRAL KRR1, record 199.11 / 195.83; W0 reported.

## 3. Words

- **DERIVED THRESHOLD PLAYS v***: (C) passes G13a (|Z| <= 2 in both h cells at an f*, G-OUT-M3; all 15 keys
  reported), G11a chi2 <= record on both footings, X-COP passes, and the unheld fraction separates clusters from
  groups (clusters' unheld fraction > groups'), with no new fitted number.
- **NO DERIVED v***: the unheld fraction does not separate hot systems from groups in the needed direction, or (C)
  does not pass G13a. Each failure condition is reported separately.
- **NEEDS A FITTED THRESHOLD**: (C) restricted by hand to clusters (groups left at F) would pass G13a and keep G11a,
  and X-COP passes. I state which number would have to be fitted.

## 4. Second arm (only if cheap): CMB lensing on disk

List the CMB-lensing products and harnesses on disk (grep). If one splits C_L^phiphi by halo mass (a halo model with
a mass cut), grade a slip with (Phi + Psi)/(2 Phi) = L in halos above the v* mass; else **NOT GRADABLE ON DISK**, with
what is missing.

## 5. Controls

- K0: the wrapper's `mode = "off"` reproduces OTA1's BASE_0.034 cells (G-OUT-M3 +4.408 / +4.074, X-COP +0.0129,
  0.0750) to 1e-6. The G11a base reproduces 199.1118 / 195.8267. SHELL1's bin-1 no-root mass (50.07 of 59.49 M_b,
  canonical) is reproduced by my u-window on SHELL1's own shells to 1e-3.
- K1: the transform conserves Mc(r_ta) to 1e-9 relative. A planted SIS gives u equal to T2's closed form to 1e-3.
- MUTATE: (M1) window inverted (collapse the held shells instead): the word or the fractions must change.
  (M2) Lean twin with T1's window edge flipped must fail to build.

## 6. By-hand guess (before any A1 number)

- In clusters only the inner ~1 Mpc is unheld. Collapsing it to the centre leaves M(< R) unchanged at the outer bins,
  so G-OUT-M3 barely moves (|dZ| < 0.3), while G-IN-Mall rises sharply and X-COP fails.
- Groups (r_ta ~ 1-2 Mpc) are mostly unheld, so G11a gets worse.
- Word: **NO DERIVED v*** (wrong direction: the key is a length 1/mu_L and binds groups harder than clusters).
- CMB lensing: NOT GRADABLE ON DISK (no halo-mass split).

## 7. Files

`A1/FROZEN_CRITERIA.md` (alone first) -> `A1/fxg13a1.py` -> `fxg13a1.json` / `.out`; `A1/DEPARTURES.md`;
`A1/RESULT.md`; `A1/FXG13A1.lean`, `A1/FXG13A1_MUTATE.lean`, `*_lean.out`. No raw data, no home paths, no names.
