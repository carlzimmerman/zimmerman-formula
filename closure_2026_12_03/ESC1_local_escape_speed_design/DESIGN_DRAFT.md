# DRAFT, NOT IN FORCE: a self-built Gaia DR4 measurement of the local escape speed (ESC1, for the owner)

**This page is a draft for the owner. Nothing in it is frozen, registered or run. No query below has been run and
nothing has been fetched.** If the owner wants it, a new lane freezes its criteria (committed alone) before any row
is fetched, and the GO line at the end is typed by the owner in chat. Information only, self-built only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## 1. What it would measure, and against what

The speed of the fastest bound stars near the Sun, read as v_esc(R0; b), beside ESC1's two predictions at each boundary
b (RESULT.md, Q1). The measurement does not choose b: the fastest bound stars reach apocentres set by the Galaxy's
potential and its surroundings. Every comparison is printed at each of ESC1's boundaries (300, 460, 800 kpc, r_ta,
infinity), and only r_ta and infinity carry a word (ESC1 criteria section 4). ESC1 found that, with the bands as frozen, the two predictions overlap at the Sun under every
convention (word NO WORD as frozen, NOT SEPARABLE under departure D1, both footings). A measurement would still be
information; it cannot split form B from LambdaCDM's predicted halo unless the halo's own band narrows (its mass
range 0.85-1.38e12 and concentration scatter set most of its width).

## 2. Selection (ADQL, written out, NOT run)

Columns as MWD1's design B lists them for `gaiadr4.gaia_source` (MWD1 FROZEN_CRITERIA section 5(b); a renamed column is
mapped by meaning from ESA's data model and logged). The WHERE keeps stars with a valid DR4 radial velocity, a parallax
good to 20 %, and a Galactocentric speed above a loose 250 km/s, computed on the server from the ICRS-to-Galactic
rotation and SB1's solar frame (R0 8.178 kpc, (v_x, v_y, v_z)_sun = (5.1, 247.3, 7.8) km/s,
`closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py`). The z_sun tilt (0.0208 kpc) is ignored in the cut only;
the offline step uses SB1's full astropy frame and the final cut v_cut = 300 km/s.

```sql
-- ESC1 DRAFT selection, NOT RUN. First run it as SELECT COUNT(*) with the same FROM / WHERE.
SELECT source_id, ra, dec, l, b, parallax, parallax_error, tentative_parallax_bias,
       pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr,
       radial_velocity, radial_velocity_error,
       phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe, logg, mh
FROM gaiadr4.gaia_source AS s
WHERE s.radial_velocity IS NOT NULL
  AND s.parallax > 0.2                       -- d < 5 kpc before the zero-point correction
  AND s.parallax_over_error > 5
  AND s.ruwe < 1.4
  AND SQRT(
        POWER( s.radial_velocity * COS(RADIANS(s.b)) * COS(RADIANS(s.l))
             - 4.74047 / s.parallax * ( ( SIN(RADIANS(27.12825)) * COS(RADIANS(s.dec))
                   - COS(RADIANS(27.12825)) * SIN(RADIANS(s.dec)) * COS(RADIANS(s.ra - 192.85948)) ) * s.pmra
                 + COS(RADIANS(27.12825)) * SIN(RADIANS(s.ra - 192.85948)) * s.pmdec ) / COS(RADIANS(s.b)) * SIN(RADIANS(s.l))
             - 4.74047 / s.parallax * ( -COS(RADIANS(27.12825)) * SIN(RADIANS(s.ra - 192.85948)) * s.pmra
                 + ( SIN(RADIANS(27.12825)) * COS(RADIANS(s.dec))
                   - COS(RADIANS(27.12825)) * SIN(RADIANS(s.dec)) * COS(RADIANS(s.ra - 192.85948)) ) * s.pmdec ) / COS(RADIANS(s.b))
               * SIN(RADIANS(s.b)) * COS(RADIANS(s.l))
             + 5.1, 2)
      + POWER( s.radial_velocity * COS(RADIANS(s.b)) * SIN(RADIANS(s.l))
             + 4.74047 / s.parallax * ( ( SIN(RADIANS(27.12825)) * COS(RADIANS(s.dec))
                   - COS(RADIANS(27.12825)) * SIN(RADIANS(s.dec)) * COS(RADIANS(s.ra - 192.85948)) ) * s.pmra
                 + COS(RADIANS(27.12825)) * SIN(RADIANS(s.ra - 192.85948)) * s.pmdec ) / COS(RADIANS(s.b)) * COS(RADIANS(s.l))
             - 4.74047 / s.parallax * ( -COS(RADIANS(27.12825)) * SIN(RADIANS(s.ra - 192.85948)) * s.pmra
                 + ( SIN(RADIANS(27.12825)) * COS(RADIANS(s.dec))
                   - COS(RADIANS(27.12825)) * SIN(RADIANS(s.dec)) * COS(RADIANS(s.ra - 192.85948)) ) * s.pmdec ) / COS(RADIANS(s.b))
               * SIN(RADIANS(s.b)) * SIN(RADIANS(s.l))
             + 247.3, 2)
      + POWER( s.radial_velocity * SIN(RADIANS(s.b))
             + 4.74047 / s.parallax * ( -COS(RADIANS(27.12825)) * SIN(RADIANS(s.ra - 192.85948)) * s.pmra
                 + ( SIN(RADIANS(27.12825)) * COS(RADIANS(s.dec))
                   - COS(RADIANS(27.12825)) * SIN(RADIANS(s.dec)) * COS(RADIANS(s.ra - 192.85948)) ) * s.pmdec ) / COS(RADIANS(s.b))
               * COS(RADIANS(s.b))
             + 7.8, 2)
      ) > 250
```

How the cut is built (so a reviewer can check it): C1 = sin(dec_G) cos(dec) - cos(dec_G) sin(dec) cos(ra - ra_G) and
C2 = cos(dec_G) sin(ra - ra_G), with the north Galactic pole at (ra_G, dec_G) = (192.85948, 27.12825) deg; then
mu_l* = (C1 pmra + C2 pmdec) / cos b and mu_b = (-C2 pmra + C1 pmdec) / cos b; v_l = 4.74047 mu_l* / parallax,
v_b = 4.74047 mu_b / parallax; U = v_r cos b cos l - v_l sin l - v_b sin b cos l, V = v_r cos b sin l + v_l cos l -
v_b sin b sin l, W = v_r sin b + v_b cos b; the Galactocentric speed adds SB1's solar velocity. The draft's first
gate (G0 below) checks this expression against astropy on synthetic stars before the COUNT is run.

## 3. Expected rows and download size (from what is on disk only)

- On disk (`closure_2026_12_03/MWD1_milky_way_decision_design/products/PRODUCTS_SCAN.md`): DR4 valid radial
  velocities 84,672,577 (DR3: 33,812,183); about 100 bytes per row uncompressed for a column set like the one above;
  about 8-10 GB for all 84.7 M rows. MWD1's frozen COUNT (red giants, |b| < 15) returned 24,615,914.
- **Upper bound:** the WHERE keeps a subset of the 84.7 M valid-RV rows, so at most about 8.5 GB.
- **The expected count after the cut: NOT ON DISK.** Neither the number of DR4 stars above a Galactocentric 250 or
  300 km/s nor the fraction with parallax_over_error > 5 is in the repo's files. The COUNT query decides it before
  any row is fetched.
- **Tail stars needed (ESC1 Monte Carlo, error-free):** for a statistical error near ESC1's 2 % floor (about 11 km/s)
  roughly 300-1,000 tail stars if k is known, 1,000-3,000 with a k prior of width 1 or flat on [0.1, 10] (k 2.5 to 4
  being the harder cases). Velocity errors and the k prior are expected to dominate (gates G2, G3).
- Proposed stop: 5,000,000 rows (about 0.5 GB at 100 bytes per row); above it the fetch waits for the owner.

## 4. Estimator

- Galactocentric speeds offline in SB1's astropy frame, parallax corrected by `tentative_parallax_bias` (sign per ESA's
  data model), distances 1 / parallax inside parallax_over_error > 5 (and > 10 as a gate variant).
- Tail model: f(v) proportional to (v_esc - v)^k on [v_cut, v_esc], v_cut = 300 km/s, convolved with each star's own
  speed error (propagated from parallax, proper motion and RV errors with the pm correlation); posterior mode in
  (v_esc, k) with the k prior frozen before any velocity is read (ESC1's Monte Carlo shows how much the prior sets the
  error: RESULT.md Q3).
- Output: v_esc(R0) with its error, beside both predictions at each boundary; the word rule of ESC1 section 4 applied
  with the measured error in place of sigma_req (a new lane freezes it).

## 5. Gates and twins that must pass before any velocity of the real sample is read

- **G0 (cut expression):** the server-side speed above equals astropy's Galactocentric speed in SB1's frame within
  1 km/s on 10,000 synthetic stars across the sky (z_sun tilt included in astropy only); the 250 km/s pre-cut loses no
  synthetic star whose astropy speed exceeds 280 km/s.
- **G1 (injection and recovery, error-free):** ESC1's Monte Carlo reproduced: k fixed, N 10,000, median within 1 % of
  the truth.
- **G2 (with errors):** synthetic tails at the sample's own error distribution (drawn from the fetched errors only, never
  the velocities), truths v_esc in {500, 550, 600} and k in {1, 2.5, 4}: the convolved estimator recovers each truth
  within its stated error in 68 % +- 10 % of realisations.
- **G3 (wrong twin):** the same mocks fitted WITHOUT the error convolution must show a bias larger than the stated
  error (the twin must fail; if it does not, the error budget is not doing its job and the lane stops).
- **G4 (frame twin):** SB1's frame check (the Sun at rest at its own position) passes; R0 in {8.122, 8.178, 8.275, 8.34}
  changes the answer by less than its statistical error, else the R0 range is carried as a systematic.
- **G5 (distance twin):** parallax_over_error > 5 and > 10 give v_esc within one combined error.
- **G6 (power):** the tail count after the final cut must reach the count ESC1 says is needed for sigma_req on the
  footing in question (RESULT.md Q3); below it the lane reads NO POWER on that footing and no word is printed.

## 6. GO line (for the owner to type, only if he wants it)

`GO ESC1 FETCH <date> owner "<owner's words>": a new lane freezes the ESC1 DR4 escape-speed design of closure_2026_12_03/ESC1_local_escape_speed_design/DESIGN_DRAFT.md (sha256 <...>) as its criteria, committed alone; then one COUNT query with the draft's FROM / WHERE, stop above 5,000,000 rows; then logged-in chunked TAP jobs on gaiadr4.gaia_source with the draft's columns and WHERE, kept outside the repo; information only, self-built only; no other table; no wide-binary file touched; the release-day session's login used only through the DP9 hook.`

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
