# BHR1 addendum A1 (frozen): item 7, Gaia's dormant black holes as clues for chain closure

Committed ALONE, before any query, any read of a Gaia row for this item, and any number from data. Carl's decision
(2026-12-10): item 7 added to BHR1. Carl's decision (2026-12-10): GO on the DR4 black-hole fetch, under the conditions
below. Information only: adopts nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* FITTED. Footings never
pooled. The main criteria (FROZEN_CRITERIA.md, origin 14c9d501af) are unchanged; their constants and a0 per footing
apply here.

## 0. Blind-read check (done before this file; no Gaia row was read for it)

Against `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` and its decisions, DP1 / DP5 and the 12-01 NSS-off decision:
- The registered wide-binary read was unsealed on 2026-12-02. The NSS tables were read then for every sample
  component (45,944 ids at stage G5; DR4TIA2 INVENTORY). The NSS-off rung on DR4 exists
  (`DP3_release_day/release_2026_12_02/nss_off_rung_dr4.csv`). Which sample stars are non-single is already in the
  record, so reading NSS rows for black-hole candidates reveals nothing held blind.
- The later blind or pre-registered lanes that used NSS or epoch RVs have been scored: DR4CS1 (unsealed 12-03),
  DR4EA1, DR4RVV1 / RVV2 and DR4TIA2 all have RESULT files.
- Safeguard anyway: any fetched row whose source_id is a component of the registered wide-binary sample is dropped
  before inspection. Only the count of dropped rows is reported.

Reading: no conflict. The fetch may proceed after this file is committed.

## 1. Equations and predictions (before any number from data)

**7a. Inner orbits.** For a binary with total mass M and relative semi-major axis a, take g = G M / a^2 and y = g/a0.
- Screened (P14; a << L* = 25 pc): the orbit is Newtonian exactly, with zero shift.
- Bare law, no screen and no EFE: the effective G is multiplied by nu(y) = 1/2 + sqrt(1/4 + 1/y), so
  nu - 1 is approximately 1/y for y >> 1. The fractional shifts at fixed a and M are delta P / P = -(nu - 1)/2, and
  delta M_dyn / M_dyn = +(nu - 1) for masses inferred with Newton.
- Reported per system and per footing: g, y, nu - 1 and delta P / P.
- PREDICTED: |delta P / P| < 1e-6 for every system. Word: CONSISTENT with the Newtonian/PN limit (DRV1 S12d) if every
  measured orbit has a fractional error above the predicted shift. The DR4 period precision is reported, so it shows
  that the shift lies below any measurement. a0 appears: yes, as a vanishing correction.

**7b. Wide companions.** r_M = sqrt(G M / a0) per hole and footing. The Milky Way's field at each system is
g_MW = V_c^2 / R_GC, with V_c = 233 km/s flat (frozen constant) and R_GC from the Gaia position and parallax
(R0 = 8.2 kpc, frozen). It is reported as g_MW/a0 for context.
- Form B as adopted: Newtonian. The reasons are the 11-05 wide-binary reading (gamma = 1.000), rule 5 (a body that
  brought no charge has no halo; R6 gives X_BH << X) and the screen (r_M << L*). Form B has no EFE rule (EFH1,
  PAPER72), so g_MW does not enter form B's number.
- The bare law with no EFE would give a boost nu(g_N/a0) at r ~ r_M. That is 1.62 at r = r_M, and the deep
  circular speed is (G M a0)^(1/4).
- Test statistic per comoving companion at projected s: R = dv_tan / sqrt(2 G M_tot / s), where dv_tan =
  4.74 |delta mu| d and M_tot = the hole plus its inner companion plus the tertiary (0.8 Msun if unknown). The Newtonian
  bound orbit needs R <= 1.
- Words:
  - Newton-bound (R + 2 sigma_R <= 1);
  - unbound under Newton (R - 3 sigma_R > 1): a boost candidate OR a stream/field interloper, which cannot be
    separated for a stream member (BH3 sits in ED-2), so the word is NOT EVALUABLE for gravity;
  - NOT EVALUABLE if sigma_R > 0.3.
  - With no companion at s > r_M passing the selection, the item reads NONE FOUND.
- Resolution, frozen geometry: r_M / d in arcsec, against Gaia's ~0.4 arcsec pair resolution. The proper-motion
  difference the law predicts at s = r_M, v_deep / (4.74 d), is compared with sigma_mu at the companion's G.
- a0 appears: yes.

**7c. Population.** Form B's dynamics in clusters and the field differ from Newton only where g < a0 and outside the
screen. Hardening, mass segregation, natal kicks and stellar evolution act at g >> a0. The frozen statement is that
there is NO form-B-specific prediction for the dormant-BH mass function or for the e-P distribution. The fetched
distribution is described only (counts, m2 quantiles, e and P quantiles), with no word.

## 2. The fetch (Carl's decision (2026-12-10): GO)

Endpoint: ESA Gaia archive TAP, anonymous (`https://gea.esac.esa.int/tap-server/tap/sync`, async if a sync query
returns its cap). One connection, sequential. Generic client name. No personal identifier in any request.

- **Q0 schema (metadata only):** TAP_SCHEMA.columns for `gaiadr4.nss_masses`, `gaiadr4.nss_two_body_orbit` and
  `gaiadr4.gaia_source` (column names only). Used to fix column spellings; a renamed column is a departure, recorded.
- **Q1 candidates:** `gaiadr4.nss_masses` m JOIN `gaiadr4.gaia_source` g ON source_id, LEFT JOIN
  `gaiadr4.nss_two_body_orbit` o ON solution_id. Condition `m.m2_lower > 3` (companion more massive than 3 Msun at its
  lower bound). Columns:
  - from m: m1, m2 with bounds, fluxratio with bounds, combination_method, flag;
  - from g: ra, dec, parallax(_error), pmra, pmdec with errors, phot_g_mean_mag, bp_rp, ruwe, radial_velocity;
  - from o: period(_error), eccentricity(_error), solution_type.
  - Expected rows: tens to a few thousand; expected size < 5 MB.
- **Q2 known holes:** Gaia BH1, BH2 and BH3 by their DR3 source_ids (4373465352415301632, 5870569352746779008,
  4318465066420528000) in `gaiadr4.gaia_source` and `gaiadr4.nss_two_body_orbit`. If an id is absent in DR4, fall back
  to a 2 arcsec cone at its DR3 position from `gaiadr3.gaia_source`, recorded.
- **Q3 neighbours:** for BH1-3 and the DR4 candidates with m2_lower > 5 and parallax_over_error > 10 (at most 30
  systems, largest m2 first):
  - cone radius 5 r_M(canonical, the larger) / d;
  - |parallax - parallax_BH| < 3 sqrt(err1^2 + err2^2) + 0.1 mas;
  - 4.74 |delta mu| d < 5 km/s.
  - Expected: a few to a few hundred rows per system.
- Size cap: abort any query past 200 MB and the item past 2 GB (expected total < 20 MB). No bulk download.
- Raw rows go to the session scratch area, OUTSIDE the repository. They are read with `python3 -I`. Only derived
  tables computed here and a manifest (endpoint, query text, sha256, size, row count, UTC time) are committed.

## 3. Controls

- K-a: Kepler's law on each NSS orbit, with the NSS masses, returns a within the quoted errors. This is reported, not
  graded.
- K-b: chance co-movers. The same selection on 5 offset cones (same radius, offset by 3 cone radii) gives the
  background rate per cone. A companion count at or below background is read as NONE FOUND.
- MUTATE: a0 x 1e6 must make 7a's predicted shift exceed the period errors (the test then bites); the velocity window
  x 0 must return zero companions.

## 4. By-hand guesses

- 7a: g ~ 1e-3 - 3e-2 m/s^2, y ~ 1e7 - 3e8, shift ~ 1e-8 - 1e-7. CONSISTENT, far below the errors.
- 7b: r_M ~ 2-5e4 AU (0.1-0.2 pc), about 40-80 arcsec at the known holes. Resolution is no limit, while the
  proper-motion signal at r_M is ~0.3 mas/yr against errors of ~0.02-0.1. A few co-movers for BH3 (stream), mostly
  NOT EVALUABLE; NONE FOUND for BH1 and BH2.
- 7c: none.
