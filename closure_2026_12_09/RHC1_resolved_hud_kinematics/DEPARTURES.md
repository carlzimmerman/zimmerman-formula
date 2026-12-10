# RHC1 departures

Criteria: FROZEN_CRITERIA.md (committed alone, local 5dd075dfbd, before any download, cube read or FM number).

- **D-pre.1 (in the criteria, before any data):** download cap cut from Carl's 8 GB to 3 GB because free disk read 11 GB
  at the start, not ~17 GB. Used: 1.33 GB (three LITTLE THINGS cubes) + 30 kB of tables. (Free disk later read 104 GB
  after other lanes pruned; the cap was not raised.)
- **D-pre.2 (in the criteria):** no HUD cube other than AGC 114905 is fetchable under the rules. The Gault+2021 reduced
  cubes (HIimages.tar.gz, 166,944 kB) are behind a Cloudflare browser challenge and were not bypassed; they are named
  for Carl. The K1 mocks therefore all borrow AGC 114905's cube set-up, as the criteria allow.
- **D0 (code, before the numbers it touches):** `fm.load_cube` learned two header forms met on first read: CASA per-plane
  beams in a BEAMS table (median beam used) and AIPS beams in HISTORY ("CLEAN BMAJ= ... "). Frequency axes are turned
  into optical velocities divided by (1 + z_cube) so velocity differences are rest-frame. No result changed by choice.
- **D0b:** the frozen K1 statistic was computed exactly as written. Added as information (not in any word): the 6 mocks
  planted below i = 35 deg average -0.20 dex (FM overestimates low tilts there), which is the regime of AGC 114905.
- **D1 (post hoc, after K2's frozen FAIL):** the per-node velocities on K2's discs zig-zag (adjacent nodes, half a beam
  apart, trade velocity), so FM v2 = nodes every one beam FWHM was run for K0 and K2 (`rhc1_k0_v2.*`, `rhc1_k2_v2.*`).
  It does not rescue K2 (median 0.123, FAIL) and drops AGC 114905 to 2 nodes (quality FAIL). Reported only; the frozen
  v1 numbers stand.
- **D2 (post hoc):** K2 refit with Iorio+2017's mean i and PA held fixed, to separate geometry recovery from
  velocity recovery. The first script stalled (zero-width bounds) and was replaced by `k2_diag.py` (fixed parameters
  removed from the fit vector; FM v1 numbers unchanged: K0 re-run identical); its results are D4 (a)-(e). Information only. Iorio's rotation-curve zip (finalrot.zip, 28.6 kB, public, read by
  the availability look-up) was copied into raw/iorio/ and hashed.

- **D3 (mid-lane, from the parent session, 2026-12-09):** free disk ~67 GB, so the download cap rises to 25 GB; reduced
  products still preferred; raw visibilities allowed only for a galaxy with NO reduced product, < 10 GB each, size
  logged before fetching. Not used: the HUDs without a reachable cube DO have a reduced product (Gault+2021, behind a
  browser challenge), and the raw VLA 17A-210 route for them is the sibling lane RAW_CUBE2's (frozen bf5ae3defe), which
  RHC1's criteria keep separate. No raw visibilities were fetched; downloads stay at 1.33 GB.

- **D4 (written after Carl's Gault+2021 download and the K2 diagnostics, BEFORE any Gault HUD cube was fitted; only
  the cubes' headers had been read):** Carl's archive makes 11 HUD cubes class C (FETCH_LOG.md). The parent session asked
  that K2 be fixed first. Diagnostics on the three SPARC controls only:
  (a) with Iorio+2017's i and PA held fixed, frozen FM v1 still zig-zags between nodes half a beam apart (the ring
  velocity and NNLS ring density trade off; a near-null mode); (b) adding 3D-Barolo-style local normalisation (model
  spectrum scaled per pixel to the observed moment 0) does not remove it; (c) local normalisation with velocity nodes one
  beam apart, geometry fixed to Iorio's, recovers SPARC: DDO 87 0.029, DDO 168 0.031, DDO 154 0.015 (median |log V ratio|);
  (d) the same with free geometry (FM v3) fails: i 37.5 (DDO 168) and 31.2 (DDO 87), because local normalisation
  discards the morphology; (e) **FM v4** = stage A: i from a beam-convolved thick-disc model of the moment-0 map (NNLS
  Sigma nodes every half beam; chi^2 per beam; i error from delta chi^2 = 1), PA fixed at the moment-1 PA, then refined
  once at the kinematic PA; stage B: the 3-D local-normalised fit with i fixed at stage A, PA / v_sys / sigma / V free,
  V nodes one beam apart; Sigma_HI for the gas disc from stage A. On DDO 87 and DDO 168 stage A gives i 33 and 49
  (Iorio 43 and 62): morphology at HUD-like resolution also reads these tilts 10-15 deg low.
  **Frozen from here, before any HUD number:** FM v4 is the method for every cube (both AGC 114905 cubes reported, the
  record's C+D and Gault's, neither preferred); quality as section 3 except ">= 2 velocity nodes" (one-beam spacing);
  per-galaxy Delta as section 4. K0, K1 (30 mocks, same seeds and set-up, templates cycled over the Gault HUD cubes that
  pass quality, as section 5 says) and K2 are rerun with FM v4 against their frozen lines. K2 is expected to FAIL on
  (e); if it does, the word stays NOT EVALUABLE by section 6 and every HUD number is information. Added information
  (decided now): per galaxy the inclination i_10 at which its Delta would reach -0.10 (V scaled by sin i / sin i_10),
  and the HUD median with each galaxy's V rescaled to SPARC-calibrated tilts is NOT computed (no calibration exists).
  No further method change in this lane.

- **D5 (after the FM v4 HUD run, stated openly as a choice made after seeing numbers):** FM v4 failed on the HUDs
  themselves (6 of 11 fits at the 10-degree tilt bound or with a velocity node at 0 / > 300 km/s) and failed K0
  (-0.488 against -0.837). The frozen file's own method, FM v1, under which Carl's download made the Gault cubes class C
  "unchanged", was then run on the same 11 cubes (`rhc1_huds.*`), and the frozen K1 was run as section 5 says (templates
  cycled over the Gault cubes passing quality, `rhc1_k1g.*`). RESULT reports both; v1 leads because it is the
  pre-registered method, not because of its numbers; v4's numbers are shown in full. K1 with the Gault templates FAILS by
  its letter (NaN mocks in the frozen mean; 17 of 30 mocks fail quality); the 13 passing mocks read -0.109 +- 0.043.
  The word is NOT EVALUABLE under every version.

None of D0-D5 changes a frozen number or word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
