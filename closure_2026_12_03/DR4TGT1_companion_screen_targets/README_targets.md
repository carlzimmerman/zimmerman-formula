# DR4TGT1_targets.csv: companion-screening targets among clean, bright Gaia DR4 wide binaries

**Planning product, information only.** No registered word changes; nothing is adopted. kappa = 1/2 and 5.41 FITTED. The list
was chosen and ranked from **non-velocity columns only** (key guard in `tgt1_select.py`; twin TWv gives the byte-identical
list with every velocity column deleted from the inputs). No pair's relative velocity, proper-motion difference, vtilde or r_b
was read when choosing or ranking.

**What it holds.** All 1,067 pairs of the clean, bright pool (the 2,000-row cap is not reached), within 500 pc:

| | close 0.3-2 kAU (N / S) | wide 2-30 kAU (N / S) |
|---|---|---|
| sample U, d < 250 pc | 414 (208 / 206) | 341 (170 / 171) |
| sample V, 250-500 pc | 63 (27 / 36) | 249 (115 / 134) |

Pool cuts (frozen, `FROZEN_CRITERIA.md`): 0.3 <= s < 30 kAU; fainter star G <= 13.0 (PROVISIONAL, for a 10-30 m/s velocity
per epoch on a 2-4 m high-resolution spectrograph); both stars' RUWE <= the sample's lowest RUWE tercile edge (1.0198 U, 1.0122
V); angular separation > 4 arcsec; both stars not over-luminous (DR4CS1's Q2); hemisphere from the brighter star's Dec. V has no
close pair below 1 kAU at > 4 arcsec.

**Columns.** `rank`; `source_id1`, `source_id2` (Gaia DR4); `ra1`, `dec1`, `ra2`, `dec2` (deg, ICRS, 0.001 deg); `G1`, `G2`;
`bp_rp1`, `bp_rp2`; `d_pc` (pair distance of the parent sample); `s_AU` (projected separation); `theta_arcsec`; `ruwe1`, `ruwe2`;
`hemisphere` (N: brighter star Dec >= 0, for a site near +29 deg; S: Dec < 0, for a site near -29 deg); `sample` (U / V); `bin`
(close / wide); `cost_min` (PROVISIONAL cost model below).

**Order.** Greedy: at each step, the pair (cheapest remaining in its sample-and-bin queue) that adds the most precision on the
close-versus-wide rise per minute of telescope time, using per-pair variances from DR4CP1's mock skies (`tgt1_leverage.json`).
Rows of one queue are in cost order; the greedy decides how the four queues interleave. Bright, well-placed pairs come first.

**Cost model (PROVISIONAL).** 3 epochs; per star per epoch max(3, 15 x 10^(0.4 (G - 12))) min plus 5 min overhead; times the
transit airmass at latitude +28.8 / -29.3 deg. Whole list: about 2,000 h of radial-velocity time (median 98 min per pair).
Imaging adds about 10 min per star (about 360 h for the list).

**Caution.** The list alone cannot settle the rise question: `RESULT.md` shows that about 29,000 (canonical) / 20,000 (alt)
screened clean pairs would be needed for 3 sigma on a slight-boost-size rise, roughly 20-30 times this pool. What screening this
pool can give is the real companion fraction and the per-pair excess of clean, bright pairs, which the mock companion model
currently only assumes.

Rebuild: `tgt1_select.py --mode pool` then `--mode list` (see `RESULT.md`).
