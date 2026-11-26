# SB1 AMENDMENT A1 (pre-result): distances from Ou+24's own catalogue

Written 2026-11-25, after FROZEN_CRITERIA.md (76de9a3cd8) and before any SB1 code, any SB1 computation and any Gaia DR4
byte. Committed alone. kappa = 1/2 FITTED; not theory closed.

## What changed and why
FROZEN_CRITERIA.md section 3 chose astroNN DR17 distances because Ou+24's parallaxes seemed not openly available. They
are: the article is Open Access (CC BY), and its supplement is public on the journal's CDN. With the owner's approval
("yeah") it was downloaded outside the repo:
- `stae034_supplemental_file.zip`, 119,885,060 bytes, sha256 1beab4d52dbc762071249ae192c706d2187b9d3ce85f1dd2f4c17e3465ebfe4a,
  holding one file `spec_plx_dr17_kin_output_new_solar6d_all_AP.fits` (209,260,800 bytes), **120,309 rows** (Ou+24's
  parent sample exactly), 245 columns.
- Only its header and row count were read. No SB1 statistic, cut or curve has been computed from it.

**A1 replaces section 3's distance source:** SB1 uses Ou+24's `spec_parallax` and `spec_parallax_err` from that file.
The parent sample is that file's 120,309 rows (Ou's own selection), so section 3's parent-sample cuts are read as
"Ou's file as published"; the disc cuts are applied by SB1 as section 3 states. Radial velocities: `VHELIO_AVG` and
`VERR` from the same file (APOGEE DR17). DR3 run: `ra_g3`, `dec_g3`, `GAIAEDR3_PMRA`, `GAIAEDR3_PMDEC`, their errors and
`pmra_pmdec_corr` from the file (EDR3 and DR3 astrometry are identical). DR4 run: the same file's ids
(`GAIAEDR3_SOURCE_ID_x`) joined to Gaia DR4 proper motions by ADQL; every other column unchanged.
The APOGEE allStarLite and astroNN downloads of section 2 are no longer needed. astroNN is not used at all.

## New check
- **K3 (frame):** SB1's own Galactocentric velocities, computed from the columns above with Ou's solar parameters, must
  match the file's `vr`, `vphi`, `vz` with median absolute difference <= 0.5 km/s on the disc sample. A failure stops the
  lane before the gate is computed (it means SB1 is not reproducing Ou's frame).

## Unchanged
The gate of section 4, the MUTATE of section 6, the timing rule of section 7, and the rule that no other distance source
may be tried after any SB1 result is seen. The gate is now a near replay of Ou+24; a PASS shows the code is right, not
that the method is.
