# KESC1 NEEDS: data each route would need that is not on disk (for the owner's GO; nothing was fetched by this lane)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Star counts are rough
orders of magnitude from general knowledge of the Gaia catalogues (PROVISIONAL), not from a query.

## Route (1), the Milky Way curve (KDR4): the data are on disk; the limits are not data volume

- On disk: the frozen DR4 curve (`release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json`), MWD1's DR4 sample
  (`../_external_data/mwd1_dr4/`, 7.1 GB), SB1's inputs (`../_external_data/sb1_dr4*`).
- What would sharpen kappa (from `kesc1.out` section 4 and D2): the curve's 3 % normalisation term is the largest term
  (removing it moves sigma(kappa)/kappa from 0.168 to 0.125 canonical); the stellar mass is small at the curve's own
  errors (10.5 % -> 2 % prior: 0.168 -> 0.162); extending to 40 kpc at today's outer errors: 0.168 -> 0.159. The
  normalisation is set by the Sun's distance and speed and the curve's tracer systematics, not by more stars.
- Beyond 13 kpc the distance scale is the record's known limit (MWD1, OCR1). A fix needs DR4's parallax zero-point
  settled for faint, distant giants and the BHB / RR Lyrae distances OCR1 has pending; no new table is named here.

## Route (3), the escape-speed curve: needs priors before data

The forecast reads WEAKER than the curve at every error level. The data would not change that until two priors exist:
the hot-gas corona's mass (one MB15 corona alone takes sigma(kappa)/kappa from 0.08 to 0.41) and the escape convention
(0.35 alone). If the owner still wants the data:
- Near the Sun (X8): Gaia DR4 `gaia_source` with `radial_velocity` (RVS, G_RVS up to about 14-16), parallax and proper
  motions with errors and correlations, `ruwe`; selection on total speed above about 300 km/s: of order 10^3 to 10^4
  stars with 6-D phase space. Anonymous TAP serves counts and small selections; a bulk asynchronous job may need a
  Gaia archive account (the owner's call; no account name is written here).
- 20-50 kpc (X2050): Gaia parallaxes do not reach these distances. Needs Gaia DR4 RR Lyrae / BHB tables (DR4's variable
  star products, columns: source_id, period, mean G, metallicity estimate where given) for photometric distances, plus
  line-of-sight velocities from a spectroscopic survey (not Gaia; DESI's Milky Way Survey or similar), of order 10^3 to
  10^4 halo stars. Not on disk.

## Route (2), the LMC: not a kappa route; data would test the frame question instead

- Not on disk: any LMC star-level DR4 sample.
- Would need: Gaia DR4 `gaia_source` within about 10-15 deg of the LMC centre (ra 78.76, dec -69.19 from the LVD row):
  source_id, ra, dec, parallax (foreground rejection), pmra, pmdec, errors and correlation, phot_g_mean_mag, bp_rp,
  ruwe, radial_velocity where present; of order 10^7 stars, several GB; a bulk download, likely an archive account or a
  partitioned anonymous query set. Line-of-sight velocities for the disc beyond the RVS limit come from external
  spectroscopy; the HI curve is external too.
- What the data would decide: reading K predicts about 81-85 km/s at 8 kpc (law with the Milky Way's field), reading S
  about 41 km/s (Newtonian beyond R_A). That is a test of the open frame question at about a factor of two, not a
  kappa measurement (kappa's effect under reading K is 2 % in v for 10 % in kappa).
