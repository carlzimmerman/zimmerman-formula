# SNL1 sources for `snl1_inputs.csv`

Read as page text only (arXiv HTML renderings); no file was downloaded or saved. Every number in the table is as
printed in the paper named in its `source` column.

| short | paper | used for |
|---|---|---|
| S15 | Smith, Lucey & Conroy 2015, MNRAS 449, 3441 (arXiv 1503.02661) | SNL-0 row; V1_S15 rows; z_src and sigma of SNL-1/2; EAGLE dark-matter masses of SNL-1/2 (Table 2); Salpeter = 1.55 x Kroupa (Sect. 4); cosmology WMAP7 |
| C18a | Collier, Smith & Lucey 2018, MNRAS 473, 1103 (arXiv 1709.01931) | primary SNL-1, SNL-2 rows: half image separation, aperture R_ap, I-band (F814W) R_e, mass and luminosity inside R_ap, Kroupa Upsilon_ref, alpha |
| C18b | Collier, Smith & Lucey 2018, MNRAS 478, 1595 (arXiv 1803.07082) | J0403 row (a fourth nearby lens, found in archival MUSE data, combined with SNELLS by the authors) |
| N17 | Newman et al. 2017, ApJ 845, 157 (arXiv 1612.00065) | not in the primary rows; Table 1 gives r-band L_Ein, lensing M/L, Kroupa (M*/L)_MW and alpha for SNL-0/1/2 (alpha_L+EAGLE 1.05/1.18/0.96; no-DM 1.25/1.40/1.30); Salpeter = 1.53 x Kroupa (Fig. 2 caption, for another sample) |

Notes.
- SNL-1/2 (C18a): the mass is quoted inside the fiducial aperture R_ap (2.38", 2.21"), not inside the HST Einstein
  radius (half separation 2.43", 2.30"). SNL1 uses R_ap as the cylinder radius. C18a gives no error on Upsilon_ref;
  blank in the table (the criteria fix how it is filled). The SNL-1 dark-matter correction is stated as about 15%;
  the authors' alpha is reproduced with S15's EAGLE masses (1.39, 2.98 x 1e10 Msun), which the table carries.
- SNL-2 (S15): R_Ein was lowered 12% (10% error) for a companion galaxy; SNL-1 lowered 4% for ellipticity.
- S15 L_Ein: Table 2 gives 7.8 (SNL-0) and 6.2 (SNL-2); the text gives 7.9 and 6.1. Table values are used.
- S15 also gives an alternative Upsilon_ref from CvD12 fits to 6dF spectra (J band: 1.27, 1.46, 1.40 for SNL-0/1/2;
  alpha 1.25, 1.25, 1.03). Held for variant V6.
- R_e bands differ by lens (J for SNL-0 and S15 rows, F814W for C18a rows, PS1 i for J0403). Not converted.
- J0403 redshifts are heliocentric (CMB frame: 0.06569, 0.19130). M_Ein error 0.4 includes systematics (0.23
  statistical). Its alpha systematic is a further +-0.17 (about 15%).
- Not read: SNL-0's later HST mass (the 1.05 +- 0.09 that C18b and N17 quote; source Smith & Lucey 2013 not opened);
  the source redshift and kpc Einstein radius of SNL-0 in N17. The S15 rows for SNL-0 are used.
- Cosmology: all four papers use WMAP7 (H0 70.4, Omega_m 0.272, Omega_L 0.728); S15 states Planck (H0 67) lowers
  alpha by about 5%. SLX1 used Auger's (H0 70, Omega_m 0.3, Omega_L 0.7) for SLACS.
