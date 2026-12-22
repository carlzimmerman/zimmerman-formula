# FHS2 data (fetched tables stay on disk and are not committed; they belong to their authors)

- DESI DR1 RR Lyrae: `_external_data/desi_y1_rrl_zenodo_21231356/` (Zenodo 21231356, 10.5281/zenodo.21231356, licence cc-by-4.0; arXiv:2504.02924). data_DESI-2024-0499.zip, 18,294,594 bytes,
  md5 6c2551a4ba9f88e77a9d7544e52dd425 (equal to Zenodo's), sha256 899f24e6f99a88933f0ae3b1ced5b3760bb48059cb8dc1732d3b59404aa85907. Used: DESI_DR1_RRLs.csv (speeds, distances, metallicities), fig2.csv (positions).
- `gaia_dr4_dr.csv`: Gaia DR4 rows (gaiadr4.gaia_source) at the positions of 36 DESI stars near the window, by `../fhs2_gaia_query.sh`, 39 rows, 2026-12-22, sha256 49d50363c9527bd715128b575f8716e4f95b478986d45aa8751f6192c64443f4.
- FHS1's tables (`../FHS1_far_halo_star_speeds/data/README.md`), with its Gaia DR4 rows for its own 73 stars.
