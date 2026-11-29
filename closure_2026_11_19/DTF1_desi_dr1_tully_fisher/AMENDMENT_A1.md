# DTF1 AMENDMENT A1 (route and bookkeeping only; written before any graded number)

1. SGA-2020 source. The Data Lab TAP service returned HTTP 502 / timeouts for the sga2020 join from RA 240 on
   (2026-11-19, ~11:30 EST). The SGA rows are instead read from the official SGA-2020 FITS file
   (portal.nersc.gov/project/cosmo/data/sga/2020/SGA-2020.fits, 715,896,000 bytes, sha256
   f5af6dd009bb69bd46f305a3fe330f4d4213171fb68ff7fc7cd7f69ba9438ef5), HDUs ELLIPSE and TRACTOR (row-aligned, SGA_ID
   checked equal), written to the same `sga.csv` with the same column names. Same catalogue, same columns; no
   selection change. The DESI spectra (pv_rows.csv, centres.csv) still come from Data Lab `desi_dr1.zpix`.
2. Grid count typo: section 5 says 20,736 configurations per footing; the product of the listed factors is
   3 x 4 x 2 x 4 x 3 x 2 x 3 x 6 = 10,368. The grid is the listed factors; only the count was mistyped.
3. Off-centre fibres: section 1 lists zwarn = 0, deltachi2 > 25, coadd_fiberstatus = 0 for them (no spectype
   requirement); the script applies exactly that (spectype GALAXY only for the centre).

Nothing else changes. kappa = 1/2 FITTED; not theory closed. Adopts nothing.
