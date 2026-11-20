# CAG5 amendments (each logged before the result it affects)

## A1 (2026-11-19, after extraction, before any model was run): S1 membership and stars
- Extraction (`extract.out`) matches 13 clusters in Schrabback 2021 (Table 7 or 9) and Chiu 2018 Table 2: 11 ACS mosaics (Table 7,
  X-ray centres) and 1 single pointing (J0058-6145, Table 9) plus J2359-5009 (mosaic). Range z 0.58-1.13, M500,SZ 3.4e14-1.1e15.
- Chiu 2018 lists seven clusters with M_ICM but no M_star ("--"); one of them (J2359-5009) is in S1. It is KEPT (the frozen rule needs
  M_ICM only; the primary chain takes stars from the f* cells). In the measured-stars bracket its M_star / M_ICM is the median of the
  other 12 S1 clusters.
- Not matched (no Chiu 2018 entry): the other 18 Schrabback clusters, including J0615-5746 and 15 of the 16 single-pointing clusters.
  The Table 1 name J2040-5725 appears as J2040-5726 in Tables 7/8 (same cluster); it is not in Chiu 2018 either way.
- Chiu 2018's z for J0058-6145 is 0.826 against Schrabback's photometric 0.82 +- 0.03; Chiu's z is used for the gas side and
  Schrabback's for nothing else (the lensing mass is taken as tabulated).
