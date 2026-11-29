# UDP1 AMENDMENT A1 (before any residual is computed)

2026-11-19, written after listing the input rows and before the script computed any prediction or residual.

1. The file `lvd_dwarf_local_field_distant.csv` is NOT used. Its seven rows with a dispersion are five compact
   objects with r_h 4 to 30 pc (KV19-212 / 271 / 329 / 442, SUCD1: star clusters / UCDs, not low-surface-brightness
   systems), the faint Fluffy, and KDG 64 (an M81-group satellite whose host is not in the recipe). The criteria's
   "Local Volume field" therefore means the 13 dispersion rows of `lvd_dwarf_local_field.csv`.
2. Alias de-duplication (one row per object, rotation first): WLM = SPARC UGCA444 (SPARC row kept; the LVD and
   McQuinn WLM rows dropped); Holmberg II = SPARC UGC04305; DDO 154, NGC 3109, NGC 3741 are SPARC rows. McQuinn's
   plateau class R4 therefore holds Sextans A only.
3. FRIDA rows without an ALFALFA W50 (the two Janowiecki+2019 galaxies) are not in R1; AGC 114905 is R3, not R1.

Nothing else changes. Adopts nothing. kappa = 1/2 FITTED; not theory closed.
