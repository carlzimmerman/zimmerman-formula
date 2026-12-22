# FHS1 data fetched for this lane (the two tables stay on disk and are not committed; they belong to their authors)

Anonymous queries to the official VizieR mirror at the Center for Astrophysics (vizier.cfa.harvard.edu, asu-tsv), 2026-12-22.

- `kg_xue14_rgc40.tsv`: J/ApJ/784/170/table4 (Xue et al. 2014, SEGUE K giants), `-out=RAJ2000,DEJ2000,HRV,e_HRV,[Fe/H],eDM,Dist,e_Dist,Rgc,pRGB`,
  `Rgc=>40`, `-out.max=2000`: 670 stars. sha256 07807cc4bdbf94e39be69ab032bf4aba319182a03587832813c0e8a4d995cafd
- `rl_cohen17.tsv`: J/ApJ/849/150/rrlyrcand (Cohen et al. 2017, PTF RR Lyrae with Keck spectra), `-out=recno,Sgr,RAJ2000,DEJ2000,Dist,Nsp,RV-GSR,e_RV-GSR,Qual`,
  `-out.max=500`: 116 stars. sha256 27e811b78a978391c49d96ab3fe9f01fb26f2d1575eeffadc72a539f16fe1b21

The hashes include VizieR's own date lines, so a new download has another hash but the same rows.
Already on disk from earlier lanes: DESI DR1 MWS BHB v1.0 (RAW1), PS1 RR Lyrae (Sesar et al. 2017), DES Y6 RR Lyrae (Stringer et al. 2021),
Gaia DR4 `vari_rrlyrae` with astrometry and the DR3 to DR4 match of the BHB (OCR1, OCR1B).
