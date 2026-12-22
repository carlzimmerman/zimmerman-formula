# FHS1 data fetched for this lane (the tables stay on disk and are not committed; they belong to their authors)

Anonymous queries to the official VizieR mirror at the Center for Astrophysics (vizier.cfa.harvard.edu, asu-tsv), 2026-12-22.

- `kg_xue14_rgc40.tsv`: J/ApJ/784/170/table4 (Xue et al. 2014, SEGUE K giants), `-out=RAJ2000,DEJ2000,HRV,e_HRV,[Fe/H],eDM,Dist,e_Dist,Rgc,pRGB`,
  `Rgc=>40`, `-out.max=2000`: 670 stars. sha256 07807cc4bdbf94e39be69ab032bf4aba319182a03587832813c0e8a4d995cafd
- `rl_cohen17.tsv`: J/ApJ/849/150/rrlyrcand (Cohen et al. 2017, PTF RR Lyrae with Keck spectra), `-out=recno,Sgr,RAJ2000,DEJ2000,Dist,Nsp,RV-GSR,e_RV-GSR,Qual`,
  `-out.max=500`: 116 stars. sha256 27e811b78a978391c49d96ab3fe9f01fb26f2d1575eeffadc72a539f16fe1b21

The hashes include VizieR's own date lines, so a new download has another hash but the same rows.
Already on disk from earlier lanes: DESI DR1 MWS BHB v1.0 (RAW1), PS1 RR Lyrae (Sesar et al. 2017), DES Y6 RR Lyrae (Stringer et al. 2021),
Gaia DR4 `vari_rrlyrae` with astrometry and the DR3 to DR4 match of the BHB (OCR1, OCR1B).

After the result, by `../fhs1_gaia_query.sh` (anonymous queries to the public Gaia archive, gaiadr4.gaia_source, 2026-12-22; run twice, same rows):
- `gaia_dr4_rv73.csv`: DR4 astrometry and class probabilities at the positions of the 73 radial-speed stars. sha256 a7380b0796460a238fac1768bf3d75e99dca036904fb8214cfbd509e332fbff7
- `gaia_dr4_pm174.csv`: the same for the 174 proper-motion stars. sha256 902673e7f6e1edb6ac8792ae6f753b6a4acbe5aa6b59bfc8c1c598e7847ca662
