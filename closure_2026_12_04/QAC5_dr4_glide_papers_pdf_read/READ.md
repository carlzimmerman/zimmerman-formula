# QAC5: PDF read of the two Gaia DR4 papers behind the glide (one read, information only)

- Lane: QAC5, a reading lane, 2026-12-04 (local time). Nothing is graded and nothing is adopted. QAC1's frozen labels,
  QAC3's `READ.md` and the published GLN1 note (DOI 10.5281/zenodo.24851155) stand as written; this lane edits none of
  them.
- Purpose: keep a first PDF-based read on record, so that a later revision of GLN1 (a version 2, only on the owner's
  word) can cite it as the first of two independent reads. This is **one read by one session**. It does not meet
  REFCHECK's two-route standard on its own, and it does not lift any PROVISIONAL label by itself.

## 1. What was read

| arXiv | Title | Licence (arXiv abstract page) | PDF sha256 | Bytes |
|---|---|---|---|---|
| 2612.06165v1 | Gaia Data Release 4: Global patterns in the quasar proper motions (Gaia Collaboration, Klioner et al.) | CC BY 4.0 | 19b5ed5cef22369bf419382af46634d5b3fe5a74ea5529ca305a25ff850a9763 | 2,485,597 |
| 2612.03167v1 | Gaia Data Release 4: The astrometric solution (Hernández et al., 112 authors) | CC BY 4.0 | 13e8f1f9af5d17408a5cbac2494c36a9258bd20f9c01fdd843f8f576f4cbabfb | 12,571,399 |

Both PDFs were downloaded from `https://arxiv.org/pdf/<id>` on 2026-12-04 on the owner's word in chat, into a session
scratch folder, and are **not committed** (size; the hash above identifies the file read). Text was extracted with
pdftotext 26.04.0 (poppler), with and without `-layout`. The extracts in this folder are verbatim pdftotext output,
reproduced under CC BY 4.0 with the attribution above:

- `qso_pm_table2_layout.txt`: Table 2 of 2612.06165 (page 7), `-layout`.
- `qso_pm_abstract_sect4_1_text.txt`: abstract and Sect. 4.1 of 2612.06165, plain extraction.
- `astrometry_table12_layout.txt`: Table 12 of 2612.03167 (page 30), `-layout`.
- `astrometry_sect7_4_7_5_text.txt`: end of Sect. 7.4 and Sect. 7.5 of 2612.03167, plain extraction (two-column text
  interleaves with figure captions in places; the proximity-bias sentence continues further down the text stream and
  is appended).

Read in full: the abstract, Sect. 4.1, Table 2, Sect. 7 and Appendix A of 2612.06165 (Sects. 5-6 and Appendices B-C
skimmed only); Sects. 7.4-9 and Appendix C of 2612.03167.

## 2. Table 2 of 2612.06165 against QAC3

Every Table 2 value in the layout extract equals the value QAC3 `READ.md` section 3 gives from its web read:
g_x, g_y, g_z (ICRS) -0.13 +- 0.20, -4.94 +- 0.14, -3.11 +- 0.16 microarcsec/yr; (alpha, delta) (268.5 +- 2.3,
-32.2 +- 1.6) deg; g_X +5.82 +- 0.14 microarcsec/yr, a_X 8.46 +- 0.20 km/s/Myr; g_Y -0.19 +- 0.17, a_Y -0.27 +- 0.24;
g_Z -0.33 +- 0.20, a_Z -0.48 +- 0.29; (l, b) (358.2 +- 1.7, -3.2 +- 1.9) deg; the correlations QAC3 lists (rho(alpha,
delta) -0.07, rho(g_X, g_Y) +0.00, rho(g_X, g_Z) -0.04, rho(g_Y, g_Z) -0.16, rho(l, b) -0.16; the PDF also gives the
equatorial ones, -0.03, -0.09, -0.13, which QAC3 does not list);
abs(g) 5.83 +- 0.14 microarcsec/yr; abs(a) 8.48 +- 0.20 km/s/Myr = 2.69 +- 0.06 x 10^-10 m/s^2.
Not compared item by item here: QAC3's Table 5 (clip-limit ladder) and its Sect. 5 statements.

GLN1 prints the Collaboration's radial component as 2.681 +- 0.063 x 10^-10 m/s^2, QAC3's conversion of a_X = 8.46 +-
0.20 km/s/Myr with 1 km/s/Myr = 3.16881e-11 m/s^2; the PDF's a_X is the value that conversion starts from.

## 3. Table 12 and Sect. 7.5 of 2612.03167 (not reached by QAC3)

Table 12, RMS of systematics at angular scales above the smoothing width (DR3 for the same samples in brackets);
proper motion is one component, the mean of the RMS in mu_alpha* and mu_delta:

| Sample | Scale | Parallax (microarcsec) | Proper motion (microarcsec/yr) |
|---|---|---|---|
| QSO | > 10 deg | 7.1 (7.7) | 3.2 (8.0) |
| QSO | > 7 deg | 7.5 (8.2) | 3.4 (9.1) |
| QSO | > 5 deg | 7.7 (8.7) | 3.5 (9.9) |
| QSO | > 3 deg | 8.0 (9.5) | 3.7 (11.0) |
| QSO | > 2 deg | 8.0 (10.1) | 3.8 (11.8) |
| QSO | > 1 deg | 8.0 (11.6) | 4.1 (13.4) |
| LMC (G = 16-18) | 0.1-4.5 deg | 2.9 (7.3) | - |
| LMC (G = 18-20) | 0.1-4.5 deg | 3.5 (11.4) | - |

An earlier plain extraction flattened this table into one column, and the row assignment first sent to the coordinating
session was a reconstruction. The `-layout` extract here shows the table in rows; the values agree with that
reconstruction row for row.

Sect. 7.5 statements, as the authors make them (see the text extract for the wording):
- Quasar parallaxes (1.88 million Gaia-CRF4 sources): median -46 microarcsec (DR3 -20, DR2 -28); a tentative bias
  function is given in the field `tentative_parallax_bias` (Lindegren et al. 2026), ranging -80 to -4 microarcsec for
  the CRF4 sources; it is not applied to the catalogue parallaxes.
- Quasar proper motions (G* < 20, 5 deg smoothing): the maps are visibly dominated by the pattern of the Solar System
  barycentre's acceleration; subtracting the expected effect of the Galactic acceleration, which the paper takes as
  5 microarcsec/yr towards the Galactic centre, reduces the RMS residual from 3.5 to 2.8 microarcsec/yr; the RMS
  amplitude is reduced by a factor 0.3-0.4 from DR3.
- Proximity bias: a parallax bias between sources closer than a few arcsec, up to about 13 microarcsec below 1 arcsec,
  much smaller beyond about 2 arcsec, possibly absent for G* < 13 (Appendix B.6 of Lindegren et al. 2026).
- Sect. 7.4: formal uncertainties are generally underestimated by a factor usually 1.05-1.3; no general recipe.

What these numbers are and are not: they are RMS amplitudes of smoothed sky maps of the quasar proper motions, per
component. They are not an error on the l = 1 spheroidal (glide) coefficient. Turning them into a systematic error on
the glide needs a stated rule; this lane states none.

## 4. Other notes from the same read

- 2612.03167 Appendix C: in DR4 the field `ruwe` is a rescaled quantity and the authors recommend `astrometric_gof_al`
  (z_R) as the goodness-of-fit measure in its place (Sect. 7.6).
- The parallax-bias recipe paper (Lindegren et al. 2026) was not found on arXiv on 2026-12-04; its code is public at
  `https://github.com/esa/gaia-dr4-parallax-bias-correction` (solutions A48_HX30, provisional, and A48_CY31, final).
