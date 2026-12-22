# R6 notes

**Coverage.** 19 rows (18 galaxies, UGC 4483 twice). Every source paper was opened; the 1990s scans have a readable text layer. Scanned tables were read from that layer, so single digits may be misread.

**Source codes that do not match the paper list.** CP90 (AJ 100, 641) is the NGC 247 paper and Ca90 (AJ 100, 394) is the NGC 7793 paper: the two codes are exchanged in the compilation. The NGC 300 curve is in neither; it is in Puche, Carignan & Bosma 1990 (AJ 100, 1468), whose radii and velocities match the compiled curve. The rows keep the assigned codes and give the paper actually read in `url`.

**How `corrected` was used.** `yes`: a model cube with the beam. `no`: the paper discusses smearing and goes on without a correction (judged negligible, or avoided). `not_stated`: silent for this galaxy. No paper outside Le12 and Le14 describes an applied correction. `no` therefore does not always mean an explicit "we did not correct".

**Doubtful readings**
- KK98-251: the cube behind the adopted curve is not named. 11.5 x 10 is read from the sampling in Fig. 6A, not from the text; beyond about 62 arcsec it looks like 26 x 21. The smearing remark is about the sister galaxy KK98 250.
- NGC 3741: five resolutions, 13 x 11 to 52 x 49; which one was adopted is not said. Beam left NF.
- Co00: the text speaks of "corrections" for ESO 444-G084 (under 2.5 km/s), but only as an estimate. If they were in fact applied, the row should be `yes`. This page was read through a page-reading tool that returns answers, not the raw text, so the wording deserves a second look. The split between Ha and HI points (DDO 161, UGCA 442) is inferred from the spacing.
- Le14: the size of the central correction (2-3 km/s) is a general statement for the sample.
- IC 2574: mean or Gaussian field for the final curve not said outright; minor axis of the unsmoothed beam reads 11.9 in the text and 11.0 in the scanned table (irrelevant after smoothing to 15 x 15).
- NGC 289 and WLM (UGCA444): the beam is very elongated (88 x 31; 16 x 11), so one number is a poor summary. The `used_res` given is the long axis.

**Curves with more than one resolution** (one row each, details in `note`)
- CamB: 24 x 22 to 80 arcsec, 40 x 38 beyond.
- NGC 289: Ha in bins of about 10 arcsec to about 63 arcsec in the compiled curve, HI 88 x 31 beyond.
- WLM: 16.17 x 10.59 inside, 83.84 x 59.11 beyond 540 (approaching) or 300 arcsec (receding).
- DDO 161: Ha slit inside about 30 arcsec, HI 13 x 13 beyond.
- NGC 7793: optical Fabry-Perot at 20 arcsec inside about 50 arcsec, HI 45 x 45 beyond.

**Not found.** Beam position angles (almost never given), seeing of the Ha spectra in Co00.
