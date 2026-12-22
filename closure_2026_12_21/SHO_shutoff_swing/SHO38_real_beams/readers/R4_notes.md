# R4 notes

**Coverage.** All 39 (source, galaxy) pairs, 35 galaxies, 56 lines (one per tracer; NGC3741 has two HI lines, one per beam). All ten papers were opened and read, plus the observing papers behind two of them.

**arXiv numbers.** Two of the numbers supplied were wrong. SG06 is astro-ph/0605542 (not 0607045); Ha14 is 1407.1744 (not 1407.4467). The others are right. Rh96 and vZ97 have no arXiv version; the ADS scans were read by OCR and their beam tables checked by eye.

**Not found**
- Halpha seeing for dB01, KN08, Ge04, the Swaters et al. 2000 curves (F568-V1, F574-1) and ESO563-G021. For dB01 and KN08, `used_res` is a bin or a fibre size, so it is a floor, not a point-spread width.
- Ge04 optical: slit, seeing and bin size in arcsec. The original optical papers (Mathewson et al. 1992; Persic and Salucci 1995) were not opened.
- Beam position angles in Ge04, Ge07, vZ97, Ha14.
- HI beams of the outer points that dB01, dB02 and KN08 took from older papers. They belong to the dB96, VH93, VdH93 and Sw02 rows of readers R1 and R2. DDO064 differs: dB02 took its HI from Stil 1999, which nobody was assigned.

**Correction statements that are ambiguous**
- SG06, marked `partly` for HI: no correction of velocities; HI inside 1.5 beams dropped; the radii (not the speeds) of the remaining HI points corrected, method not described where it is mentioned. Halpha marked `no` because smearing is called negligible.
- Ge04, marked `yes` for HI: the beam term is an average of two limits, not a full deconvolution, and the match to model cubes was by eye. The Halpha part has no statement.
- Ge07, marked `yes`: model cubes include the beam, matching by eye.
- vZ97, marked `not_stated`: smearing is mentioned only for velocity dispersions. Four of the six curves (UGC00191, UGC00634, UGC00891, UGC11820) are called not well constrained by the authors.
- Tr09, marked `not_stated`: a beam correction is given only for the inclination of the gas disc.
- Optical curves (dB01, dB02, KN08): `not_stated`. The authors treat them as the cure for HI smearing and do not discuss a residual correction.

**Doubtful readings**
- Changeover radii are stated only by dB02 and Ge07, and for UGC05750 (last point only). All others come from the point spacing. UGC06614 and the five SG06 galaxies are the least certain, since the tracers overlap. None could be set for Ge04, F568-3 or F583-4.
- D631-7: 12 arcsec spacing throughout, so the compiled curve looks like Tr09 HI only; the dB01 slit curve does not seem to be in it.
- NGC0100: dB02 says it had no HI curve, and its Halpha reaches about 153 arcsec, beyond the last compiled point. The compiled curve therefore looks like Halpha only, but its spacing is 7 arcsec, not the 6 of dB02. The role of Rh96 (38 arcsec) is unclear.
- UGC05750, UGC06614, UGC11557 and F571-8 have uneven or wider spacing than the 2 arcsec bins dB01 describes, so raw bins may have been compiled.
- Tr09 beams are very elongated (up to 57.7 x 12.0) and the rings follow the minor axis. `used_res` is the major axis; the width along the galaxy's major axis is in the note, derived here.
- For HI lines `used_res` is the beam major axis. vZ97, Tr09 and dB02 points are closer together than the resolution, so neighbours are not independent.
