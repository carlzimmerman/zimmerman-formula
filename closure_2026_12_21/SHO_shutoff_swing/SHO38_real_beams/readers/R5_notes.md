# R5 notes

Coverage: 19 (source, galaxy) pairs, 16 galaxies, 23 lines (extra lines where a source joins two tracers). All 13 papers were read from their arXiv versions, not the journal versions: the text around every mention of beam, seeing, smoothing and smearing, plus the tables, not every page line by line.

**Correction words (lines):** yes 1, no 4, not_stated 18, partly 0. No source describes a beam-smearing correction it applied itself.

**Doubtful correction statements**
- NGC5985, HI in Bl04: only one figure caption calls the curve corrected; the text, the table of the curve and the footnote of Table 3 do not. Coded yes, weakly held.
- NGC5585, HI in Bl99 (curve of Cote et al. 1991, not opened): smearing is called negligible where the HI is used. Coded no.
- NGC5055 and NGC5985, Halpha in Bl04: coded no because the authors treat resolution effects in Halpha as negligible.
- NGC0891 and NGC7814 (Fr11): the curve starts from envelope tracing and is adjusted by eye to a ring model of the data. Whether the model includes the beam is not said. Coded not_stated; a reader who assumes it does would write yes.
- NGC5055 (Ba06) and NGC5005 (Ri15) admit smearing in the inner points and describe no correction. Coded not_stated.
- NGC0024 (Ch06) is the one clear statement that no correction was made.

**Not found**
- Seeing: not stated for the velocities in any Halpha paper (Da06, Di08, Bl99, Bl04, Si03; Ri15 only says good). beam columns are NF there, and used_res is a ring width or tabulated step, except Si03 (stated resolution) and Ri15 (fibre). For Da06 and Di08 it may be finer than the true resolution, because of adaptive binning.
- Beam position angle: NGC7814 (matters, the beam is 54.5 x 12.9), NGC2915, NGC6946.
- Changeover radius: only Bl99 states one (120 arcsec). For Da06 and Di08 galaxies the join to HI was made by the compiler.
- Not opened: theses of Kamphuis (2008) and Boomsma (2007), Cote et al. 1991. Di08 figures are absent from arXiv.

**Points for the merger**
- Ch06 is an HI paper (VLA, NGC 24 and NGC 45), not a Fabry-Perot one as the assignment text said.
- Ba06 in the assignment is Bt06 in the SPARC note.
- The compiled NGC5055 sampling looks like Ba06 HI alone, with no trace of Bl04 Halpha.
- Compiled spacings that do not match the ring width in the source: NGC2403, NGC4559 (14.9 against 17), NGC6946 (13.8 against a 22 arcsec velocity field), NGC5005 (6 against 5 and 10).
- The NGC0891 beam comes from Oosterloo et al. 2007; Fr11 does not repeat it, and that the full-resolution cube was used is my inference.
- used_res for the two Fr11 galaxies is the geometric mean of the beam axes, computed here.
