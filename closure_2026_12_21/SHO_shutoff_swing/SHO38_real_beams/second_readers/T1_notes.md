# T1 notes (second reader, blind to the first reader's table)

49 rows, 29 galaxies. `corrected`: yes 34, partly 6, not_stated 4, no 0, not found 5.

**Could not be opened**
- Begeman 1987 thesis (NGC 5033) and Broeils 1992 thesis (NGC 1003): the Groningen repository refuses the page tool. Both galaxies are NF everywhere, also under Sa96. NGC 3198 was filled from Begeman 1989, NGC 2841 from Blais-Ouellette et al. 2004.
- Verheijen & de Blok 1999 (UGC 128): publisher asks for authorisation, ADS refuses. NF.
- Atlas pages of Verheijen & Sancisi 2001: the arXiv file has only the UGC 6399 page. The other six galaxies carry the survey beam 12 x 16.
- Appendix C figures of Noordermeer et al. 2007 are not in the arXiv file: which optical points were hand-adjusted, and where optical data give way to HI, is unknown for all three galaxies.

**Ambiguous correction statements**
- VS01 ("yes"): velocity fields explicitly not corrected; the curves were read by eye from position-velocity maps with an allowance for the beam. Weaker than a model-cube correction. A stricter reader could write "partly".
- SV98 ("yes"): same data, ring curves adjusted by hand in the inner parts only; the paper still calls some curves possibly smeared.
- dB96 ("yes"): one sentence, smearing "taken into account" in the inner parts but found negligible; it could mean a check rather than a change of the points.
- dB97 ("yes", inherited from dB96): this paper itself corrects nothing and argues that none is needed.
- No05 / No07 ("partly"): HI points were never corrected; smeared inner ones were discarded and replaced by optical points, some of which were set by eye at the terminal velocity.
- Sw02 / Sw09: "yes" (model cubes) for all but the edge-on UGC 1281 and UGC 4278, whose curves come from the profile edge with no statement on the beam (not_stated). Sw02 itself holds no curves.
- NGC 2841: corrected in the thesis, but a later Ha paper suspects over-correction in the inner parts.

**Doubtful or derived numbers**
- `used_res` 30 for NGC 4051, 4088, 4157 is derived (ring spacing 20 arcsec, rings stated to be 2/3 of the beam), not read.
- NGC 2841: 25 in a table, coarser than 32 in the text of the same paper; entered as 32 x 25, major axis a lower limit.
- UGC 128 (VH93): native beam 24 arcsec, but the curve used the 40 arcsec maps according to a later paper of the same group.
- No paper gives a beam position angle. For WSRT the long axis is normally north-south; this matters for F574-1 (major axis near east-west, so nearer 13 than 33 arcsec along it).
- IC 2574: the ADS text layer misreads the beam; 14.6 x 11.9 was read from the page image.
- In No07 rows `used_res` holds two values as text (inner optical; outer HI). Optical seeing is not stated.
- `rmin`, `rmax` for VS01 and SV98 are the ends of the tabulated curve in VS01, those for NGC 3198 the ends of Table 2 of Begeman 1989.
