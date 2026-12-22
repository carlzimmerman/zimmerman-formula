# R1 notes: Sw02, Sw09, No05, No07

**Could not be opened.** Swaters 1999 thesis (repository refused access); the journal page of Sw02 (refused) and its VizieR entry (not found); the full-figure version of No07 (link in its arXiv comments is dead). The arXiv full text of all four papers was open and keyword-searched; the data, method and individual-galaxy sections were read, not every page (`full_text` means this). The arXiv copy of No07 lacks most of its atlas, hence `part`: join radii and the individual hand-corrected optical points are visible only there.

**Swaters papers.**
- Curves were derived from cubes smoothed to a circular 30 arcsec beam. Model cubes including the beam were matched to the data, so `yes`. Points are spaced 15 arcsec and are not independent. No beam per galaxy was found in the text; the full resolution is a survey formula.
- Seven edge-on galaxies (UGC 1281, 4278, 5986, 7125, 7151, 8286, 8550; inclination 90 in Table 2) did not get this modelling. Section 3.2 mentions only removal of instrumental and random broadening. It never says outright that beam smearing was left uncorrected, so `not_stated`; `no` would be a defensible reading. The abstract is worded as if the whole sample was modelled.
- The authors doubt their own correction for UGC 8490, 7603 and 5721 and call the inner rise of UGC 7399 poorly resolved. De Blok and Bosma 2002 suspect over-correction for UGC 4325.
- Sw02 has data but no rotation curves; its rows repeat Sw09's method.

**Galaxies with Sw02 but not Sw09.** Their compiled curves are Ha/HI joins.
- De Blok and Bosma 2002 (Table 3 join radii): UGC 1281 (115 arcsec), UGC 5721 (70), DDO 64 (80). For DDO 64 that paper cites Stil 1999, not Swaters, for the HI. For UGC 4278 it says HI was not used at all. Slit 2.0 arcsec, typical seeing about 2 arcsec, curve resampled every 6 arcsec.
- UGC 11557: de Blok et al. 2001, Ha from McGaugh et al. 2001 (slit 1.5 arcsec, seeing-limited about 1 to 1.5 arcsec), outer HI from Swaters 1999. Join radius not stated.
- For these galaxies the inner curve follows the optical data, not the 30 arcsec beam.

**Noordermeer papers.**
- `partly` means different things on the two lines. Optical: smeared inner points were replaced by terminal velocities judged by eye. HI: smeared inner points were thrown away and the rest left uncorrected.
- The statement is general; the text does not list which galaxies had points corrected. UGC 11914 may have needed none.
- UGC 2487 is HI only, although an optical spectrum exists.
- Optical seeing is not stated; `1-2` is the spatial bin and is a range, not a number.
- HI `used_res` is the major axis of the full-resolution beam. Outer radii use about 30 or 60 arcsec, with unstated change-over radii. The beams are often elongated north-south, so the resolution along the galaxy's major axis depends on its position angle.
- The optical outer edges marked INFERENCE in the note column come from the compiled radii, not from the paper.
