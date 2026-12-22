# T2 notes (second reader, blind to the first reader)

**Coverage.** 11 papers, 19 galaxies, 22 (source, galaxy) pairs, 27 lines (joined curves have one line per tracer). All 11 papers were opened. Files were read from copies saved by the page tool; Rh96 is a scan read by OCR, with its Table 3 checked by eye. Cote et al. 2000 was read through the page tool's summary of the publisher's HTML and its Table 2, not directly (read_level `part`).

**Not opened.** Swaters 1999 thesis (HI outer part of UGC01281); its method is taken from Sw09.

**Correction statements that are ambiguous**
- ESO444-G084 and DDO161 (Co00): the effect is called small (under 2.5 km/s for ESO444-G084) and no correction is said to be applied. Entered `no`; `not_stated` is defensible.
- HI outer points of F568-V1, F574-1 and F568-3 (dB96): dB96 says smearing was taken into account in the inner parts and was negligible; Swaters et al. 2000 say it was probably not corrected. Entered `partly`; only outer points are used in the hybrids.
- UGC01281 HI: Sw09 corrected its other galaxies with model cubes but used the profile edge for edge-on ones. Entered `no`.
- vZ97, Tr09, MC94, Rh96: no statement found about smearing of the rotation curve. Absence was checked by word search on the text layer or OCR, which can miss words.

**Doubtful resolutions**
- Seeing is not given in KN08, Da06, Di08, or Swaters et al. 2000. used_res is then the fibre (3), the ring width (4.8 and 5) or the bin (2). For Da06 and Di08 the pixel is about 1.6, so a used_res near the true seeing would be smaller than the ring width.
- dB02: used_res 6 is the resampling step of the smooth curve; the raw data have about 2.
- F574-1 HI (33 x 13) and D564-8 (36.4 x 12.8): very elongated beams; used_res is the larger axis, not the value along the major axis.

**Spacing that does not match the paper.** UGC11557 (5.6 against 2 arcsec bins), F571-8 (median 3.9 against 2) and NGC0100 (7.0 against 6). NGC0100 looks like Ha only, so Rh96 probably gives no points of the compiled curve.

**Changeover radii.** Stated only for UGC01281 (115 arcsec). DDO161 is approximate (Ha reaches almost 1 kpc, about 59 arcsec at 3.5 Mpc). Others NF. rmax for the dB01 galaxies was converted from the paper's Rmax and distance.
