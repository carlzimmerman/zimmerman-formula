# R2 notes

71 lines: 28 VS01, 28 SV98 (same curves), 8 dB96, 2 dB97, 3 VH93, 1 VdH93, 1 VB99; 40 galaxies in all.

**Could not be opened**
- VB99 (UGC 128, Ap&SS 269, 673): publisher page needs a cookie sign-in step, no arXiv version found. Abstract only, seen through search results; no beam, no correction statement.
- Full atlas of VS01 (104 pages, per-galaxy beams): the NRAO preprint link is dead, A&A refuses the page tool, the arXiv version holds only the UGC 6399 atlas page. All other VS01 beams are the survey formula 12 x 12/sin(dec), worked out from the listed declinations. For UGC 6399 the formula gives 12 x 15.4 against 12.9 x 16.6 in its atlas page, so expect errors of about 1 arcsec.
- Bottema 1995 and 1996 (origin of the NGC 4013 data): not found openly.
- Verheijen's 1997 thesis: not found in search.

**Which cube each VS01 curve used is not stated galaxy by galaxy.** The paper says cubes exist at native, 30 and 60 arcsec, that ring widths are 2/3 of the beam (10, 20, 40), and that some curves join sharp inner and smooth outer data. `used_res` is therefore NF except NGC 3992 (60, stated by Bottema and Verheijen 2002). The value implied by the spacing is in `note` as `inferred_res=`; beam cells are NF where that implied value is 30. This inference is mine, not the authors'. NGC 4138 (30 arcsec spacing) fits no ring width.

**Correction statements that are ambiguous**
- VS01: the velocity fields were explicitly not corrected (signal too low). The curves were then read by eye from the major-axis PV diagrams, allowing for beam, channel width and random motions. Entered as `yes`, but it is a visual allowance, not a calculation, and its size is not given. A stricter reader could enter `partly`. NGC 4013 is `not_stated`.
- SV98 describes the same curves as tilted-ring curves adjusted for smearing in the inner regions (`partly`), and still warns that some may be smeared.
- VS01 Table 4 gives a first point at 10 arcsec for NGC 3949 and at 20 for NGC 4100; the compiled curves start at 20 and 30, so the compilation dropped inner points there.
- dB96: smearing was taken into account in the inner parts and called negligible (a few per cent at most), with no procedure. Entered as `partly` (inner points). dB97 reuses these curves and argues from model cubes that smearing does not dominate.
- VH93: nothing said for the curves. The PV cuts may come from 24 or 40 arcsec data; only UGC 128 has a stated value (40, from de Blok and McGaugh 1996).

**Other**
- VdH93 is the same paper as VH93. Its scan was read by OCR; the beam table was checked by eye.
- WSRT beams in dB96 are 13 x 33 to 39 arcsec, position angle not given.
- Compiled inner spacings of 1 to 6 arcsec for F568-3, F568-V1, F571-8, F574-1, F583-1, F583-4, UGC 5005, UGC 5750 and UGC 6614 cannot come from these HI sources; the optical papers must supply them. F565-V2 and F571-V1 are at 5 arcsec with only HI sources, so heavily oversampled.
