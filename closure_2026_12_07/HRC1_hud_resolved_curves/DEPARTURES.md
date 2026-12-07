# HRC1 DEPARTURES

## D-pre (pre-read; committed alone before any newly fetched rotation value is read)

Case that applied: FROZEN_CRITERIA.md was already committed (2231d773e8) when the coordinating session's additions
arrived, so they are written here as departures, before use. State at this commit: the eleven arXiv sources listed in
the criteria have been downloaded to `raw/` (gzip files, not unpacked, not opened); no rotation value has been read.
Scope widening for item 1 is the owner decision file `OWNER_DECISION_2026-12-07d_HRC1_CONTROL_SAMPLE.md` recorded by
the coordinating session (not written by this lane).

### D-pre.1 Control sample (ordinary gas-rich dwarfs, same kind of 3D fit)

Sources: LITTLE THINGS 3D-Barolo curves (Iorio et al. 2017, arXiv 1611.03865: e-print source or its published
tables); SHIELD (McNichols et al. 2016) only if it tabulates resolved speeds. Same fetch rules (anonymous, published
tables / paper sources, raw/ untracked, inside the 200 MB total).
Control row = a galaxy NOT labelled UDG by its paper, with a tabulated circular speed at its outermost radius, run
through the same mass model, law and error rules as the main rows (same fallbacks). Inputs from the control paper or,
for M_star / M_HI / D missing there, from the earliest census paper that gives them; else NOT GRADED.
Matching: a control matches a main-sample UDG row if |log10 g_N,ctrl(R_out) - log10 g_N,UDG(R_out)| <= 0.25 dex
(central mass model, canonical footing; the same matched set is used on alt). Control set = union of controls matched
to any main-sample row; each row's match count is reported.
Control words (each footing; control mean Mc, error Ec, built exactly as M and E; UDG side = the whole main sample's
M, E; difference d = M - Mc, error sqrt(E^2 + Ec^2)):
- **CONTROLS ON THE LAW WHERE THE UDGs ARE LOW**: n_ctrl >= 5, Mc - 2Ec >= -0.15, Mc + 2Ec <= +0.15, d <= -0.15 and
  d + 2 sqrt(E^2 + Ec^2) <= -0.05.
- **CONTROLS ON THE LAW, UDGs NOT DIFFERENT**: n_ctrl >= 5, Mc inside the same +-0.15 band rule and |d| <= 2 sqrt(...).
- **CONTROLS ALSO LOW**: n_ctrl >= 5, Mc <= -0.15 and Mc + 2Ec <= -0.05.
- **MIXED** otherwise; **NOT EVALUABLE** if n_ctrl < 5 or control (d) fails.
Planted control (d): 1000 realisations, controls drawn on the law (truth 0) with their own s_row and the UDG rows with
a planted -0.6: the first word must come out in >= 80 %. If the 0.25 dex window gives n_ctrl < 5, it is widened ONCE
to 0.40 dex and that is reported; no other change.
What this adds to the record: CDT1's matched SPARC control (+0.005 / -0.03) uses SPARC curves of mixed method; this
control uses the same 3D-fit method (3D Barolo) on ordinary gas-rich dwarfs as MP2020 uses on the UDGs.

### D-pre.2 Circular speed

The paper's own asymmetric-drift-corrected circular speed where it gives one. Where only a rotation speed is
tabulated, the row is flagged ROT-ONLY; every word line is reported with and without ROT-ONLY rows (the frozen word is
the one with all rows; the other is information). No drift correction is invented by this lane.

### D-pre.3 Tilt splits

Primary tilt-safe line stays at 55 deg (50 and 60 sensitivity). Added information row: split at 35 deg (i >= 35
against i < 35), class means with tilt and distance errors propagated into g_obs exactly as s_row.

### D-pre.4 Two references

Every row and every class mean is also reported against bare Newtonian baryons: Delta_N = log10(g_obs / g_N) at the
same radius, same errors, so the result says whether the resolved galaxies sit near the law, near the baryons alone,
or between. Delta_N carries no word.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
