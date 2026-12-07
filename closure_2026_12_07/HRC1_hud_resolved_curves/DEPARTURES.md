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

## D1 (POST-RESULT; committed alone before any non-UDG row is transcribed or graded): same-paper control from Siljeg+2024

Asked by the coordinating session after RESULT (e30f971272) because D-pre.1 returned n_ctrl = 0. Source: the
already-fetched `raw/2409.18825` (no new fetch). The frozen HRC1 words and the D-pre.1 control word (NOT EVALUABLE,
n_ctrl = 0) stand. D1's rows are printed beside them and never replace them.

**What I already saw (not blind).** While transcribing the seven UDG rows I had on screen the whole of the paper's
"HI parameters and kinematics" table (every row's i, R_out and V_circ), its "Global properties" table (D, M_HI, M_star
for all 24) and the starred rows of its optical table. I read the paper's headline that its standard dwarfs lie on the
SPARC BTFR and its UDGs are "slightly offset". The HRC1 RESULT is known: the seven Siljeg UDG rows read
-0.52, -0.07, -0.30, -0.26, -0.12, -0.43, -0.20 (canonical). No non-UDG Delta has been computed.

**Sample.** Every galaxy in Siljeg+2024's kinematic table (tab:HI_par) with a tabulated V_circ that the paper does NOT
mark as a UDG (the "*" of its optical table), and for which the paper tabulates the inputs the seven used (D, M_HI,
M_star, i with errors, R_out, V_circ with errors, R_e,r). One row per galaxy. Rows the paper flags unreliable
(dagger) are kept; results are also given without them. A row missing any of these inputs is dropped and listed.

**Pipeline.** Byte-for-byte the treatment of the seven: hrc1.py's functions unchanged (mass model, law, corners, s_row);
speed = the paper's V_circ; D error 15 % (table note); R_d = R_e,r / 1.678; R_HI from the HI mass-size relation;
asymmetric errors: mean of the two sides, or the one side given; tilt errors side by side with the 3 deg floor. No new
choices.

**Statistics (both footings; each against the law and against bare Newtonian baryons).** M_ctrl = weighted mean of
the controls, E_ctrl = combined error built exactly as HRC1's E (random max(sqrt(1/sum w), SD/sqrt n), systematic =
largest corner shift of the weighted mean). UDG side U7 = the seven Siljeg UDG rows, same construction.
d = M(U7) - M_ctrl, error e_d = sqrt(E(U7)^2 + E_ctrl^2) (each side keeps its own systematic term; conservative).
Also: controls restricted to the range [min, max] of log10 g_N(R_out) (central mass model, canonical) spanned by the
seven; and, as information, (all 15 HRC1 rows) minus controls. Against Newtonian baryons the same with Delta_N and
random errors only.

**Words.** Control word: n_ctrl < 5 -> NOT EVALUABLE; |M_ctrl| <= 0.15 -> CONTROLS ON THE LAW;
M_ctrl <= -0.15 and M_ctrl + 2 E_ctrl < -0.05 -> CONTROLS LOW TOO; otherwise MIXED.
Difference word: NOT EVALUABLE if the control word is; SAME METHOD, DIFFERENT MISS if |d| > 0.15 and |d| >= 2 e_d;
otherwise NO DIFFERENCE DETECTED. The frozen pair of words is the all-controls set on each footing; the range-matched
set and the without-dagger set are information.

**Planted checks (before the word is read; 1000 draws, seed 20261208, each row's own s_row).** (i) Both sets on the law:
the difference word must be NO DIFFERENCE DETECTED in >= 95 %, else the difference word is NOT EVALUABLE.
(ii) -0.30 dex planted on the seven: the detection rate (SAME METHOD, DIFFERENT MISS) is the power; if under 50 %, a
NO DIFFERENCE DETECTED word is printed as NO DIFFERENCE DETECTED (LOW POWER).

**Information rows (no word): AGC 114905 at the text values of MP2022 (2112.00017) and MP2024 (2404.06537)**, speed,
tilt, radius, distance and masses as those papers state them in their own text; if a needed number is not stated
numerically, the row is skipped and that is said. No number from any third-party summary.

**Outputs.** `python3 -I -B hrc1_d1.py` (imports hrc1.py's functions read-only by executing its source up to its controls
section) -> hrc1_d1.out / .json / hrc1_d1_table.csv; `--mutate` (nu = 1) -> hrc1_d1_MUTATE.*; hrc1.out / hrc1.json stay
byte-identical. The mutation must move M_ctrl by > 0.10 dex.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
