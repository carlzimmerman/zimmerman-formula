# SGS1 frozen criteria: does SPARC's own grader hold under the soft tidal screen that fits DR4?

Written 2026-12-08 at about 05:04 UTC (clock read first: 05:02) and committed alone, before any script or number of
this lane. Opened under Carl's words of 2026-12-08, typed in the coordinating chat: "okay now you try all three and see
what you get" and "keep going for a breakthrough closure thats legit". Decision 12-08b fixes only the core: the law
nu = 1/2 + sqrt(1/4 + 1/y) and a0 = kappa c sqrt(G rho_DE) on two footings (canonical 9.3603e-11, alt 1.1312e-10
m/s^2, never pooled). kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay adopted.
**Changes no gate word. Adopts nothing.**

## 1. Question

TSS1 (origin 7771220b5a's local hash; `closure_2026_12_08/TSS1_smooth_tidal_screen/`) graded the field-zeroing screen
S = 1 / (1 + (T / T*)^n) and read SPARC through a proxy line: "the boost is kept to at least 90 % at every radius
beyond 0.1 r_M" of UGC 4483 treated as a point mass. That proxy empties the n = 0.5 window on both footings and gives
alt its word NO SMOOTH SCREEN FITS. TSS1's own limit says: "A SPARC grader re-run with a soft screen would decide
between the primary and half-point readings, and with them the alt word and the n = 0.5 option."

Read from TSS1's stored map before this file was written (so this lane is not blind): at n = 0.5 there are T* on each
footing where the seven bins fit (p >= 0.05), Cassini passes on Hees's line, the three planets pass, and the pooled
estimator is inside Arm A's registered band (canonical about 1.0e-25 to 1.65e-25 s^-2; alt about 3.2e-26 to 1.2e-25).
Every such point fails only TSS1's SPARC primary proxy (and Park's stricter Cassini line).

**The question: with the law's extra field multiplied by S at every radius of every SPARC galaxy, does the record's
own SPARC grader (gate G10a: PD1 P2, rms line 0.0660 dex) still pass at those points, on each footing?**

## 2. What is computed

- **The grader.** PD1's P2 (`closure_2026_11_09/PD1_phantom_is_dust/`), exec'd from its pinned source: its galaxy
  list, quality cuts, mass-to-light setting, rms definition and line unchanged. The only change: at each radius the
  predicted acceleration is g = g_N [1 + S (nu(g_N / a0) - 1)] in place of g = g_N nu. If the grader fits any number
  (for example a global mass-to-light ratio), the **primary** reading keeps it at its unscreened fitted value (no
  refit); the refit reading is printed beside it.
- **The tide of a galaxy (frozen readings).** g_N = |V_bar^2| / R from the grader's own baryonic curve.
  - **T_A (primary):** T = 2 g_N / R = 2 |V_bar^2| / R^2, the tide TWR1 / TSS1 use (2 G M / r^3) with M the Newtonian
    mass enclosed.
  - **T_P (bracket):** T = 2 G M_b,tot / R^3 with the galaxy's total baryonic mass as a point at its centre, CQ1's and
    TSS1's own convention (an over-estimate inside the disc).
  - **T_x3, T_x10 (stress):** 3 and 10 times T_A.
  T_host is not added (it is the Milky Way's midplane tide; a SPARC galaxy has its own).
- **Points graded (frozen).** n = 0.5 and every T* of TSS1's map from each footing's hard line (2.2443e-26 canonical,
  2.9817e-26 alt) up to and including its Cassini (Hees) edge, read from `tss1_grade.json`. A **window point** is one
  where TSS1's map has `bins_ok`, `cas_ok` and `pl_ok` all true. An **in-band point** is a window point with
  `in_band` true.
- **Information (own lines, not in the word):** the same grade at n = 1 on TSS1's T* grid from 1e-26 to its Cassini
  edge, and at n = 0.25 and 0.35 at their least-chi2 points; TSS1's Park column at every window point; and, if it can
  be run within the limits of section 5, TSS1's own `ext` reading (16 populations) of the pooled estimator at each
  footing's in-band points, with ROBUST if it stays in band and FRAGILE if not.

## 3. Words

Per footing, on the primary tide T_A:
- **SPARC'S GRADER HOLDS AT EVERY WINDOW POINT**, or **HOLDS ON PART OF THE WINDOW** (the T* range given), or
  **FAILS AT EVERY WINDOW POINT**. "Holds" means rms <= 0.0660 by PD1's own definition. **ROBUST** if the same word
  comes out on T_P and T_x3; otherwise **FRAGILE**, with the reading that breaks it. T_x10 is printed.
- **Joined word:** **ALL LINES AND THE BAND MEET** if some in-band point holds SPARC's grader; **ALL LINES MEET, NOT
  THE BAND** if only window points outside the band do; **NO POINT MEETS ALL LINES** otherwise.

First line: the joined word on canonical and on alt. Reported with it: the T* range per footing, the rms at each point
beside the unscreened rms, the largest per-galaxy change, the mean screen factor S over all SPARC points and over the
ten smallest galaxies, and the Park column.

**NOT EVALUABLE** if any control fails.

## 4. Controls

- **K0:** S = 1 reproduces PD1 P2's stored rms on each footing (0.0563 / 0.0558) to 1e-4, with PD1's files pinned by
  SHA-256, and the line 0.0660 is read from PD1's own text.
- **K1:** S = 0 (Newton) must fail the line (the grader has power).
- **K2:** a planted strong screen (n = 0.5, T* = 1e-31) must fail the line.
- **K3:** the law's nu is checked against the record's formula at five values; the tide T_A of UGC 4483's rows is
  printed beside TSS1's point-mass T_line.
- **K4:** TSS1's map is read by key, its file pinned by SHA-256, and the window and in-band point lists are printed
  before any SPARC number.
- **MUTATE:** T* divided by 1e4 at each footing's least-chi2 window point must move the rms by at least 0.005 dex.
  Separate outputs.
- **KR:** one thread, niceness 15, under 3.5 GB.
- **Lean:** a certificate over integer-rounded rms values proves each footing's word; a flipped mutant must fail.

## 5. Order and limits

Criteria (this file) alone. Then the script and its controls (committed before the graded run), the graded run once,
the Lean certificate and its mutant, RESULT.md, push. Not blind: TSS1's map, PD1's pass and the sizes below were known.

**By-hand expectation (may be wrong).** SPARC's tides are about 1e-31 to 1e-27 s^-2, two to five decades under T*.
At n = 0.5 that takes 1 to 10 % off the boost; the rms should move by under 0.003 dex. Expected: HOLDS at every window
point on both footings on T_A, probably FRAGILE on T_P for the smallest galaxies, and ALL LINES AND THE BAND MEET on
both footings.

**Limits stated before the result.**
- Static weak field; a field-zeroing template, as in TSS1; no action, and nothing here speaks to health (TWA1, GMA1).
- The tide of an extended disc is a reading; three are given.
- TSS1's Cassini column is the field-zeroing solve without TWA1's shell term, and its primary line is Hees's
  (9.0e-27); gate G1 is written on Park's (5.2e-27), which the n = 0.5 in-band points do not meet in that solve.
- The pooled estimator's realisation spread (0.004 to 0.03) is comparable to the band's width.
- A tidal screen leaves the outer globular clusters unscreened (the Pal 4 row; P4R1 reads its rejection NOT ROBUST).
- Only gate G10a's grader is re-run: not the low-surface-brightness rows (G10c), the ellipticals or the tilt row.
- T* and n are fitted; a pass here adopts nothing and changes no gate word.
