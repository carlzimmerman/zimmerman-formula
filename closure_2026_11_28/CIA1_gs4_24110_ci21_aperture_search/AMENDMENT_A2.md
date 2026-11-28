# CIA1 amendment A2, 2026-11-28: the published ASPECS fluxes for this galaxy, and a reading that uses them

Committed alone, before its script. POST HOC and informational, as is the whole lane. The governing result is unchanged
whatever this prints: under CFG809, [CI](2-1) NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8.
kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed.

## A2-0 what was found, and what it does to A1-8 (stated before anything is run)

A1-8 was run at commit 0b2a6839fb: CO(7-6) reads S/N +12.78 and +12.61 in the rule's cell, so the frozen label is
"CONFIRMED BY A SECOND LINE". After that run the literature table already in this repository
(`data_assembly/gs4_24110_lit/b20/boogaard-coladder.tex`, Boogaard et al. 2020, in the repository since October) was read
again. For this galaxy (ASPECS 1mm.C10) it lists three lines, fitted with one redshift and one width (z 1.9975 +- 0.0002,
FWHM 248 +- 44 km/s), unresolved, from a different data set:

| line | frequency [GHz] | flux [Jy km/s] |
|---|---|---|
| CO(6-5) | 230.682 +- 0.015 | 1.09 +- 0.22 |
| CO(7-6) | 269.106 +- 0.018 | 0.63 +- 0.17 |
| [CI](2-1) | 270.004 +- 0.018 | 0.47 +- 0.17 |

The criteria, amendment A1 and the deposited note (GS4P1 v1.0) used only the CO(6-5) row, for the redshift and the width.
The other two rows were not used and not mentioned. That was an omission. It has two consequences, written here before any
number below is computed:

1. **A1-8 was not a risky test of whether CO(7-6) exists.** The line was already published at 3.7 sigma. What A1-8 could
   still have failed on is the place, the velocity and the compactness: the rule's cell is 0.20" wide, sits at the continuum
   peak 0.37" from the catalogue position, and spans +-100 km/s. "CONFIRMED BY A SECOND LINE" therefore says: a line source
   sits in that cell. It was the likely outcome.
2. **[CI](2-1) itself was already published at 2.8 sigma, with about twice the flux of the candidate's cell.** That is
   independent support for the line, and it says the cell (0.2186 Jy km/s) does not hold the disc's whole flux. Reading C of
   A1 used the cell's flux. A reading with the published flux is owed, and it may come out differently.

Known at the time of writing: the A1-8 numbers; the table above; and, by simple scaling from Reading C, that 0.47 Jy km/s
converts to log M_gas of about 10.8. Not known: any side or wording of the reading below.

## A2-1 flux cross-checks (information, no label; uses numbers already printed, no cube is read)

- CO(7-6): this cube's printed fluxes (the rule's cell; the literature-matched cell 0.30", +-124 km/s; the aperture growth
  at +-100 km/s) against the published 0.63 +- 0.17, as measured and after dividing by the fraction of a Gaussian of FWHM
  248 km/s that lies inside the window (0.658 for +-100, 0.761 for +-124). Difference in units of the combined error.
- [CI](2-1): the same for the candidate's cell and A1-5's literature-matched cell against the published 0.47 +- 0.17.
- The flux ratio CO(7-6) / [CI](2-1): this lane's cell (2.18) against the published 0.63 / 0.47.

## A2-2 Reading D ("as if the published flux were the disc's total"; fixed before it is run)

Reading C's code path, unchanged, with the flux replaced by the published unresolved [CI](2-1) flux: S = 0.47 Jy km/s with
error 0.17, and the same at S - error = 0.30 and S + error = 0.64. Conversion as in Reading C (X_CI 1.9e-5, T_ex 25 K; the
3.0e-5 and 40 K masses printed). Two stellar masses, three gas shapes (R_g = R_d, 1.5 R_d, the dust size), two footings; the
harness's own wording rule, FLOOR rule and side rule; the per-model robustness count against the public CO(4-3) and dust
routes. The sides are reported as printed, whatever they are, including NO SIDE or RIVAL SIDE.

The same three fluxes go through the implied-acceleration formula of `gs4p1_implied_a0.py` (a0 = g_obs (V_c^2 / V_bar^2 - 1)
at R_e), over both stellar masses and the 0.2 dex stellar systematic.

## A2-3 what may be said afterwards

- Reading C and Reading D are both reported, side by side. Neither replaces the governing result, and neither is a verdict.
- If Reading D differs from Reading C, the note says so in its summary, not only in a list of caveats.
- The [CI](2-1) line keeps the lane's labels (STRONG CANDIDATE, post hoc; CANDIDATE SURVIVES A1; CONFIRMED BY A SECOND LINE).
  No stronger word is used for it.
