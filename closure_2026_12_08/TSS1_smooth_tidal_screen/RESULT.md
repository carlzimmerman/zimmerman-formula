# TSS1 result: a smooth tidal screen fits DR4's bins on canonical, at SPARC's floor; not on alt

Written 2026-12-08 at about 04:40 UTC (clock read first: 04:34). Criteria `TSS1_CRITERIA.md`, committed alone first
(local 977dfa6035, origin 5ccca1a20f). One script, `tss1.py`, run in five processes one after another: sun, bins,
bins --mutate, g2, grade. After grading, `ext` read the extended set and grade was re-run to print it.
kappa = 1/2 and 5.41 FITTED. Canonical and alt are never pooled. Form B, rule 6 and P9 stay adopted.
**Changes no gate word. Adopts nothing.** This is information for TWA1: which screen profile the data allow.

## First line

| footing | word | best point |
|---|---|---|
| canonical | **A SMOOTH SCREEN FITS** | n = 1, T* = 2.02e-25 s^-2: bins chi2 **11.34 (p 0.124)**; Q2 0.68 x Hees; planets at most 3e-5 of their lines; exactly on SPARC's primary floor |
| alt | **NO SMOOTH SCREEN FITS** | inside Cassini, the planets and SPARC, the least chi2 is 19.89 (p 0.006), at n = 1.5, T* 1.29e-25 |

**Pooled gamma at canonical's best point is above Arm A's band.** It reads 1.2187 on the four populations and
1.2228 +- 0.018 on the 16 extended populations; the band is 1.1614-1.1814. So the screen that fits the bins does not
put G2's pooled estimator in band.

The canonical fit rests on this lane's reading of SPARC's line. With the half-point reading beside it, both footings
fit at n = 0.5:
- canonical: chi2 5.21 (p 0.63);
- alt: chi2 6.34 (p 0.50), with pooled gamma in band on the four populations (1.1925) but not on the extended set
  (1.1723), so FRAGILE.

## The family and the lines (frozen)

The law's extra field F is multiplied, per node, by S = 1 / (1 + (T/T*)^n). Here T = 2 G M / r^3 + T_host, the
Newtonian tide TWR1 uses. The screen acts on the field, not the density (CQ1's construction). For a pair this gives
gamma_S = 1 + S (gamma_PQ,avg - 1). KL checks that this formula is the solver's own.

| line | test | source |
|---|---|---|
| bins | p >= 0.05 on the seven bins | TWS1's harness |
| Cassini | Q2 <= 9.0e-27 (Hees) | CW1 / CQ1's solver, F x S at every node |
| planets | monopole anomaly at Earth / Mars / Saturn <= 8.6e-15 / 1.40e-15 / 6.9e-15 | same solve |
| SPARC (primary) | boost kept >= 90 % beyond 0.1 r_M of UGC 4483, i.e. T* >= 9^(1/n) x 2.244e-26 (canonical) / 2.982e-26 (alt) | cq1.json |
| SPARC (beside) | half-point reading, T* >= the hard line | cq1.json |

## Map per n (graded n; T* in s^-2)

| n | canonical: SPARC floor -> Cassini edge | canonical: least chi2 inside (p) | canonical: least chi2, any T* | alt: SPARC floor -> Cassini edge | alt: least chi2 inside (p) | alt: least chi2, any T* |
|---|---|---|---|---|---|---|
| 0.5 | 1.82e-24 -> 1.65e-25: **EMPTY** | — | 5.21 | 2.42e-24 -> 1.21e-25: **EMPTY** | — | 6.34 |
| 1 | 2.02e-25 -> 3.65e-25 | **11.34 (0.124)** at 2.02e-25 | 10.17 | 2.68e-25 -> 2.96e-25 | 22.43 (0.002) | 12.61 |
| 1.5 | 9.71e-26 -> 4.54e-25 | **13.41 (0.063)** at 1e-25 | 13.41 | 1.29e-25 -> 3.81e-25 | 19.89 (0.006) | 16.59 |
| 2 | 6.73e-26 -> 4.98e-25 | 15.34 (0.032) | 15.34 | 8.95e-26 -> 4.24e-25 | 20.25 | 18.85 |
| 3 | 4.67e-26 -> 5.36e-25 | 17.40 | 17.40 | 6.20e-26 -> 4.62e-25 | 21.47 | 21.07 |
| 4 | 3.89e-26 -> 5.50e-25 | 18.38 | 18.38 | 5.16e-26 -> 4.77e-25 | 22.16 | 21.87 |
| 6 | 3.24e-26 -> 5.61e-25 | 19.09 | 19.09 | 4.30e-26 -> 4.89e-25 | 22.64 | 22.56 |
| ∞ (step) | 2.24e-26 -> 4.95e-25 | (TWS1: 21.06 at its point) | — | 2.98e-26 -> 4.95e-25 | (TWS1: 23.31) | — |
| *ext. 0.25* | 1.47e-22 -> 2.86e-26: EMPTY | — | 2.83 | 1.96e-22 -> 1.67e-26: EMPTY | — | 3.22 |
| *ext. 0.35* | 1.20e-23 -> 7.89e-26: EMPTY | — | 3.69 | 1.59e-23 -> 5.24e-26: EMPTY | — | 4.38 |

**Canonical passing points** (all four lines): n = 1 at T* 2.02e-25, 2.37e-25 and 3.16e-25 (chi2 11.34, 12.00, 13.43),
and n = 1.5 at T* 9.7e-26, 1.0e-25 and 1.33e-25 (13.43, 13.41, 13.57). Pooled gamma at these points is 1.219-1.231,
above the band at every one. On Park's Cassini line canonical still fits, at n = 1.5, T* 1e-25 (chi2 13.41, p 0.063),
because n = 1 at 2.02e-25 reads 1.18 x Park. The extension (n = 0.25 / 0.35) has no T* that passes both Cassini and
SPARC.

The full map is in `tss1_grade.out`: every (n, T*) with chi2, inner / outer split, Q2, worst planet, SPARC margin and
pooled gamma.

## What the map says

- **The bins want a soft edge.** Chi2 falls steadily with n: from 19-23 for n >= 4, the step's level, to 5-6 at
  n = 0.5 and 3 at n = 0.25. A soft screen keeps a partial boost at 2-10 kAU. Canonical n = 0.5 at T* 7.5e-26 gives
  +0.009, +0.026, +0.054, +0.080 there, against DR4's +0.031, +0.029, +0.081, +0.063. The step gives 0.000-0.020.
- **Cassini and the planets do not stop a soft screen.**
  - At n = 0.5 the Sun's Q2 stays under Hees up to T* 1.65e-25 (canonical) / 1.21e-25 (alt).
  - The planets reach at most 0.3-0.6 of their lines (Saturn binds first). The bare law misses those lines by about
    1e4, so S at Saturn of about 3e-5 is what clears them. This confirms the by-hand estimate in the brief.
- **SPARC's primary reading is what binds.** A soft screen also takes boost from the outer parts of small galaxies.
  Keeping 90 % of the boost beyond 0.1 r_M of UGC 4483 pushes the floor up by 9^(1/n): 81x at n = 0.5, 9x at n = 1.
  That empties the window for n <= 0.5 on both footings and squeezes n = 1 on alt to [2.68e-25, 2.96e-25], where the
  bins read 22-24.
- **Bins and pooled gamma pull apart.** Wherever the bins fit within all lines, pooled gamma sits ABOVE the band.
  Where pooled gamma is in band, the bins either fit only with SPARC's half-point reading (alt n = 0.5, FRAGILE) or do
  not fit (the step). The outer bins are where they part: every passing template gives +0.14 to +0.17 at 10-30 kAU,
  against DR4's +0.07 / +0.05 / +0.10.

## Read both ways, at equal strength

- **For the screen:** a smooth field-zeroing tidal screen with n of about 1 and T* of about 2e-25 passes the bins,
  Cassini, the planets and SPARC's strict reading on canonical, with no number fitted to the bins. It removes TWS1's
  inner-bin misfit (inner four bins 5.1 against the step's 17.4). With SPARC's half-point reading, n = 0.5 fits both
  footings at p 0.5-0.6.
- **Against it:**
  - Alt does not fit within its lines.
  - Canonical's fit sits on SPARC's primary floor (S = 0.90 at 0.1 r_M of UGC 4483). It survives one grid step above
    the floor and up to Cassini's edge, where chi2 crosses the line near 3.4e-25.
  - Pooled gamma there is above Arm A's band (1.219 / 1.223 extended). G2 as defined on the pooled estimator would
    read ABOVE BAND at the fitting points.
  - What TWA1 needs is an n of order 1 or softer. TWA1's S'' lemma already finds sign-changing S'' terms in every
    shell for its keys.

## Controls

All pass; MUTATE bites.

| control | result |
|---|---|
| K0 | n = infinity equals TWR1's `gam_pair` on every pair (0 differ) and reproduces TWS1's chi2 21.0627 / 23.3136 exactly and TWR1's pooled gamma 1.17875 / 1.22625 (7e-15) |
| K1 | S = 1 gives the bare law's bins 48.83 / 84.54 (to 0.004), TWR1's bare row 1.146875 / 1.206875 (exact) and cq1.json's plain Cassini 6.063 / 6.601 x Park (3e-16) |
| K2 | S = 0 gives Newton's 27.67 on the bins and TWR1's all-screened row 0.9925 / 1.013125 (exact) |
| KL | S-patched a_0 = S x the unscreened a_0 (2.7e-16); q = the S-weighted tail of d_2 (1.2e-15) |
| KH | n = infinity without T_host reproduces TWR1's direct Q2 at its Hees end, 0.967758 / 0.969047 (2e-16) |
| TWR1's replay | KP, K0b, K2 pass; CW1's six forms replayed to 0 |
| MUTATE (S on the phantom density) | changes the bins by up to 11.8 / 21.0 in chi2. At n = infinity it reproduces TWS1's V2 (27.631 / 27.639). The density version is not graded on Cassini, so its low chi2 at small n (3.0-4.5) carries no word |
| KR | one thread, niceness 15, peaks 0.82 / 3.04 / 2.86 / 1.83 / 1.67 GB (under 3.5) |
| Lean | `TSS1.lean` proves both words over the 252 / 245 integer-rounded graded points: exit 0. `TSS1_MUTATE.lean` (canonical word flipped): exit 1 |

## Additions and limits

- **Additions, not departures.**
  - `ext` (the extended set at the best points, required by criteria 3(e)) was added to `tss1.py` while the g2 run
    was in progress; the running copy did not include it.
  - The grader writes `tss1_grade.json/.out` (the criteria said `tss1.json`).
  - Cassini-edge points per n were added to the bins and pooled maps as information. They are tagged and not in any
    word.
- **By-hand expectation.** Partly right. The best point was near n = 1, T* 2-4e-25 as guessed, and alt failed. The
  guess that n <= 0.5 dies on Cassini was wrong: n <= 0.5 dies on SPARC's primary line, not Cassini, and canonical
  fits.
- **Limits.**
  - The lane is not blind.
  - Static weak field only.
  - The tide is point-mass; SPARC's rotation curves were not re-fitted. A SPARC grader re-run with a soft screen
    would decide between the primary and half-point readings, and with them the alt word and the n = 0.5 option.
  - The bins' errors are ARA6's.
  - Pooled gamma uses four populations; the extended set is read at the best points only.

## Added after the result, at the coordinating session's request (information only, no word)

**Flat-offset comparison (TWS1's after-result arithmetic, 6 degrees of freedom).** Each template plus one free flat
offset, fitted by weighted mean:

| template | offset | chi2 with offset | chi2 without |
|---|---|---|---|
| NEWTON | +0.044 | **5.14** | 27.67 |
| canonical n 1, T* 2.02e-25 (best passing) | -0.001 | 11.34 | 11.34 |
| canonical n 1.5, T* 1e-25 | +0.013 | 11.39 | 13.41 |
| canonical n 0.5, T* 7.5e-26 (fails SPARC primary) | +0.006 | 4.74 | 5.21 |
| alt n 1.5, T* 1.29e-25 (best inside lines) | +0.002 | 19.83 | 19.89 |
| alt n 0.5, T* 3.16e-26 (fails SPARC primary) | +0.009 | 5.46 | 6.34 |

The passing screens beat Newton without an offset (11.3 against 27.7), but not Newton plus a flat +0.044 (5.14).
With the offset allowed, the canonical fitting points are worse by 6.2. Only the n = 0.5 screens, which fail SPARC's
primary line, reach Newton + offset (4.74 / 5.46). On this arithmetic the seven bins show no preference for the
passing screen over a flat excess. That is the same fork as TWS1 and G15: contamination, or a boost already on at
2 kAU.

**Shell term.** The Q2 solver multiplies F by S at every node and solves for the field from the multipoles of S F.
The single-divergence term from S's gradient, div(S F) = S div F + F . grad S, is therefore included.

TWA1's double-divergence shell term is not included. That term comes from varying the tide T = (second derivatives
of Phi_N) inside an action. A static prescription has no such term, so every Q2 here omits it. TWA1 puts it at 0.17
of Cassini's line at the in-band points and up to 0.92-1.01 at the window tops. Canonical's best point reads Q2 0.68
x Hees; with a term of that size added it would sit at roughly 0.85-1.7 of the line, which is not graded here.

## Addendum 1, 2026-12-08 (after the result; information, no word; frozen criteria untouched)

Asked by the coordinating session after SGS1 (origin ba2b457fa8) found that SPARC's own grader does not bind these T*.
It runs n = 0.6, 0.7, 0.8 and 0.9 over T* 1e-26 to 1e-24 (TWR1's grid, k = -208 ... -192, plus the proxy floors and
the Cassini edges) on both footings. The code is the same: `tss1.py <mode> --add1`, three processes one after
another; outputs are `*_add1.*` and `tss1_add1_grade.py|out|json`. Every control passes again.

**A point meets all** when four things hold at once:
- the bins give p >= 0.05;
- Q2 is within both Hees's line and Park's line;
- the planets are inside their lines;
- pooled gamma is in Arm A's band on both the 4 and the 16 populations.

SPARC is not a condition here, following SGS1. The proxy SPARC line this lane froze fails at every such point
(T* / floor 0.06-0.16).

**Points meeting all on both footings, at the same (n, T*):**

| n | T* (s^-2) | canonical: chi2 (p), Park, gamma 4 / 16 | alt: chi2 (p), Park, gamma 4 / 16 |
|---|---|---|---|
| 0.7 | 4.22e-26 | 8.19 (0.32), 0.66, 1.1625 / 1.1628 | 9.12 (0.24), 0.75, 1.2181 / 1.1983 |
| 0.7 | 5.62e-26 | 7.66 (0.36), 0.78, 1.1719 / 1.1722 | 9.39 (0.23), 0.88, 1.2256 / 1.2084 |
| 0.8 | 4.22e-26 | 9.41 (0.23), 0.52, 1.1681 / 1.1697 | 10.40 (0.17), 0.60, 1.2219 / 1.2042 |

The planets are at most 0.005 of their lines at these points.

**Each footing at its own T*:**
- canonical also meets all at:
  - n = 0.6 at 5.6e-26;
  - n = 0.7 at 7.5e-26;
  - n = 0.8 at 3.65e-26 and 5.6e-26;
  - n = 0.9 at 3.65e-26 and 4.2e-26.
- alt also meets all at n = 0.9 at 3.16e-26.
- n = 0.6 alt never meets all. Where its bins and Park pass, the 16-population gamma is below the band (1.17-1.19).

The window is narrow in T*, about a factor of 1.3-1.8. Above it Park's line fails first, or gamma leaves the band on
alt's four populations. Below it the 16-population gamma falls under the band.

**Beside it.** With one free flat offset (TWS1's arithmetic) these screens read 4.94-5.53 on canonical and 7.65-8.75
on alt, against Newton + 0.044 at 5.14. So canonical shows no preference either way and alt is worse by 2.5-3.6.

**Not included.** TWA1's double-divergence shell term is not in Q2. Its Hees ratios here are 0.34-0.53, so a term
of 0.17 of the line would keep these points inside Hees, but it would need checking against Park.

## Files

| file | what it is |
|---|---|
| `TSS1_CRITERIA.md` | frozen criteria |
| `tss1.py` | the script (modes sun, bins, g2, grade, ext) |
| `tss1_{sun,bins,bins_MUTATE,g2,ext,grade}.json/.out` | outputs of each mode |
| `run_*.log` | run logs |
| `tss1_make_lean.py` | writes the Lean files |
| `TSS1.lean`, `TSS1_MUTATE.lean`, `TSS1_lean.out`, `TSS1_MUTATE_lean.out` | the certificate, its mutant and their outputs |

Inputs are read only and pinned by SHA-256: ara6.py, twr1.py, twr1.json, wb_score_dr4.out, cw1.py,
wide_binary_pipeline.py, cq1.json.
