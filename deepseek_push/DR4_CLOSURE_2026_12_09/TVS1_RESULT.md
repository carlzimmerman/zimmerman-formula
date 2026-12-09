# TVS1 RESULT: the smooth two-variable screen, Stage A

Criteria: `NEXT_TVS1_CRITERIA.md`, committed alone at `1ac15b7db8` before any TVS1 fit or
number. This result grades Stage A only. It changes no gate word. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Information only. Adopts nothing.

## The word

**NO SMOOTH TWO-VARIABLE SCREEN IN THIS BASIS** (both footings; the bands are footing-free
except Pal 4's external field, which this basis does not use).

The (log size, log T) basis is infeasible at every degree the criteria allow. The
(log size, log g_ext) basis is **NOT GRADED**: the dwarfs and the SPARC points have no external
field on record (`ALT1`: "NE"), so the basis cannot be closed on the same five classes.

## The numbers

`tools/probe_twovar_screen.py` (committed with the criteria; output
`tools/probe_twovar_screen.out`):

| basis | degree | word |
|---|---|---|
| 2-D total degree in (x = log10 size/m, y = log10 T/s^-2) | 1, 2, 3, 4, 5, 6 | **INFEASIBLE** at every degree |
| 1-D in x = log10 size/m | 1 … 9 | **INFEASIBLE** at every degree |
| 1-D in y = log10 T/s^-2 | 1 … 12 | **INFEASIBLE** at every degree |

The constraints are the frozen ones: S ≤ 0.02 on the screen classes (Solar System, Pal 4
central), S ≥ 0.98 on the boost classes (wide binaries, 24 dwarfs, 153 SPARC outermost points),
and 0 ≤ S ≤ 1 on a 60 × 60 grid over the full domain.

## Why the infeasibility is a kill

The Stage A test uses the **rectangles** of ALT1's bands, which contain every per-object point.
A function that fails on the rectangles fails on the subset of per-object points, so the kill is
valid for the per-object version the criteria name. The reverse is not true: a feasible
rectangle fit would not have been a grade.

The obstruction is the Pal 4 notch. In log T the ordering is
SPARC < dwarfs < Pal 4 < wide binaries < Solar System, and the required pattern is
1 / 1 / 0 / 1 / 0. The gap between Pal 4's lower tide (10^-28.60) and the dwarfs' upper tide
(10^-29.03) is **0.43 dex**, and the gap from Pal 4 to the wide binaries is 1.2 dex. A smooth
function that holds 0.98 across the wide-binary band, drops to 0.02 inside Pal 4, and returns to
0.98 across the dwarfs needs a **notch narrower than 0.2 dex** — the criteria's theatre line.
A polynomial needs degree > 12 to do it, and a fitted notch at that width is rejected by the
criteria as theatre, not accepted as a physical screen.

## What this closes and what it leaves

- **Closed:** the door `JGS1` named ("a smooth two-variable screen") and `ALT1` left open
  ("screens that switch on two variables"). No polynomial in the two variables the record's data
  support passes the anchor pattern at the criteria's degree.
- **Not closed:** a non-polynomial smooth screen (a physical sigmoid/band-pass with a *named*
  parameter count ≤ 2), or a non-local/formation key. Neither has an action on record, and a
  fitted notch is theatre by the criteria's own kill.
- **The table:** form B 10/5/2; form B-T 4/7/2/4; form B-G+SFR1 9/5/2/1. The two theory rows
  left are G0b (the charge, closed in the member sense) and G2 (a carrier, now without the
  two-variable polynomial escape in this basis). The three data rows (G10c, G11a, G13a) and the
  two undecided rows (G15, G16) wait on their named measurements.

No gate word changes. The closure remains the decided table, not a 17/0/0 completion.
