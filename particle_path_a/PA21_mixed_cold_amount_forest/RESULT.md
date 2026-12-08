PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA21 RESULT: the forest row for a mixed cold amount (PA20's hot fermion daughters plus the cold field)

Written 2026-12-08 at about 05:20 UTC (clock read first: 05:17). kappa = 1/2 and 5.41 FITTED. Canonical / alt, never
pooled. Form B, rule 6 and P9 stay adopted. **Changes no gate word. Adopts nothing.**

## First lines

- **Frozen word, both footings: NOT EVALUABLE.** Stage 1 as frozen read NOT READY: two control lines (K3, K5) had
  been set without the model's own behaviour (DEPARTURES.md; neither is a numerical fault).
- **Reading under departure D1, canonical: THE MIXED COLD AMOUNT FAILS THE FOREST ROW ON BOTH GRADERS, ROBUST.**
- **Reading under departure D1, alt: THE MIXED COLD AMOUNT FAILS THE FOREST ROW ON BOTH GRADERS, ROBUST.**

Stage 2 ran once, under D1, after the D1 controls were committed (5c0ad9451d).

## What was graded

PA20's decaying cold parent leaves its fermion daughters hot. PA20's clusters need those daughters to be the share
f = need / 5.41 of the cold amount: 0.6715 (canonical), 0.6245 (alt). PA21 asks whether a cold amount that is this
share hot fermion and the rest the cold field passes the record's two forest graders (A: X22's linear proxy at six
bins and k5; B: FRZ5's slice as FRZ1 loads it, 755 points, with the record's refit).

## Numbers (each word is the reading under D1)

| | canonical | alt |
|---|---|---|
| share f | 0.6715 | 0.6245 |
| A, central case: T^2 at the twelve bins | 0.0014 to 0.0080 | 0.0027 to 0.0130 |
| A, T^2(k5) at z = 3 / 2 | 0.0011 / 0.0010 | 0.0021 / 0.0020 |
| A's FAIL line | any bin below 0.5, or T^2(k5) below 0.9 | same |
| A, x_max | FAIL (worst bin 0.0012) | FAIL (0.0022) |
| A, x0 = 0.1 | FAIL (0.0032) | FAIL (0.0056) |
| A, SMOOTH birth | FAIL (0.0066) | FAIL (0.0102) |
| A, lenient start (a = 1e-3) | FAIL (0.0135) | FAIL (0.0198) |
| D1's start row (cold fluid at rest at the start), four cases | FAIL, FAIL, FAIL, FAIL: not moved | same |
| B1, Delta chi^2 as read (line 4) | 228,064 | 226,640 |
| B2, Delta chi^2 after the refit | 198,375 (parameters at their bounds) | 178,621 (same) |

Information rows (own lines, not in the word):

- **I1, how much hot fermion the forest allows.** Grader A reads PASS up to f = 0.00062 and stops reading FAIL
  below f = 0.0136 (both footings). Grader B after the refit passes at f = 0.01 and holds only with a parameter at
  its bound from 0.02 to 0.1. PA20's share is more than 1,000 times the largest share A passes and more than 40
  times the largest it does not fail.
- **I2, a later decay.** Ending the decay at 1 + z of about 500 or 21 still reads FAIL on both graders
  (T^2(k5) 0.0095 / 0.20 canonical, 0.015 / 0.23 alt).
- **I3.** At a = 1/1090 the fermions' Jeans length is 24.1 / 24.3 comoving Mpc (multipole about 3,600); the
  dust-like amount per baryon left to the cold field is (1 - f) x 5.41 = 1.78 / 2.03 beside the record's R1
  requirement 5.364.
- **I4.** The fermions' Jeans wavenumber at z = 2 to 3 is 6.4 to 7.4 h/Mpc: every forest bin of grader A sits below
  it only after z of about 12 to 130.

## The two readings at equal strength

- **Against the mixed amount.** The margin is two to three orders of magnitude on grader A and five orders on grader
  B's chi^2; no frozen variation (decay epoch, birth, start, the start-at-rest row) moves a word. The forest allows
  this fermion at most about 1 % of the cold amount; PA20's clusters need 62 to 67 %.
- **What this run does not settle.** The fermions are a fluid with a pressure term, not followed particle by
  particle; the grade is linear, and the law's nonlinear layout, which adds forest power, is not combined. A margin
  this size is not the kind those limits usually close, but the lane does not compute them.

## What it means for the particle route

PA18's window (4.5 to 8.8 eV) fails as a relic on radiation (PA19). PA20's decaying cold parent lifts that stop, but
the daughters are hot. PA21 was the remaining way to keep them: let them be only part of the cold amount. On the
forest that fails by a wide margin. **No candidate.** Nothing here touches form B, whose cold component is a field.

## Controls

- Stage 1 as frozen (354977a9d6): NOT READY. K3 0.130 / 0.129 against 0.10 (starting the cold fluid at rest); K5's
  f = 0.001 twin reads UNDECIDED (T^2(k5) 0.9921 against 0.99519).
- Stage 1 under D1 (5c0ad9451d): READY. K0 (19 pins), K1 (solver against X22's own growth, 1.06e-8), K2 (limits), K4
  (grader B wired as FRZ1: 755 points, T = 1 gives 0, the 3 keV cut-off 3775.031 / 3772.608 reproduced). K3's a_i
  sub-tests 0.000. K5's twins: f = 2e-4 PASS, f = 0.001 UNDECIDED, f = 0.5 FAIL. MUTATE (fermions' pressure off)
  bites: every twin reads PASS and the stage reads NOT READY.
- Lean: `PA21.lean` exit 0; `PA21_MUTATE.lean` (one claim flipped) exit 1.
- Built by a subagent from the frozen criteria and DEPARTURES.md; every control re-run by the lane's author with the
  same numbers; stage 2 run once by the lane's author (68 s, 0.67 GB, one thread).

## Limits

Not blind (the expected word was stated in CRITERIA.md section 7). The frozen word is NOT EVALUABLE and the reading
rests on a departure written after seeing planted numbers only. Fluid treatment and linear growth, as above. The
parent is chosen, not derived. kappa = 1/2 and 5.41 FITTED.
