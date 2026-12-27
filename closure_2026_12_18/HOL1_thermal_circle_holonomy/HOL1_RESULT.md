# HOL1 result — no holonomy around the thermal circle picks its circumference

> **Corrected 26 December 2026.** The measured kappa quoted below, 0.530 +- 0.037, is superseded. Against the value in force (CFG493: 0.417 +- 0.095 canonical, 0.345 +- 0.078 alt) pi/6 lies 1.00 / 1.84 errors too high and 1/2 lies 0.80 / 1.63: 1/2 is the nearer one.
> See `deepseek_push/another_kappa_attempt/K19_DATA_SIDE.md`. No word of this lane uses the value.

2026-12-18. Charter `FROZEN_CRITERIA.md` committed alone (local `f9c4e95e90`) before the script and Lean.
`hol1_holonomy.py`: normal **7/7 PASS** (exit 0). MUTATE (`KAPPA_HOL1_MUTATE=1`, W8 relabelled dynamical):
**5/7**, exit 1; Z3 and Z6 fail as declared. **Z5 was declared to fail and did not**: its check only
tests that the word is one of the two allowed words, so it cannot bite; the word itself did flip to
HOLONOMY-PICKS-CIRCUMFERENCE, caught by Z3 and Z6. Lean `HOL1.lean`: 4 theorems, exit 0, no warnings, axioms
{propext, Classical.choice, Quot.sound} (`axioms.txt`). `HOL1_MUTATE.lean`: exit 1, errors in 3 of 4
theorems; the fourth (`zn_twist_ne_one`) only applies the first, which Lean admits after its error, so it
does not fail on its own. Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings
never pooled (the routes are dimensionless).

**Verdict: `HOLONOMY-PICKS-RADIUS`.**

## Table (alpha; kappa = alpha/2; alpha = 1 is the circumference, 2 pi the radius)

| route | alpha | kappa | |
|---|---|---|---|
| W8 velocity c in one thermal period (= TVP-T) | 1 | 1/2 | definitional |
| W9 great-circle length of Euclidean dS (S^4) | 1 | 1/2 | definitional |
| W6 Z_N centre holonomy, N = 6 | pi/3 = 1.0472 | pi/6 = 0.5236 | family, N free |
| W7a S^4 antipodal geodesic | 2 | 1 | |
| W7b S^4 volume length (8 pi^2/3)^(1/4) l | 2.774 | 1.387 | |
| W4 antiperiodic (fermionic) boundary condition | pi | pi/2 | |
| W5 Bohr-Sommerfeld half quantum (Maslov) | pi | pi/2 | |
| W1 unit phase winding, W2 first KK mode, W3 Rindler regularity | 2 pi | pi | |
| W7c S^4 first Laplacian gap | 4 pi | 2 pi | |

Z_N family in full: alpha = 2 pi/N for N = 2..12 (results JSON).

## The theorem

A holonomy of finite order twists by a rational fraction p/q of a full turn, so its lowest rate is
2 pi (p/q) k_B T/hbar and **alpha = 2 pi p/q**. alpha = 1 would make pi = q/(2p) rational. Lean proves, from
Mathlib's `irrational_pi`, that 2 pi p/q != 1 for all integers p, q (q != 0), and so 2 pi/N != 1 for every
N. The numerical scan agrees (closest rational twist 113/710, still 8.5e-8 away). **Every periodic, antiperiodic,
winding or finite-group twist around the thermal circle lands on a rational multiple of 2 pi, never on 1.**
Getting the circumference needs a twist of exactly 1/(2 pi) of a turn, a continuous parameter tuned to
that value, which is TVP-T again.

## Reading

- The 2 pi of the radius is built into anything periodic: a phase that winds once covers 2 pi radians, so
  its gradient is 2 pi/C = 1/radius. The circumference would need a variable that counts *cycles* rather
  than radians, and every mechanism tested counts radians.
- Curved Euclidean de Sitter (S^4) adds factors 2, 2.77 and 4 pi; its great circle is the circumference
  itself but nothing in the geometry selects it over the other lengths.
- **Worth recording, not a derivation:** the Z_6 twist gives kappa = pi/6 = 0.5236, which sits closer to
  the record's empirical kappa_meas = 0.530 +- 0.037 (z = -0.17) than 1/2 does (z = -0.81). Nothing here
  fixes N = 6; with N free it is a one-integer family and is reported, not adopted. On the data it cannot
  be told apart from 1/2 today (the two differ by 4.7 %, about 0.8 sigma).

## Combined with AFA1 and NRM1

AFA1: no action route fixes the frequency at T rather than 2 pi T. NRM1: no physical amplitude does; the
1/2 is exactly the circumference rule. HOL1: no winding, holonomy or boundary condition picks the
circumference, and none of finite order can (pi is irrational). TVP-T stays a postulate; kappa = 1/2 stays
"derived given TVP-1, TVP-T and TVP-3"; frozen v3s stays FITTED.

## Limits

- Route list frozen in the charter, not exhaustive. The theorem covers finite-order (rational) holonomies;
  continuous twists can give any alpha and so fix nothing without a further principle.
- W7 uses the round S^4 as Euclidean de Sitter; its Laplacian gap is the scalar l = 1 eigenvalue.
