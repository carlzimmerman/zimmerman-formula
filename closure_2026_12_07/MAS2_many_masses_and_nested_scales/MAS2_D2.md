# MAS2 D2: is D1's failed Q3' case the grid's? (POST RESULT; committed alone before any D2 number)

D1 (`MAS2_D1.md`, 8c94178e6b) printed its controls first: Q1, Q2, Q6 (1.5e-3) and the split check pass; Q3' passes on
MAS1's E0 best at eps 0.05 (0.0169) and 0.15 (0.0109) but **fails on Part A's s1e4 N 32 best (0.0389 at points >= 2 eps
from every member; line 0.03)**. By D1's own rule that is **GRADER FAILED** for Part B and the Part A re-read. That word
stands and is printed first in the result. The D1 run goes on and prints its rows as information. Seen before writing
this: the controls block and the first Part A re-read rows (s1e4 N 2 / 4 / 8: 1.8393 / 1.9673 / 1.9679, grid 1.73 to
1.79; A_out near 1.45). Kappa = 1/2 FITTED. Adopts nothing.

## Question
At eps 0.05 the grid spacing (0.05) equals the softening, and Part A's own grid ladder Q5 moved by up to 0.13 between
n 128 and 160. A pointwise gap of 0.039 may belong to the grid engine. D2 tests that with the grid engine's own
resolution ladder on points shared by three grids.

## Method (frozen here)
- Configuration: case (iii) only, Part A's s1e4 N 32 best (`mas2_A.json`), eps 0.05; case (i), MAS1 E0 best eps 0.05,
  run beside as information.
- Points: every point whose three coordinates are odd multiples of 1/8, within 0.5 of member 0 and >= 2 eps from every
  member. These are grid points of FFT engine v2 at L = 4 for n = 96 (h 1/12), 160 (h 1/20) and 224 (h 1/28) alike.
- At each point: FFT engine v2 (`mas1_d1.extra_field_v2`, read-only) at n 96, 160, 224; the D1 quadrature (20 x 2000,
  rmin 1e-5 x eps) with its own ladders Q4 (40 x 8000) and Q7 (rmin / 100).
- Gap(n) = max over the points of |quad - FFT_n|.

## Reading
- **GRID-LIMITED**: Gap(96) > Gap(160) > Gap(224), Gap(224) <= 0.03, and the quadrature's Q4 and Q7 change it by
  <= 0.005 at every point. Then Q3' (iii) is read as failed by the grid, not the quadrature, and the D1 words are read
  under the label "D2: the grid-limited reading", beside D1's GRADER FAILED, never in place of it.
- **QUADRATURE NOT CONFIRMED**: anything else. D1's GRADER FAILED stands with no reading of its words.

## By-hand expectation
GRID-LIMITED, Gap(224) near 0.02. Low confidence: with 32 members inside the unit ball some points sit between close
cores, where n 224 (h 0.036) is still coarse.

## Not covered
Other configurations; points within 2 eps of a member (the grid does not resolve them at any n here).
