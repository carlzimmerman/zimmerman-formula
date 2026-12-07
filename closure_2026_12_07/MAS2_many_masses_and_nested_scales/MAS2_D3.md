# MAS2 D3: keep the peak search off the members' exact centres (POST RESULT; committed alone before any D3 number)

D1 (`MAS2_D1.md`, 8c94178e6b) and D2 (`MAS2_D2.md`, 712365eb99) stand as written. Kappa = 1/2 FITTED. Adopts nothing.

## What D1 showed (seen before writing this)
- Controls: Q1, Q2, Q6, split check PASS; Q3' FAILS on Part A's s1e4 N 32 (0.0389) -> D1 **GRADER FAILED**. D2 then read
  the gap as **GRID-LIMITED** (n 96 / 160 / 224: 0.0425 / 0.0268 / 0.0064; quadrature ladders <= 0.0005).
- Part A re-read, every row Q4 and Q7 PASS, peaks 0.003 to 0.14 eps from a member: s1e4 1.8393 / 1.9673 / 1.9679 /
  1.9577 / 1.9797 -> SATURATES (+0.0118); slog 1.8077 / 1.7902 / 1.8983 / 1.8364 / **2.0055** -> GROWS WITH N (+0.1072).
- Part B: the search walked to within 1.4e-6 and 1.4e-7 eps of a member centre on pair lambda 0.1 D 1 and D 2 (inside
  the cutoff rmin = 1e-5 eps) and read 1.7558 and 2.2071; **Q7 caught both** (0.41, 0.49), so both pair words are
  NOT EVALUABLE under D1. The other pair rows landed exactly on a centre (distance 0.0 in floating point) and pass Q7:
  1.9721 (0.1, D 3), 1.6776 / 2.0088 (0.03, D 2 / 3); 1 + |C| there 1.9712, 1.6768, 2.0080. mas1best lambda 0.1 D 1
  1.8504 (Q7 PASS). D1 is still running mas1best and ring8; its rows will be reported as D1's.
- Why: at a point a distance d_c from a member centre with d_c below the cutoff, the omitted ball holds the centre of
  that member's analytic near field (the radial unit field subtracted before the quadrature), and its share is
  mis-counted. At the exact centre it cancels by symmetry, which is why those rows pass.

## Departures (Part B and the depth-4/5 information rows only)
- **D3a** inner cutoff rmin = 1e-7 x the smallest eps (D1: 1e-5).
- **D3b** exclusion: every search read (screen, re-read, Nelder-Mead) counts 0 within 1e-5 eps_j of any member centre
  (100 cutoffs), so graded points sit >= 1e-5 eps from every centre. The field inside a core varies on the null scale
  r_null ~ g_rest eps^3 / m, about 1e-3 to 1e-2 eps in these hierarchies, so the excluded balls hide nothing that
  matters at the 0.01 level.
- **D3c** candidates add 1e-4, 1e-3, 1e-2 eps_j around each member (26 directions) to D1's set.
- Everything else as D1: the 20 x 2000 fine read graded, Q4 and Q7 at the peak (a fail -> that row NOT EVALUABLE), the
  symmetry reduction, MAS1's mass ratios, the stable f, the information rows.
- Controls rerun at the D3 cutoff: Q1, Q2 as frozen; Q6 (D1's constructed field) at rmin 5e-9 with graded distances
  5e-8 to 0.5 (line 0.01), 1e-8 as information. Q3' and D2 concern points >= 2 eps from members, where the cutoff
  change does nothing; D2's reading carries.

## Words
Part A: D1's rows (all passed Q4 and Q7, all outside the D3 exclusion). Part B: D3's rows. Frozen lines throughout.
Overall: the largest graded A of Part A (D1) and Part B (D3, depth <= 3). Printed under the label "D2/D3 reading",
beside D1's GRADER FAILED, never in place of it.

## D3 mutant (`mas2_d3_MUTATE.*`)
D1's cutoff and no exclusion, on pair lambda 0.1 D 2: Q7 must FAIL (exit 1).

## By-hand expectation (post result, not blind)
Pair rows near 1 + |C|: 1.345 / 1.66 / 1.97 (lambda 0.1) and 1.345 / 1.68 / 2.01 (0.03), GROWS PER LEVEL. Overall
just over 2 (Part A slog N 32 already 2.0055): SHAPE-AMPLIFIED, MODEST, on the knife edge of the 2.0 line.
