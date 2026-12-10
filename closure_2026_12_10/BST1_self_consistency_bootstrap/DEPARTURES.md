# BST1 departures from FROZEN_CRITERIA.md

- **D1 (code only).** The installed numpy has no `trapezoid`. `bst1.py` uses `np.trapz` through a shim. No number
  depends on this.
- **D2 (MUTATE expectation).** The frozen file said (c1)-(c6) must all lose their solutions under nu = 1. Two of them
  keep a root:
  - c5 (g_N(L) = a0) is law-free by definition;
  - c6 (g(L) = a0) reduces to g_N = a0, so y = 1, under Newton.

  d4 and d5 are law-free too and keep theirs. Every phantom-based condition loses its solution as frozen. No word
  depends on c5, c6, d4 or d5 surviving MUTATE.
- **D3 (K1).** The planted toy is recovered exactly, but it does not reach DERIVED: p_glob 0.044 and p_N2 0.025. As
  frozen, this is reported and the words are capped below DERIVED. No word changes, because no X or L* condition lands
  and kappa's null rate is 0.16-0.18 per condition.
- **D4 (counting).** c1 and c6 have the same root (y = 1/2). As frozen, each is listed and counted, so N2's real count
  for the canonical Sun window is 2. Counted once, p_N2 would be larger, and the word NUMEROLOGY-LEVEL is unchanged.
- **D5 (d1).** The frozen inner cut r_min = r_M/100 makes the on-shell energy dominated by the Newtonian self-energy at
  the cut, which scales as sqrt(a0). The result, monotone with no stationary point, holds on that definition. A fixed
  physical cut was not run.
- **D6 (c2, Pal 4).** For Pal 4, the target r_M/a times 3 pi/32 lies below the integral's value at rho = 50, so the
  root is found in the near zone: L = 0.31-0.37 pc. For the Sun, the asymptotic log tail is used: log10 L/pc is about
  4e5. Both are reported as computed.
