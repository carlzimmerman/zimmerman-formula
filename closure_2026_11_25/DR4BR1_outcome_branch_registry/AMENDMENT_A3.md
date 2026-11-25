# DR4BR1 AMENDMENT A3 (2026-11-25, pre-data, before any DR4 byte exists)

Sources: the lane's own Lean certificate (`DR4BR1.lean`, theorem `a1_overlap`) and an independent check by a separate
agent with its own code (scratch, not in the repository; it did not use `dr4br1.py`). The check reproduced the bare law's
gamma-hat (1.1925 / 1.2375, kappa 0.9946 / 0.9956), its r_b per bin (within 0.0005) and the mass-split sign. It found the
following, each answered here.

**(a) Rule order.** A1 (c)'s Newton condition and the chain condition can hold together: a world on the chain's law at
xi = 0.061 pc (alt, N 30,000, noise-free) has chi^2 N 13.3, S(floor) 23.4, S(best) 0.0, L 587 and was named BN by run 2's
code, which tested BN first. **From A3 the chain is tested first** (BS, then BN, then BL), as `DR4BR1.lean`'s `rule` states.

**(b) Normalisation.** On the day r_b has no free normalisation, while gamma-hat has kappa free in [0.95, 1.05]. A
Newtonian world with a flat +0.03 offset in r_b (about a 6 % mass-scale or eccentricity mismatch) reads Newton-side in
gamma-hat and rejects T_N in the profile. **From A3 every template carries one free additive constant c, bounded |c| <= 0.05
(the kappa window's reach), fitted per template by weighted least squares and clipped to the bound.** The chi^2 counts are
reduced by one degree of freedom. The rule then compares shapes, not levels. New check K7: a Newtonian world with a flat
+0.03 offset is named BN in >= 90 % of draws at N 30,000.

**(c) Routing by gamma-hat.** Section 1 sent gamma-hat between the chain's ceiling and its falsification line to BM
without reading the profile; a true bare-law world lands there with probability 3-17 % at DR4's N. **From A3 the branch is
the profile rule's name on every footing**, and gamma-hat's frozen label must be compatible with it:
- BN is compatible with LAW_FIRST_EXCLUDED and the UNDECIDED labels;
- BS with gamma-hat at or below the chain's falsification line;
- BL with gamma-hat at or above the chain's ceiling, including the guard zone under A2's conditions.
An incompatible pair is reported as "gamma-hat / profile split", with no branch. BM is what remains: gamma-hat between the
chain's ceiling and its falsification line with the profile unresolved. The frozen verdicts are untouched.

**(d) The bare law's number carries two systematics the lane did not.** The solver is not converged at y_tot below about
0.1 (B moves 0.01-0.04 between m = 8, 12, 16); at N 288, m 12 gamma-hat is 1.1950 / 1.2425. The equal-mass shortcut: with
each star's self-field subtracted, a q = 0.5 table moves the canonical gamma-hat to 1.1875. **The registered bare-law
gamma-hat becomes a bracket: 1.1875-1.1950 canonical, 1.2375-1.2425 alt (resolution only on alt).** The templates' shapes
are unchanged to the stated precision (20-30 kAU r_b 0.1498 -> 0.1534 canonical at the finer grid).

**(e) Stated against interest, to be carried wherever the registry is stated.**
- The bare law sits about 0.011 above Arm A's registered band top on both footings (1.1814 / 1.2267), although Amendment 10
  said its QUMOND fork agrees with AQUAL to 0.005. Recorded, not repaired.
- BN's follow-on tests (r_b flat, no mass split) are those of plain Newtonian gravity. BN has no wide-binary prediction of
  its own; its own content is the Milky Way seal of 2026-11-24b.
- BS can absorb a profile with any intermediate rise (half the bare law's amplitude is named BS in most draws), because xi
  is free. A BS name means "the chain's shape fits", not that the chain is the only theory that could.
- At DR4's expected N (about 8,000) a third of true Newton or chain-floor worlds come out unresolved; K4 is certified at
  N 30,000. The naming rates at N 8,000 are printed.
- A2 was written right after seeing the bare law land at 1.2375 on alt; it opens the guard zone for naming BL only, which
  Amendment 10(d) had declined to repair for scoring. A2's contamination condition checks the NSS-off rung at 20-30 kAU only.
- Every non-null outcome names one of the record's theories. The anti-hedging rule (a branch is dead if its own profile is
  rejected) is what keeps that from being read as a win.
