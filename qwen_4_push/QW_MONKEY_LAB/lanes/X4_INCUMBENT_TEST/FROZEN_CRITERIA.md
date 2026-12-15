# X4_INCUMBENT_TEST: is run x4's best genome robust to which clusters are sealed? (frozen before any number)

**The genome.** x4 (D9 + D10, `--rows xcop --phi --pvar comp`), generation 2429, 105 ops, taken verbatim from hall_of_fame.jsonl and graded fixed. It is not a click on its own split: alt SPARC z is -3.15, and canonical sealed 1.748 is above the bar of 1.445.

**Test.**
- Test A of X2_CLICK_TEST (criteria 8c813a642c), unchanged: 200 reseals, seed 20261215, a random 4 of 12 clusters plus a third of SPARC.
- A reseal passes when, on both footings: sealed < law, sealed < the search-half family-mean bar, and every family |z| <= 2.
- SPARC uses its real composition (D10).

**Word.** ROBUST at 80% or more of reseals passing, FRAGILE at 50-80%, FAILS below 50%.

**Printed.** Full-data chi^2 (genome vs law), and the full-data family z on both footings.

Termination line: kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
