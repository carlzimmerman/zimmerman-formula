# X2_CLICK_TEST: is run x2's click robust, and does it survive SPARC's real gas-to-stars ratio? (frozen before any number)

**The click.** Run x2 (D9, `--rows xcop --phi --pvar comp`), generation 197, taken verbatim from its hall_of_fame.jsonl. It is graded fixed: no refit, no new constant.
- F = modB(m)(z) = F_B(z m)/m, with m = p^3 exp(-4 p^(-1/4)) and p = log10(M_gas/M_star)(<r).

**Test A (reseal, as in the run).**
- 200 reseals, seed 20261215. Each one seals a random 4 of the 12 clusters, plus a random third of SPARC.
- A reseal PASSES when, on both footings:
  - sealed chi^2 < the law's;
  - sealed chi^2 < the family-mean bar fitted on that reseal's search half;
  - every family |z| <= 2 on the sealed half.
- The null-population part of the run's click rule is not re-run (it needs a fresh evolution) and is reported as dropped.

**Test B (SPARC real composition).** The run gave every SPARC row the flagged constant p = 3. Here each galaxy instead gets
p = log10(1.33 M_HI / (0.5 L[3.6])), from SPARC_Lelli2016c.mrt (galaxy totals, Upsilon* = 0.5 at 3.6 micron). Test A is then repeated.
- Galaxies with p <= 0 are fed as is if the formula is finite there. A non-finite prediction counts as a FAIL for that reseal.

**Words.**
- Per test: ROBUST if at least 80% of reseals pass, FRAGILE if 50-80%, FAILS below 50%.
- Overall: SURVIVES only if A and B are both ROBUST.

**Printed, not graded.**
- Full-data chi^2, click vs law, both footings.
- SPARC family z at constant p in {1, 2, 3, 4, 5}.

Termination line: kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
