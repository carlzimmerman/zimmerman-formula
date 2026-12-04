# DR4RS1 departures (append-only)

## D-RS1-01 (2026-12-04, after the one run, rs1_check.py and rs1_words.py; written before the number it introduces)

The second path disagrees with the headline in U (D = +0.0073 +- 0.0188 against D2 = -0.0246 +- 0.0202; |D - D2| = 0.032,
tolerance 0.019), so U's word is NO WORD by the frozen rule; V agrees (+0.0300 +- 0.0163 against +0.0356 +- 0.0177). The two
paths weight separation differently: the headline weights each of the 14 sub-bins by the inverse variance of its difference
(dominated by 2-7 kAU, where kept pairs are many), the second path by the pool's own pair count in 28 fine sub-bins (more
weight at 7-30 kAU, where U's kept pairs are few: 6-47 per sub-bin). Information only, added now and not part of any word:
`rs1_diag.py` recombines the headline's own per-sub-bin Deltas (`rs1_headline_cells.npz`) with pool-count weights (the
second path's weighting) and, separately, over 2-7 kAU and 7-30 kAU. No word, gate or twin changes; the frozen word for U
stays NO WORD.
