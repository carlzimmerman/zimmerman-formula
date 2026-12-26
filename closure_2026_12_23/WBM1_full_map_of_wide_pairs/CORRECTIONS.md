# Corrections from the audit of every wide-pair result

2026-12-23. Part of [WBM1](RESULT.md). Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED on both footings. Pairs of
numbers are canonical / alt, never pooled. The full tables are in `audit/`.

## The four faults that did the damage

1. **Made-up skies without the cut on fast pairs.** The catalogue throws out pairs that move too fast to be bound. Several of our model skies with hidden stars
   did not. They then show hidden stars making a false boost that the real catalogue never lets in.
2. **The error quoted without its systematic part,** so that 2.2 errors became 3.
3. **Gaia's parallax offset** left out of the pairs' distances.
4. **The same pairs counted twice** as if they were new evidence.

## Results that do not stand

| lane | what falls | what holds now |
|---|---|---|
| DP2, table of hidden stars | hidden stars raise gamma by 0.013 to 0.042 | fault 1: with the cut about 0 (-0.002 at a share of 0.2) |
| DR4HIS1, row P4 | gamma 1.084 KILLED | fault 2: 2.2 / 2.8 errors away, not killed |
| DR4HIS1, row S5 | a window EXCLUDED | fault 2: 1.6 to 2.2 errors, not excluded; ARA3 and AST1 still use it |
| DR4HIS1, row P7, and QW6_DR4_COMPANION | a split by direction, +0.21 / +0.11 | made in two sky frames at once; in one frame -0.02 / +0.03: no split |
| DR4EST1, hidden-star rows | hidden stars raise gamma by 0.045 / 0.104 (near / far) | fault 1: -0.008 / -0.023; the overall NO WORD stays |
| DR4TR1, gamma | hidden stars lift the far sample above the near one | fault 1: they lower both by about 0.02; NO WORD stays |
| DR4VAR1 | "not build noise alone" | the registered draw is itself 2.4 / 3.8 build errors above the mean of 51 rebuilds; build noise can explain the difference |
| DR4XA1, one pair of numbers | a single companion term of 0.07 km/s and 0.18 of the mass | 0.100 km/s and 0.26 |
| ARA5, Newton with a free scale | DISFAVOURED | fault 2: MARGINAL on both |
| DR4TD1, question 1 | NO WORD, because the second path failed | fault 1 was in the second path; it now passes, and the lane's rule gives PREDICTS PART OF IT, 44 +- 8 per cent |
| DR4TIA1, rows P-HI and T2 | hidden stars reach the registered gamma (1.113 and 1.195) | fault 1: 1.00 and 1.04; no sky reaches it |
| WBN1, section 2 | the same two populations | the same |
| RAW2, finding F14 | the estimator carries most of the excess | too many chance pairs were taken away; the value rises by about 0.03 and the claim weakens |
| WB3D1, combination | 2.7 / 3.3 errors from Newton with the DR4 pairs added | fault 4: at least 15 of the 36 pairs are among the 7,416 |
| DATAAUDIT, section 4 | companions lower gamma by 0.05 to 0.10 | it used another cut than ours |
| MBF13, comparison with DR4 | EXCLUDED on alt, door shut | fault 2: 2.2 / 2.8 errors, 1.8 / 2.7 with fault 3 mended; the door is not shown to be shut |
| DOR1, row R40 | touched but stands | fault 2: canonical needs no boost, alt lies just under its line |
| WBY1 | NOT-LAW-SHAPE | fault 3: the order of the two laws turns; no win for the law either |

## Published notes that need a word. Drafts only: nothing is deposited without Carl's yes

Every one of them says that its numbers are after the fact and decide nothing. None of these changes a headline.

- **WBN1** (10.5281/zenodo.24878866), section 2 and the abstract's first item. Draft: "The model skies used here lacked the catalogue's cut on pairs that move too fast.
  With it, none of the hidden-star populations tried reaches the registered value: the two that did, at 1.113 / 1.115 and 1.195 / 1.200, give 1.003 / 1.001 and 1.039 / 1.037."
- **GEX1** (10.5281/zenodo.24863666), the table of clues. Draft: "Companions can lower gamma as well as raise it once the catalogue's cut is applied. '2.1 to 2.3 sigma' and 'its check
  failed' rest on skies without that cut. With Gaia's parallax offset the value is 1.110 / 1.145."
- **WBD1** (10.5281/zenodo.24848142), section 3. Draft: "The second code path lacked the catalogue's cut on fast pairs. With it the two paths differ by 0.003, the check passes, and the word
  is PREDICTS PART OF IT."
- **DR4XA1** (10.5281/zenodo.24798824), one sentence. Draft: "The single companion term is 0.100 km/s and 0.26 of the mass, not 0.07 and 0.18; what it leaves, +0.029, is unchanged."
- **DR4FIRST1** version 1.1, the rows on scale against distance. Draft: "The columns with companions came from skies without the cut on fast pairs and should not be used."
- **DLN1** (10.5281/zenodo.24982789) and **CLS1** (10.5281/zenodo.24764103): their values have no parallax offset. Draft: "With Gaia's offset the pairs within 250 pc move down by 0.0275 / 0.0125."
- **DR5PRE1** (10.5281/zenodo.24764094), before Gaia DR5 comes out: it does not say which parallaxes will be used. That needs a rule before the data, not after.
- **PZA1 / DR4RES1** version 2.1 (10.5281/zenodo.25536872): its numbers are right, but it does not say that the registered draw of the last cut is a high one, nor that the two stars' motions were
  subtracted in a slightly wrong way. A page in its archive quotes 1.03 for hidden stars, which is too high.

**2026-12-24:** all eight corrected versions are written and checked in lane WCN1 (`closure_2026_12_24/WCN1_corrected_wide_pair_notes/`). They are drafts: nothing is deposited, they wait for Carl's yes, and the folder is not in the public copy. Where a draft above and WCN1 differ, WCN1 counts: every number there was made again.

## Smaller things, open in our own pages

ARA3 (`FAMILIES.md`) and AST1 (`RESULT.md`) use row S5. DR4SC1's columns with companions use fault 1. `WBC_COMPANION_TALLY.md` heads with 586 companions, which a later count replaced. The first
page of the repository quotes the pairs without the parallax offset; that page is on hold.
