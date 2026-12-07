# EIM1 departure 1 (PRE-RESULT, POST LOOK-UP): what alpha the graded rows use where nothing was found

Committed alone, after the look-up and before `eim1_inputs.csv` is committed and before any script or re-graded number
exists. It is a departure from `EIM1_CRITERIA.md` (4b1d6e64e9) because the frozen IMF rule 3 cannot be applied: it is
labelled as such and does not change any other frozen item. kappa = 1/2 FITTED. Adopts nothing.

## What the look-up found that the criteria did not foresee

- NGC 720, NGC 4125 and NGC 4261 have no spectroscopic (stellar-population) IMF measurement of their own in the
  sources reached (searches by galaxy name; MASSIVE XVI / XXI, van Dokkum+2017, Conroy & van Dokkum 2012b, Lagattuta+2017
  samples checked; details in `EIM1_INPUTS.md`).
- Rule 3 asks for "the most recent spectroscopic alpha-sigma relation found whose coefficients are printed in the
  paper's text or a table and which is stated relative to Kroupa (or with a stated conversion)". None qualifying was
  found:
  - Conroy & van Dokkum 2012b (arXiv:1205.6473): the power laws in their Fig. 13 "were not fits"; indices "chosen by eye";
    no coefficients printed.
  - Gu+2022 MASSIVE XVI (arXiv:2110.11985): only multivariate fits on standardised variables (Table 4, Eqs. 1-2), with no
    standardisation constants found; text says within MASSIVE "basically no correlation" with sigma.
  - Smith 2014 (arXiv:1403.6114): slope Delta log alpha / Delta log sigma = 0.63 +- 0.18 for CvD12, no intercept printed.
  - Spiniello+2014 (arXiv:1305.2873) and Ferreras+2013: relations for an IMF SLOPE x or Gamma, with no stated mapping to
    alpha relative to Kroupa.
  - Posacki+2015, Treu+2010, Cappellari+2013 relations are lensing / dynamical (halo-model dependent): excluded by rule 4.
- So for these three galaxies the frozen rule gives nothing, and the criteria do not say what the graded rows then use.

## The departure (fixed now, before any number)

1. In graded rows G + gas and C + gas, NGC 720, NGC 4125 and NGC 4261 keep **alpha = 1 (Kroupa)**, i.e. QX18's own value,
   flagged NONE-FOUND. This choice changes nothing for them relative to QX18. Reading for and against at equal strength:
   it is the only choice that adds no assumed number; and it is not neutral, because the literature these galaxies' central
   dispersions (235-296 km/s, Babyk+2018 Table 2 from LEDA) sit in reports alpha > 1 on average, so it pushes D UP.
2. Two INFORMATION bracket rows, printed beside every graded row, never graded:
   - B-SALP: the three at QX18's Salpeter factor (ups_salp/ups_krou of each galaxy);
   - B-MEAN: the three at the mean of the four measured galaxies' row-G alphas (row G and row C alike, as global alpha).
   The result states whether the word would differ under either bracket.
3. The count for the NOT EVALUABLE rule is unchanged: own spectroscopic measurements are counted as the criteria define.

Nothing else in `EIM1_CRITERIA.md` is changed.
