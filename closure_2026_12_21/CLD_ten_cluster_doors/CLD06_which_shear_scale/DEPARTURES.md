# CLD06 departures from PLAN.md

- **D1. DES against KiDS: the printed number is not what the printed points show** (after seeing the digitised points, before any scale or joint number). KA3 passes for HSC: the plain mean of the 18 points is +0.212, as printed. It fails for
  DES: the points give -0.071 (plain) and +0.051 (inverse variance), not -0.117. A plain mean of (X - KiDS) / X is pulled down wherever X's own signal is low by chance; one DES point at -1.6 +- 0.6 does most of it. Both comparisons are therefore
  re-averaged in one way, as a ratio of template-weighted sums (`cld06_pairs.py`, mock-tested). The printed numbers stay as variants. This moves DES from below KiDS to level with it, which works **against** form B.
- **D2. KA2 fails as written:** the three-survey relation, with numbers I recalled, gives masses 0.19 dex below the catalogue's. The plan's fallback is used (DES masses directly, no ratio to the catalogue). In its place the same code is checked
  against the 25 median masses printed in the DES paper's fit figure: median +0.001 dex, scatter 0.05 (line 0.03): PASS. The paper's "best guess" is the peak per unit mass, with the shear-mass scatter folded in.
- **D3. HSC source redshifts: the density check fails** (before the scales were combined). The planned cut keeps 15.8 sources per arcmin^2 at lens z 0.1 and 4.2 at 0.8; the paper has about 11 and 1.5. A stricter cut that returns the paper's
  density was added as a bracket and its difference is in the error. The effect stays at or below +0.01 dex at the lens redshifts that matter.
- **D4. Two variants added** (written before the word was computed): without the same-lens piece, without the shared clusters. Neither changes the word.
- **D5. DES rows: 60 clusters per row, not up to 150** (machine load). The sampling error is in the row's error.
- **D6. The planned second route for the DES rows fails** (after seeing it). One cell at the median count rate and redshift gives +0.251 / +0.092 against +0.182 / +0.048 (line 0.04). The shear integral itself agrees to 0.0003 dex; the
  gap is how clusters are averaged (curvature 0.03, mean of logs 0.02). A method error of 0.05 dex per row was then added. Results with and without it are both printed. It makes both models look better, so read the DES rows as weak.
- **D7. Extended fit: the obscuration error is common to the seven KiDS rows** (amplitude of one model); the tool can only take it as independent. Both are printed; p differs by at most 0.033.
- **D8. An expectation of the plan was wrong.** It said that raising the KiDS rows works against form B. It lowers chi-square for both models, because the KiDS rows lie below the others.
