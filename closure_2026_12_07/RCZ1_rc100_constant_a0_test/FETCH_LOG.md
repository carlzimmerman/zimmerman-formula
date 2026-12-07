# RCZ1 fetch log

Under the owner's go ("Yes, fetch RC100", `closure_2026_12_07/OWNER_DECISION_2026-12-07b_RC100_FETCH.md`). All
requests anonymous, user agent `curl/8`, one connection at a time, no account, no log-in, no terms accepted, no
personal or project detail in any request. Files kept untracked in the lane's `raw/` folder (never committed). Nothing
executed from them. Total kept 3.88 MB (limit 50 MB).

The fetch was made before `FROZEN_CRITERIA.md` was committed, to learn the columns (as the brief allows): only the
paper's text and the table header were read before the criteria (plus the two rows disclosed there).

| UTC (`date -u`) | URL | HTTP | bytes | sha256 | use |
|---|---|---|---|---|---|
| 2026-12-07T01:58:30Z | https://arxiv.org/e-print/2209.12199 (redirected to /src/) | 200 | 3265238 | a04738e47a61b761a693ba7b156d16240fcffbb1d9252df9456ca4d209aeff22 | a PDF, not LaTeX source; text read for definitions; its Table 3 is a raster image |
| 2026-12-07T01:58:36Z | https://cdsarc.cds.unistra.fr/ftp/J/ApJ/944/78/ReadMe | 404 | 4245 | (error page, deleted) | not in VizieR |
| 2026-12-07T01:58:37Z | https://vizier.cfa.harvard.edu/ftp/J/ApJ/944/78/ReadMe | 404 | 236 | (error page, deleted) | not in VizieR |
| 2026-12-07T01:58:59Z | https://arxiv.org/abs/2209.12199 | 200 | 48027 | d7da1c15cb1a280838407da7d0ff25b14245a2f5da939a439d62d859754a7dd1 | to read the journal DOI 10.3847/1538-4357/aca9cf |
| 2026-12-07T01:59:02Z | https://iopscience.iop.org/article/10.3847/1538-4357/aca9cf | 200 | 549046 | d1164d5d4b7825506db7c74945405c8c6ccc1e6ace4d01d27dcf2cb70f4f9835 | to locate the open table links |
| 2026-12-07T01:59:12Z | https://iopscience.iop.org/0004-637X/944/1/78/suppdata/apjaca9cft1_ascii.txt?doi=10.3847/1538-4357/aca9cf | 200 | 682 | 56159ff5e869a18f48927a67960ced9ebf062cc335ba85da982ece8ab64f56c6 | not used |
| 2026-12-07T01:59:12Z | .../suppdata/apjaca9cft2_ascii.txt?doi=10.3847/1538-4357/aca9cf | 200 | 1220 | 6ecac2229c38235b8d59db6c291dfbb38ae973c6bfbe73891403f5acce064fda | not used |
| 2026-12-07T01:59:13Z | .../suppdata/apjaca9cft3_ascii.txt?doi=10.3847/1538-4357/aca9cf | 200 | 12862 | 0e1f7a2b78e8df321abcb35e379e8905b1e3dcce67363613943320de2682bee6 | **Table B1, the per-galaxy table (100 rows); the only graded source** |
| 2026-12-07T01:59:13Z | .../suppdata/apjaca9cft4_ascii.txt?doi=10.3847/1538-4357/aca9cf | 200 | 586 | b3829c358449779e6e7614fc11971a3aa03b6c6c20db6496b177ff5d8ffd7fa5 | not used |

Split: `python3 -I -B rcz1_split.py raw/apjaca9cft3_ascii.txt` -> `inputs.csv` (100 rows) and `outcome.csv`
(100 rows); 0 rows dropped.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
