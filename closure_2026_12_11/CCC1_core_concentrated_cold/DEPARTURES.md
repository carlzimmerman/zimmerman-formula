# CCC1 departures from FROZEN_CRITERIA.md (0a4372ee08)

- **D1: SPARC v_Phi inner piece.** Section 4 says "below the first point V^2 taken linear in r (contributes V_1^2 / 2)".
  V^2 linear in r would contribute V_1^2; the stated contribution V_1^2 / 2 is V linear in r (solid body), and that is
  what the code uses. The threshold galaxy UGC 09133 is bulge-dominated; the inner piece is a small part of its v_Phi.
- **D2: budget.** Section 3 gives eta <= 5.41 as sufficient for M_c <= 5.41 M_b(<r_ta). The additive fit has eta 10.73 /
  9.72, so the sufficient test fails; the inequality itself was then evaluated directly on the G13a chain's profiles for
  every gated cluster (M_c(<r_ta) / (5.41 M_b(<r_ta)): median 0.42 / 0.38, max 0.46 / 0.42; none over). X-COP's own
  M_b(<r_ta) was not computed; with the chain's median M_b(<r_ta)/M_b(<R500) = 4.09 it would need only >= 1.98. Read as
  BUDGET MET, with that limit. The law-source fit (5.29 / 4.38) meets the sufficient test.
- **D3: K2 and GM brackets on G13a run after the primary word was read**, in `ccc1_cluster_brackets.py`. To allow the
  mass gate, `ccc1_clusters.py` gained an optional branch (`mth`) after its logged run; without `mth` it is inactive, so
  the logged run is the code as committed. Every bracket gives the same word.
- **D4: a bug in the first main run.** The K2 KiDS-RAR control compared the K2 gate values to the primary threshold
  (reading "BROKEN" for alt K2). It was seen, fixed (the K2 threshold), and the run repeated; only the K2 KiDS-RAR rows
  changed (all KiDS bins then have g = 0, as the threshold rule requires).
- **D5: P2 predictions added to `ccc1_main.py` after the cluster run.** The rest of `run_main.txt` is identical to the
  run before (checked by diff, timing line aside).
- **D6: the X-COP fit grid.** eta on [0, 20] in steps of 0.05 and s on 121 log steps over [0.01, 10], then L-BFGS-B; the
  same fit is reached under K2 and GM because all seven X-COP clusters are gated on in every reading.
