# DR4AN2 departures (append-only)

- **D-AN2-01 (before any mock result beyond one smoke-test sky):** R raised from 64 to 256 skies per sample. One realisation of
  all twelve hypotheses takes about 14 s, and the per-sky difference split_hyp - split_H0 scatters by several hundredths, so 64
  skies would give the predicted splits only to about +-0.009, larger than the registered size (+0.0013 to +0.0046). Power
  fractions are taken over the same 256 skies. The single smoke-test sky (k = 0, R = 1, deleted) was looked at for timing and
  sanity; nothing else changes.
- **D-AN2-02 (implementation detail, recorded before the mock run):** sky seeds (orbits, noise, barycentre) are
  20261215000 + k (250 pc) and 20261215500 + k (shell); the companion draws of COMP use default_rng([sky seed, 99]). Fits in
  the mocks share one generator per sky, 20261211000 + k, used in hypothesis order (so the fit bootstrap is not common across
  hypotheses). The 250 pc slope (c) and the permutation slopes use default_rng(20261210), not the recorded state (the split
  (a) of the 250 pc sample uses the recorded state, as frozen).
- **D-AN2-03 (disclosure):** while the 256-sky run was going, the scoring script `an2_result.py` was debugged on a copy of the
  first six finished skies (read-only copy in the scratchpad, deleted). Its output was seen. Afterwards one print line was added
  (pairs needed at the prediction's upper bound and at the registered E5 size); no threshold, statistic, word rule or twin rule
  was changed.
