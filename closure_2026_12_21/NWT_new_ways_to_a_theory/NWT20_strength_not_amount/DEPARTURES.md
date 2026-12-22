# NWT20 departures from CANDIDATES.md

- **D1. Nuisance start.** The first control run found Planck nuisances 2.0 worse than F1A's stored fit (a local minimum), so KA3 failed.
  Nuisances are now also started from F1A's stored best fit. KA3 then agrees to 0.001. Made before any graded fit.
- **D2. Fit procedure.** Several Gauss-Newton steps are taken with one set of derivatives, and a nuisance that sits on its bound is held
  there. This changes only the speed and the path of the search; every quoted chi2 is a full evaluation with nuisances re-profiled.
- **D3. The patched equations, three repairs.** An early f = 1 fit (chi2 3692.35) used the unrepaired code and was deleted. It was caught
  because one strength had an absurd derivative; a scan then showed spectra wrong by up to a factor 1700.
  1. The solver fixes which entries of its matrix are non-zero at the start of each interval. A strength that begins at exactly zero broke
     it. A floor of 1e-6 on both strengths repairs it; the response is now smooth and proportional to the strength.
  2. The strengths were read in a way that was unsafe with several threads. Repaired, though not the cause.
  3. The frozen horizon cut S = 1/(1 + (aH/k)^2) lets a force act on scales larger than the horizon and does not conserve energy there. It is now
     S^2, and the carrier's pressure is included in the continuity equations (-3 aH x force/k^2). Forces inside the horizon are unchanged.
  All three controls were rerun and pass after the repair.
- **D4. The argument.** CANDIDATES.md expected the ratio (damping length)/(sound horizon) to settle the matter by itself. It does not: halving
  the cold changes it by only 1.6 per cent, which 9 per cent more baryons would undo. The result rests on the full fit, not on that ratio.
- **D5. Extra fits.** f = 1.05 and a fit at f = 0.5 without any extra pull were added for orientation. The f = 0.95 to 1.05 range does not enter
  the word.
- **D6. Branch C.** Only constant forms, and a switch at z = 3 that acts on all scales, were run. A late repulsion of finite range was not.
- **D7. Path.** Steps at f = 0.65 and 0.33 were added, and each start is a straight-line continuation of the two fits before it. The jump from 0.8 to
  0.5 in one step went too slowly and was stopped.
- **D8.** The allowed range of h was widened from 1.5 to 3 for f = 0.185, because the fit wanted more than 1.5.
- **D9. A second rescue path.** The f = 0.185 rescue was also started from a continuation of the f = 0.5 and 0.33 rescues (x0185). It ended higher
  (5031 against 4907), so the lower one is quoted.
