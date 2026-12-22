# NWT3 DEPARTURES

- **D1, before any number.** E4 and E5 were added in `CANDIDATES_R2.md`, committed alone, because E2 and E3 should fail G4 on paper.
- **D2, wrong first number for E1's growth (discarded).** The first run gave 90 to 300 times the standard growth. Cause: I had
  put lambda -> infinity into SHO30's reduced action, which is for lambda K^2, not lambda (K - Kbar)^2. A second version had a
  background term dropped (9H^2 - 3 Lambda = 3r, not 0) and gave 2.45 with the law off. Both were caught by a known-answer
  check added then: law off must return 1, constant W must return the ordinary power. The present version returns
  1.013 and 1.500, and E1 agrees with E4's separate code (4.78 and 4.76).
- **D3, top-hat corrected twice.** First version: the law read the patch's total mass, cosmic mean included, and its energy was cut
  at 5 Mpc. Now it reads the excess mass, and the smoothed density includes the mean. The outer edge was then held fixed,
  since an edge moving with the patch does not follow from one Lagrangian. Check added: a straight-line key must change nothing (0.4 per cent).
  The word was the same in all versions.
- **D4, added after the numbers, POST HOC.** The frozen 20 per cent line compares with a law that is always on. Even a patch with no
  law misses it, so that line cannot be passed by any key that is off on the web: it was badly set. The frozen word stays and
  is printed. Beside it is a fairer test: turnaround within 1.2 times the law-free time, and the law at 90 per cent today for
  baryons 1e7 to 1e11 Msun, with one setting. The word is the same.
- **D5.** The static-force item (CANDIDATES 9) was coded as a check that expects failure. It does not fail at 30 and 300 kpc. It is now
  printed as a result. My hand estimate there was wrong (an arithmetic slip of about 50 in the energy per mass).
- **D6.** E4's count on an inhomogeneous background was added to `nwt3_count.py` after the linear count.
- **D7.** The exponential key of CANDIDATES was not run through the top-hat. E2c was not given a full count, only the failed closure.

Everything tried: 5 constructions; with sourcing (all, baryons) and key versions (L, K) 11; key shapes 3; the scan of D4 is
15 settings x 5 masses x 2 key versions x 2 footings.
