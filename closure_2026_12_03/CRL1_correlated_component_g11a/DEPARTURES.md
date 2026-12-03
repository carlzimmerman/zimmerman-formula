# CRL1 departures from FROZEN_CRITERIA.md (49eed76502)

All five were found by the independent review (an Opus subagent reading `crl1.py` against KRR1 and ISO1) after the first
run. That run printed G11a FAILS EVEN AT THE UPPER BOUND on both footings, with every check passing. The run was
repeated with all five repairs, and its outputs replace the first run's. No repair changes a word.

- **D1. The planted twin was an identity.** With noiseless planted data, A = 1 holds by algebra and the grade always
  passes. It is kept, labelled as an identity check. A real twin is added: the plant plus one noise draw from KiDS's
  covariance (seed 20261203). The amplitude must come back within 3 sigma of 1.
- **D2. Wrong labels in bins 1-2.** The counted neighbours there show a deficit around isolated lenses (M_a1 < 0), so
  the budget printed a negative "overcount". The overcount is now max(M_a1, 0), and the deficit is flagged. f_cnt was
  already clamped to 0.
- **D3. M_a1 was not counted-once consistent.** Shells inside rule 6's r_ta now carry baryons only, as a1 does. r_ex
  is KRR1's x_ta r_M (0.685 / 1.011 / 1.208 / 1.406 Mpc); rule 6's r_ta is 0.691 / 1.004 / 1.214 / 1.412.
- **D4. The unpinned-sigma8 reading used the pinned f_cnt.** It now uses its own overlap fraction. That reading is
  information only.
- **D5. U bounds the mass, not the ESD.** The criteria call U an upper bound and say its failure holds for every
  overlap rule. U bounds the added mass. But a2 with its exclusion hole has a negative ESD just inside about r_ex, so
  adding S lowers the model in the 0.5-1.1 Mpc group. That monotonicity claim therefore does not hold for the ESD.
  The fraction of S is now scanned over [0, 1] in steps of 0.1. The word carries whether any fraction passes. A word
  of "every fraction FAILS" is then a computed statement, not a bound.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
