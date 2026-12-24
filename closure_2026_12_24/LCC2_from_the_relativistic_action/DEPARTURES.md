# LCC2 departures

1. **No frozen file was changed.** LCC2_Statement.lean, FROZEN_CRITERIA.md and lcc2_known.py stand as in 0abfc49b37.
2. **A gap in the frozen action.** RFM3's action has the term kap mu sqrt(-g). `rel` leaves it out, and the criteria do not say so. `kap_mu_drops` in LCC2_Extra.lean shows that it does not matter: with kap and mu given numbers that scale as nu does, its change is of third order and does not reach the slow limit. Written after the proofs of U1 to U8.
3. **A step the criteria left silent.** U4 uses gravity's form with first slopes. That the divergence of U1 drops out of a change inside a ball is now `hilbert_rest` in the same file, for metrics with two continuous slopes. For metrics with corners, which U4 allows, the first-slope form is taken as the action.
4. **Known answers were run before the freeze,** as the criteria say; the run takes about two and a half minutes.
5. The build takes about five minutes on a busy machine.
