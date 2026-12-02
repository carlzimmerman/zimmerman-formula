# Note, 2026-12-02: the two loose ends DR4HC1 raised (no label changes)

1. **222 registered pairs with a component in an NSS id file.** Checked per table: all 222 are in `nss_multiplicity`
   (a pair-membership list) and 211 of them also in `optical_pair` (chance alignments with a third source; none lists
   the pair's own two components as an optical pair; 12 rows carry `acceleration_flag`). Both tables are A17's
   diagnostic, uncounted tables (A17 (a), (c); decisions 2026-12-02 and 12-02b leave them uncounted). No counted table
   holds a component of a registered pair, and no registered pair has an own-pair entry in `nss_resolved_pair` or
   `nss_resolved_pair_supp`. So cut 12 acted as registered.
2. **NSS-off rung vs registered catalogue: 560 rung-only and 67 registered-only pairs** (not 493 / 0). Cut 12 accounts
   for the excess of rung pairs; the 67 registered pairs absent from the rung are the stage-G Monte Carlo of the
   vtilde-error cut (Banik eq. 10), whose draws follow pair order: the rung enters stage G with a different pair list,
   so marginal pairs flip. The seed sweep shows the same size of effect (60-90 one-way flips per reseed against k = 0,
   `G10_seed_sweep.out`), which is what sigma_build measures. The label used the seed-mean NSS-off entry (K = 50), so it
   does not depend on one realisation of these flips.

kappa = 1/2 FITTED. Footings never pooled.
