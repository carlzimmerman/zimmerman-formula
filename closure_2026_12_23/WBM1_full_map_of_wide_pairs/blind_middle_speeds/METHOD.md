# R1 method, fixed before any real value was computed
1. Real pairs: s = theta/plx1, d = mean(1/plx), u = 4.74047 mu_rel d / sqrt(G M/s), y = G M/s^2/a0. mu_rel is the plain difference of the listed proper motions.
   MAIN: parallax offset taken off; masses from the Banik cubic; pairs with a star outside 0.6<M_G<11.1, or more than 1 mag off the main-sequence ridge (white dwarfs, evolved stars), are dropped.
   Rows: no offset; own mass relation (table from memory after Pecaut & Mamajek / Mann); all pairs in the M_G range; proper motions corrected for the geometric term.
2. Made-up pairs: 60 copies of each real pair. True parallax = weighted mean; Kepler orbit with thermal e, random phase and orientation, weight (s/a)^0.6 (dN/dln a ~ a^-0.6; row: a^0);
   true component masses scattered 5%; proper-motion noise from each star's own covariance; parallax noise redrawn; plus the two geometric terms real pairs carry (same space motion seen from two directions; depth difference of the two stars).
   Cuts applied: finder's speed cut (raw parallax), |d1-d2| cut, RV cut. Each real pair keeps total weight 1 among its passing copies.
3. The boost multiplies the orbital SPEED of each made-up pair by 1+(gamma-1) ye/(ye+y) before noise and cuts (forward model), so gamma is a boost of speed; gamma^2 is the boost of pull.
4. Fit: medians of u in the 8 bins. k(gamma) from the two bins above 0.5 (inverse variance); gamma minimises chi2 of all bins, with k's error in the covariance. Median errors: bootstrap. Error of gamma: bootstrap of pairs, 200 times.
5. Known answers: fake skies of the real size, one copy per pair, gamma put in = 1.00, 1.10, 1.20; 40 skies each.
6. Hidden thirds: share f of the surviving pairs; host = either star, equal odds; log P(days) normal(5.0,2.3), q flat 0.1-1, inner e uniform 0-0.9 (circular below 12 d); a_in below the Mardling-Aarseth stable limit;
   the observed magnitude is the sum of host and third; photocentre slope by straight-line fit over 66 months; removed if it would be seen: RUWE>1.4 from the fit residual,
   resolved > 1.0 arcsec with G3<20.5, or 0.2-1.0 arcsec with dG<2.5 (multi-peak). The fake sky with thirds is then fitted with the plain Newton model.
7. Own pairs from stage_A: G<17, plx/err>40, plx>4, RUWE<1.4, multi-peak<=2, |b|>15, 2-30 kAU, |dplx|<3 sigma and |dd|<8pc, sigma_u<0.12, u<2.2 (own simple speed cut, put in the made-up pairs as well),
   no third star (G<19) co-moving within 60 kAU, not in crowded co-moving places. Chance pairs: partner catalogue shifted by 8 offsets of 1.5-3 deg; subtracted with weight -1/8 in the medians. RV cut as given.
