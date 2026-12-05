# KESC1 DEPARTURES (append-only; each entry committed alone before it is used)

## D1 (2026-12-05): the join at R_J removed; KDR4's RM-v form used at every radius on its grid; K3 restated

**What happened.** The first `--checks` run (`kesc1_checks.out`, before any forecast, escape table or word was computed)
passed K1, K2 and K4 and FAILED K3: at R_J = 40 kpc the inner RM-v in-plane field exceeds the outer spherical law by
3.83 % (canonical) and 3.71 % (alt), against the 2 % tolerance. The cause is the join itself: the RM-v rule feeds the
kernel the disc's in-plane Newtonian field, which at 40 kpc still exceeds the monopole G M_b / r^2, while the outer form
uses the monopole. The grid's baryon total (6.642e10) also differs from the census total (6.6814e10) by 0.6 %.

**Change.** R_J = the Poisson grid's outer R (2894 kpc), i.e. KDR4's own RM-v form (with the corona term of section 0)
is used at every radius of the escape integral (5 to 3000 kpc; r_take is near 800 kpc). The spherical form is no longer
used anywhere in the integral; it stays only as a comparison. Section 0's M_b(s) still sets r_take and M_sat (E1, E2).
For the LMC section, the Milky Way's field at 49.08 kpc is the RM-v in-plane field at that radius (the LMC is off the
plane; the in-plane value is used as the radial field, stated as a limit).

**K3 restated.** The RM-v field and the spherical law (census monopole) agree within 2 % at 100 kpc, both footings; the
ratio at 40, 100, 300 and 800 kpc is printed. If this fails the word is NOT READY.

Nothing else changes: no prior, threshold, scenario or word rule.

## D2 (2026-12-05): information-only prints to name each route's dominant term (no word, threshold or prior changes)

Added after the first full run (`kesc1.out`), because the frozen prints do not say which term dominates and the report
asks for it. Printed beside the frozen numbers, labelled information:
- curve (route 1): sigma(kappa)/kappa with the census prior, (i) with MWB1's 3 % normalisation term removed, (ii) with the
  2 % model floor removed, (iii) with both removed;
- escape (route 3), Xall at 5 %: sigma(kappa)/kappa with only one nuisance free at a time (s, h, t; the others fixed);
- LMC reading K: sigma(kappa)/kappa with the inclination prior at 1 deg and the baryonic-mass prior at 10 % (the other
  priors unchanged).
None of these enters a word. The frozen words stand as printed by the first full run.
