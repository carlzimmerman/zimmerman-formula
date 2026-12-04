# GFC1 Amendment A1: cluster + field mixture membership (POST HOC)

Written 2026-12-04 AFTER the frozen run (`gfc1_results.out`, word NEITHER / NEITHER) was read, and committed alone
before any A1 number. POST HOC: its word is information and never replaces the frozen word. kappa = 1/2 and 5.41
FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Why

The frozen membership (start at the median proper motion of every star in the cone, keep 3 sigma_tot, iterate twice)
does not find the cluster where field stars dominate the cone. The fitted inner dispersion is within 15 % of
Baumgardt's central sigma0 for 7 clusters only (NGC 104, 5139, 6171, 6218, 6254, 6752, 6809); for the other 18 it is
1.7 to 37 times larger (BH 140 86 km/s against 2.3; NGC 6121 39 against 4.7; every bulge cluster 50-98 km/s). Those
numbers are field-star kinematics. The frozen twins had no field stars, so they could not see it. The frozen word
NEITHER therefore measures contamination, not the outer dispersion of any cluster. A1 asks the frozen question again
with a membership that models the field.

## What changes (everything else is as frozen, including words, bins, Q_N, x_i, errors x1.1, floor 0.02, mass term)

1. **Membership by mixture.** For each cluster, every star passing the frozen parallax cut and R >= 0.5 rh_l in either
   bin enters (no proper-motion cut). The likelihood is a two-component mixture fitted jointly to both bins:
   cluster N2(mu_c, (sigma_b^2 + e^2) per component) with fraction f_b, and field N2(mu_f, diag(s_x^2 + e_x^2,
   s_y^2 + e_y^2)) with fraction 1 - f_b; b = inner / outer. Free: mu_c (2), sigma_in, sigma_out, f_in, f_out,
   mu_f (2), s_x, s_y. Start: mu_c at the mode of a 2-D proper-motion histogram of the inner bin (0.2 mas/yr cells),
   sigma at Baumgardt's sigma0, f 0.5; field at the median and 1.48 x MAD of all stars. Q_obs = sigma_out / sigma_in.
2. **Membership check (drop rule, new).** A cluster is dropped as MEMBERSHIP FAILED if its fitted sigma_in is outside
   [0.4, 1.5] x Baumgardt's sigma0 (the inner bin sits at 0.5-1.5 rh_l, where Plummer gives 0.6-0.9 sigma0), or if
   the expected number of cluster members f_b N_b is below 40 in either bin. Baumgardt's sigma0 enters only this
   pass / fail screen, never the slope.
3. **Statistical error.** Bootstrap over stars, B = 100 (not 400; the ten-parameter fit is slower), on ln Q and on
   ln sigma_out; the frozen 10 % drop rule applies to ln sigma_out.
4. **Twins with field stars.** T1 / T2 mocks keep each cluster's real radii and errors, draw cluster members
   (expected numbers f_b N_b) from the Newton profile scaled to the fitted sigma_in (T1: outer times exp(x_i)), and add
   field stars (the rest) from the fitted field component. Marks as frozen (T1 >= 6/10, T2 >= 9/10), per footing.
   M1 as frozen. M2 becomes: the frozen single-Gaussian membership on the same data must change Q by > 1 % in at
   least one cluster (the mixture must bite). K1 as frozen. Any failure: NO WORD.
5. **Evaluability** as frozen (>= 12 clusters, >= 4 below 2 % and >= 4 above 4 % predicted excess, canonical).

## Words

As frozen (REST FOLLOWED / NEWTON FOLLOWED / NEITHER / UNDECIDED / NOT EVALUABLE / NO WORD), labelled
"A1, post hoc". No line says the data confirm, support or rule out a theory.
