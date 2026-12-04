# GFC2 departures (each made before any GFC2 dispersion, Q, y or slope was computed on data)

Criteria: `FROZEN_CRITERIA.md` (origin 41456a1bfd). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
Before the review, the only runs on data were a smoke test of EM convergence and run time on NGC 3201, 5139 and Ter 5
(no dispersion, fraction, Q or slope printed).

- **D1 (King match; found by K0's tabulation, before data).** For an isotropic, mass-follows-light King (1966) model,
  r_t / R_h rises with W0 from 3.9 (W0 = 1) to a maximum of 13.0 at W0 = 8.01 and then falls (8.6 at W0 = 12), so the
  frozen search over W0 in [1, 12] is two-valued above 8.6 and cannot reach 13-31, while 20 of the 27 catalogue
  r_t / rh_l values lie in 13.6-31.0. The match is made on the rising branch W0 in [1, 8.01]; a target above the
  maximum is clamped at W0 = 8.01 (the nearest King model, flagged), not at W0 = 12 (farther from every target). For
  clamped clusters the mass_i term (r_t / rh_l x 0.8 and x 1.25) is zero whenever both ends stay above the maximum;
  the REML s_int carries that model error instead. Consequence, stated now: the King reference varies little across
  most of the sample, so it can remove only the part of the between-cluster scatter set by clusters below r_t / rh_l
  of about 13.
- **D2 (implementation choices the criteria left open).** CMD kernel estimate made on a 0.025 x 0.10 mag grid with
  Gaussian smoothing of the frozen bandwidths (0.05, 0.20 mag), plus a uniform floor of 1 % of the box density in both
  components (a 30-star core template is otherwise zero between its stars). EM convergence: every parameter changes
  by less than 1e-4 x max(|value|, 0.1). Field parallax fitted by the one-dimensional extreme-deconvolution step,
  field proper motion by the two-dimensional one. T1's bias test reads "|mean b_hat - 1| < 0.5 x the mean sigma_b of
  the ten twins". Mock core stars are labelled cluster with the fitted inner fraction; mock CMD positions are drawn
  from the anchor's clipped core stars (cluster) and from the bin stars by field weight (field).

## From the independent Opus review (criteria and script only; no GFC2 number on real clusters)

The review found no bug that would push b toward 1 or toward 0: on synthetic King clusters plus a field the EM
recovers y with mean +0.007 +- 0.015 (separated field) and +0.011 +- 0.018 (overlapping field); planted y = 0 / 0.10
come back as -0.003 / 0.096; the bootstrap error matches the seed-to-seed scatter; K0, REML (sign of the log det
term), XD steps, King projection, units and catalogue columns were checked. Its gate findings were fixed as follows.

- **D3 (review 5).** The field CMD density at each star now leaves out that star's own kernel contribution
  (leave-one-out); without it, members in sparse CMD regions were pushed toward the field in small outer bins.
- **D4 (review 1, 2, 3, 9).**
  - T4 is run on NGC 104, 5139 and 6752 whenever their mixture was fitted, whether or not a drop screen later removes
    them from the slope (as first coded, a dropped cluster failed T4 and so the whole run).
  - Every mock cluster passes through the frozen screens that need no bootstrap (EM converged, sigma_in in
    [0.4, 1.5] x sigma0, expected members >= 40); a mock that fails is left out of that twin's slope. No bootstrap is
    run on the mocks (time); the twin error is sqrt(stat_real^2 + 0.02^2), leaving out the King model-error term, which
    a mock drawn from the same King model does not carry.
  - Mock field stars are REAL stars with membership probability < 0.1, resampled whole (velocity, errors, parallax,
    colour, G; only the radius is the mock star's), so the EM meets the real, structured field, not its own Gaussian
    (falls back to the fitted Gaussian if fewer than 20 such stars). Mock members get colour and G from a clipped core
    star jittered by the kernel widths (0.05, 0.20 mag), and the real members' share without a colour.
  - The mock scale uses the membership-weighted inner RMS (no division by zero when no inner star has q > 0.5).
- **D5 (review 4).** K0 gates the mass check and the edge value; the concentration c (0.672 / 1.255 / 2.119 at
  W0 = 3 / 6 / 9) is printed against two-digit literature values (0.67 / 1.26 / 2.12, within 0.4 %), not gated to 1 %
  against three-digit references, which this lane does not hold.
- **D6 (review 6, 7, 8, 11; recorded, not changed except as stated).** Parallax errors are inflated x 1.1 like the
  proper-motion errors (GFC1 inflated proper motions only; negligible). pmra_pmdec_corr is not used (diagonal error
  covariance, as GFC1's D6). Bootstrap replicates start from the fitted parameters; their convergence count is now
  recorded per cluster. sigma0 is passed to the EM as an argument (was a global).
- **Not changed (review 10, information).** The cluster CMD template comes from core stars, where crowding favours
  bright stars; faint outer members may get a lower cluster CMD term, which the twins share and cannot see.
