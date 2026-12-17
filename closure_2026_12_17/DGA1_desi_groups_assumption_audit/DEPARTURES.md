# DGA1 — departures and readings

Criteria: `FROZEN_CRITERIA.md`, commit `b5ab3139ad`, never edited. Every reading below was fixed
while writing `dga1.py`, before the first run.

- **D1 (declared in the criteria).** bias_fw comes from one table in (N0, sigma): 20 x 13 nodes,
  400 truncated-Gaussian mocks per node, bilinear in (log N0, log sigma), clipped at the table
  edges. The record drew 50 mocks per group. A group is dropped when the interpolated share of
  mocks left with fewer than 5 members exceeds 0.2 (the record's "more than 10 of 50").
- **D2.** The mock velocities of T4a, T4b and T4c are drawn separately for each footing, because
  the law's dispersion carries a0^(1/4) and the 1000 km/s truncation does not scale. Seeds are the
  same on both footings.
- **D3.** T4c: a group with no real s_q (no satellite tracer) gets no planted shift.
- **D4.** T2a: the covariates are standardised over all kept rows and the fit is then run inside
  each z_c quartile of the kept rows, with the z(zc) term left in.
- **D5.** T3: z(c) enters Model S just before z(s_q); the modal IGRP is taken over the clipped
  survivors; lost rows are counted inside the 500 kpc projected aperture at any redshift.
- **D6.** T7: the noise is a rest-frame velocity, delta z = eps (1 + z) / c, added to quiescent
  tracers before re-centring; aperture membership (sky position) is unchanged.
- **D7.** T0: the record's 9,855 rows also required finite gap, colour and central-dominance
  covariates; Model S here needs only s_q, so a few more rows are expected.
- **D8.** MUTATE runs T4b at z_par = 0.08 only, with the normal run's seed, reads the normal mean
  from `dga1_results.json`, writes `dga1_mut_results.json/.out`, and exits 1 when it bites.
- **D9.** T1: s_ref is Model S on the base (flux-limited) measurement restricted to the groups kept
  in the volume-limited fit, standardised inside that subset.
- **D10.** T4b: each parent also enters once at its own redshift with all its members; N0 for the
  bias table is the number of members passing the magnitude cut.
- **D11.** T8 G1: the five twins of a matched group are its nearest kept, unmatched groups; a twin
  may serve more than one matched group.
