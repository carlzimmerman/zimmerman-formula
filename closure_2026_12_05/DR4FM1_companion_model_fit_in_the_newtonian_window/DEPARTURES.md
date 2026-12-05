# DR4FM1 departures (append-only)

POST HOC (earlier lanes saw these velocities), information only; the registered Gaia DR4 wide-binary label stays UNDECIDED
on both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (before any code commit, any sky and any number of this lane): the error matrix of theta when a direction is unconstrained

Criteria section 7 sets Sigma_theta = 2 H^-1. With flat priors some directions of the nine nuisances can be unconstrained by
the 41 statistics (H singular or not positive definite near a box edge). Then 2 H^-1 does not exist. Rule used: H is
diagonalised in the unit coordinates u (the box mapped to [-1, 1]) and every eigenvalue below 2 is raised to 2, i.e. no
direction is given a standard deviation wider than 1 in u (the half-width of the design box). Where H is well conditioned this
is exactly 2 H^-1. The second implementation (C7) uses the same cap in its own code. Numbers seen: none (no sky, no data
velocity, no statistic exists yet).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D2 (after a two-sky smoke test of the design family, before any calibration sky and any data velocity): the blend term's box

Seen: the 96 statistics and the counts of unresolved pairs (pairs that never pass the cuts and vetoes in 25 redraws) of
design skies k = 0 and 1 (mock only; bbl 0.80 and 0.66): 557 / 1,916 and 147 / 758 unresolved (U / V); the RUWE-share
statistics at theta < 2.5 arcsec put no pair in RUWE bin 2 on sky 0. At bbl >~ 0.5 the blend term alone pushes faint
stars at 1.5-2 arcsec over the RUWE 1.4 veto in every redraw, so such pairs (which exist in the data) cannot be drawn and
are kept with a failing draw; that region of the box carries no usable model and would dominate the emulator's residual
variance. Change: the design box and flat prior of bbl become [0, 0.4] (section 4, row 4; section 6). The two smoke-test
skies are deleted (every design point moves with the box). Nothing else changes. Also (code only, not a criterion): the
orbit-pool cache holds one pool instead of two (resident memory 1.60 GB in the smoke test against the 2 GB limit).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D3 (after the 900 design skies, before any calibration-chain number and any data velocity): design skies with an empty bin

Seen: design sky k = 520 (f = 0.001, bbl = 0.007) has fewer than 10 window pairs in RUWE bin 4 (ruwe_max >= 1.15) in both
halves, so its ruwe3 median and 90th percentile are undefined (NaN); no other design sky has a NaN. With almost no
companions and no blend term the model puts almost no pair above RUWE 1.15 (the data have 3,638). Rule: a design sky with
any undefined statistic is dropped from the emulator, the covariance and the template-response regression, in both
implementations (899 skies). Also seen while checking this: the design skies' unresolved-pair counts (median 688 of 51,000
pairs per sky; correlation with f 0.07, with bbl 0.17). No calibration-chain, REP or data number had been formed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
