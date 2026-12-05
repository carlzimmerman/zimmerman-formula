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
