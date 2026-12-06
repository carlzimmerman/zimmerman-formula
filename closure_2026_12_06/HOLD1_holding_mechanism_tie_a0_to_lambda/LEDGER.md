# HOLD1 LEDGER: every candidate and check, killed ones included

> kappa = 1/2 is FITTED and stays FITTED. 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark
> energy is a gravitating field component, never a particle. Adopts nothing.

Criteria: `FROZEN_CRITERIA.md` (a8c966c522). Scripts in `scripts/` share `hold1_common.py` (constants, footing
densities recovered at kappa = 1/2, check bookkeeping). Each script: `python3 <name>.py` -> `<name>.out` (exit 0);
`python3 <name>.py --mutate` -> `<name>_MUTATE.out` (exit 1).

---

## S: checks of the coordinating session's steps 1 and 2

**Script.** `scripts/verify_s_steps.py` -> `.out` (14 / 14 PASS, exit 0); `--mutate` (c -> 1e3 c in S1's coefficient,
a0 -> 10 a0 in S2) -> `_MUTATE.out` (4 FAIL, exit 1).

**Known answers.** v*(0) = 668.53 / 807.93 km/s against the record's 668.5 / 807.9 (CJ1); H0 = 67.400 km/s/Mpc,
Omega_Lambda = 0.6847 from the two footings' densities at kappa = 1/2.

**S1 (step 1, "kappa needs c").** Over {a0, G, rho, H, L*, 1/mu_K, c, M_b} the dimension matrix has rank 3 (5 groups).
No group containing a0 is free of c, of a length and of a mass (sympy: the exponent of a0 is forced to 0). The
mass-free groups that contain a0 need c or one of the theory's two lengths, and the coefficients they would need are:
a0 / (c sqrt(G rho_DE)) = 0.5; a0 / (c H0) = 0.1429; a0 / (G rho_DE L*) = 3.1e8; a0 / (H0^2 L*) = 2.5e7;
a0 / (G rho_DE / mu_K) = 7.8e12 (canonical). **CHECK: HOLDS.** Step 1 survives, and is slightly sharpened: CFG893
showed c-free balances are S_lambda-covariant; here the theory's other lengths (L* = 25 pc, 1/mu_K at P9) are also
shown unable to carry the vacuum to a0 at O(1); only c can.

**S2 (step 2, "c meets a0 and Lambda only at the horizon").** In the law regime (|g| <= a0) any held or orbital speed
obeys v^2 <= a0 r, so v = c needs r >= c^2 / a0. In units of the horizon: c^2/a0 = 5.7888 c/H_Lambda (canonical),
6.9958 c/H0 (canonical against H0), 5.7888 c/H0 (alt); symbolically c H / a0 = sqrt(8 pi / 3) / kappa, which is
sqrt(32 pi / 3) at kappa = 1/2. Inside the horizon a law-regime system moves at most at v/c = 0.4156 (0.3781); at a
radius r, v^2/c^2 <= (r H / c) / 5.79, about 1e-6 at 100 kpc. **CHECK: HOLDS** (for every kappa < sqrt(8 pi/3) = 2.894,
the a0 = cH decoy being the edge). Step 2 survives in this quantitative form: the scale at which the law and c meet at
O(1), c^2 / a0, lies outside the de Sitter static patch, so no static held state inside the horizon carries c at O(1).

---
