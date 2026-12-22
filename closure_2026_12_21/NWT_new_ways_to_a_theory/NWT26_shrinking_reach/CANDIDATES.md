# NWT26 CANDIDATES (committed alone, before any number of this lane)

Spec: `../FROZEN_CRITERIA_NWT26.md` (2ecd4e20d2). Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. No network.

**Record check.** The combination (law on baryons only, range term with a power n > 2 of K) is named in NWT9R as untried. No lane of the NWT series
has built it. Known before writing: NWT9's and NWT9R's numbers, and NWT9R's scaling estimate (power about 8).

## Equations

Action: NWT9's C2 with the last term changed to -xi K0^2 (K/K0)^n eta^2, K0 = 3 H0, E(z) = H/H0, flat, Om 0.315, h 0.674, a0 constant.

- **Mass of eta.** The clock makes K = 3H(z) inside galaxies too (NWT9 section 6, rescue c). So the static equation is
  lap phi = 4 pi G rho_b + 4.5 xi (H0/c)^2 E^n eta, grad eta = W(|grad phi|/a0) grad phi. NWT9's n = 2 is recovered.
- **Reach R(z).** 1e11 Msun point mass, eta to zero far out, physical distance. R is where W(g)g has fallen to 0.90 of its value without the range
  term. (NWT9 used 0.81 of the source, the deep limit of the same rule. The n = 2 control keeps NWT9's convention, at z = 0.) At z = 0.2 the term is
  taken at E(0.2)^n.
- **Growth.** NWT9's two fluids from a = 1e-3, web field recipe unchanged, with xi E(a)^n carried through every step:
  extra pull on baryons = 1.5 Om(a) f_b B delta_b, B = kp^2 / (kp^2/W_mean + 4.5 xi (H0/c)^2 E^n), kp = k/a.
- **Lambda's own share.** 1.4 per cent (lambda 9.2e-4, SHO30's stored slope), added at z = 2 and today. The result without it is printed beside.
- **Background.** 2 xi K0^2 E^n eta = 16 pi G rho_c exp(-eta). Energy share of the term: (n - 1) 9 xi E^(n-2) eta^2 / 6. Change of the
  expansion rate: that share plus the change of the cold density, Omega_c (1 - exp(-eta)). Largest value over all z >= 0 against 1 per cent.
- **Health.** Second variation of the term, with e = xi E^(n-2):
  -(n(n-1)/2) e eta^2 dK^2 - 2 n e K eta dK deta - e K^2 deta^2. By hand, positive with lambda dK^2 when lambda > (n(n+1)/2) e eta^2. Checked in the
  full wave system (baryons, cold, clock), uniform background values, lambda 9.2e-4, W 0.01 to 300, z from 0 to 1100. Line: no negative kinetic
  direction and nothing growing faster than clumping with the full law, within 1 per cent. The value in wells (a galaxy, a cluster) is printed as a warning, as in NWT9R.

## Scan

n = 4, 6, 8, 10, 12. log10 xi from 0 to 10 in steps of 0.25 (41 values), both footings: 410 pairs. Then the exact edge of each test in xi for each n, by root
finding, so that a narrow window between grid points is not missed. A pair is killed by the first test it fails, in the frozen order; all six
results are printed for every pair.

"FAILS AT" is the first test T such that no pair (grid or edge) passes T together with all tests before it.

**Nearest pair:** among those with R(0.2) >= 1.0 Mpc, the one with the smallest excess on test 2.

## Controls, before any word

1. n = 2: growth 11 / 12 per cent at NWT9's 1 Mpc xi, gas 1.51 / 1.57 at its 0.3 Mpc xi, within 2 per cent of the values.
2. xi = 1e16: every growth ratio 1 to 1e-4.
3. The fast vector integrator against an adaptive solver at three pairs, 1e-4.

MUTATE: the extra pull set to zero in the growth equation; tests 2 and 3 then pass; the word must change; exit 1.
Attack on a pass: web field times 1/3 and 3, start at a = 1/3000, reach for 1e10 and 1e12 Msun, lambda at 1.3e-3. Attack on a fail (one rescue within
the member): the most favourable reading of each line, printed, never used for the word.

Copied code: NWT9's `nwt9.py` (web field, growth recipe, wave system) and NWT9R's `review_check.py` (shooting profile, wave check with the range term).

Hand estimate: at R = 1 Mpc at z = 0.2, xi is at most about 3e4 / E(0.2)^n, some 6e3 to 2e4. Growth today then keeps most of the law since z about 0.5.
Expected FAILS AT growth.
Termination line: NWT26; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
