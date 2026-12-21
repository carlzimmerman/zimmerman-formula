# SHO32 candidates, round 1: requirements written as inequalities

Written before the lane's script. Not blind: SHO15's ranges, the register rows named below and the rough hand estimates marked (h) were known.

## Conventions

- a0 = kappa U. U = c sqrt(G rho). Canonical: rho = dark energy. Alt: rho = critical density. H0 = 67.4, dark share 0.6847.
- H = de Sitter rate of the dark energy alone, H^2 = 8 pi G rho_DE/3. **eps = a0/(c H)** = 0.3455 kappa (canonical), 0.4175 kappa (alt).
- Action: form (A) of QX17, law mu = x/(1+x), p = x(1 - mu). The clock is at rest in the expanding frame unless said otherwise.
- "comoving reading": the vacuum's push H^2 r adds to the law's pull and does not enter mu. "static reading": the clock is at rest with the body, so mu acts on
  pull minus push.
- L* and mu_K are free constants of the action with their own lengths.

## Classes

T = the theory breaks if it fails. O = observation, not a rotation curve and not a fit of a0. E = estimate or preference; failing it breaks nothing.
X = needs a premise outside the adopted action. Flags: M uses a mass, Z uses an epoch.

## The list

| id | requirement | inequality to be tested | class |
|---|---|---|---|
| B1 | no ghost, no gradient instability on de Sitter | clock coefficients only; a0 first enters at third order (KAV1 R3) | T |
| B2 | short waves stable on a static field of any strength | 0 < A(theta) < 2 for all x | T |
| B3 | slow clock mode (beta + lambda = 0) stable where the push matters | omega^2 = 4 pi G rho_ph (2-A)/A >= 0, both readings | T |
| B4 | every mass has a radius where push balances pull, with a static region inside | g_law(r) = H^2 r has a root | T |
| B5 | energy density of a bound system, vacuum included, never negative | V + 2 ln(1+x) - 2x/(1+x) + phantom >= 0 | T |
| B6 | the halo ends inside the horizon | r_t < c/H, that is G M a0 < c^4 | E, M |
| B7 | field energy of one body inside the horizon below the dark energy there | same combination with an order-one factor | E, M |
| B8 | infall of the cold component slower than light | 2 v_f^2 ln(r_t/r) < c^2, v_f^4 = G M a0 | E, M |
| B9 | drift of the cold component slower than light (CFG893, K596) | alpha c_nu kappa sqrt(rho_DE/(4 pi rho_loc)) < 1 | X, Z |
| B10 | the subluminal window of CONE1 | beta > (eta/gamma_L)(a0 L*/c^2)^2 | T for the completed action, needs L* and beta |
| B11 | the law is a classical field somewhere inside the horizon | action of one cell a0^2 L^4/(G c) > hbar for L <= c/H | X (hbar) |
| B12 | the length c^2/a0 is longer than the cut-off length | a0 < c^2/L_uv, L_uv from the Planck length to CUT2's 16 micrometres | X (hbar) |
| B13 | mean field energy does not change the expansion | mean W < f rho_DE c^2, f = 0.03 to 0.1 | O, Z |
| B14 | bodies form before the vacuum takes over, baryons only | sqrt(gN a0) > H^2 r for a region that holds M at the epoch | O, M, Z |
| B15 | growth of structure and lensing of the microwave background | static law on the web: boost^2 below 1 + 3 sigma; action's own linear theory: a0-blind (GRW1) | O, Z |
| B16 | energy in a ball of radius R below c^4 R/2G (area-type bound) | M a0 R/2 < c^4 R/(2G) | E, M |
| B17 | Solar System | screened, with L* free: L* follows a0 | O |
| B18 | ceiling from cluster masses: the law on the baryons may not exceed the measured pull | a0 <= g^2/gN - g at R500 (LCR1, X-COP) | O, M |
| B19 | homogeneous expansion, element formation, microwave background's mean state | a0 absent (KAV1, QX17) | O, Z |
| B20 | a body bounded by its own a0-horizon fits in de Sitter (K007, partly withdrawn) | kappa >= 1.447 | X |

## Expected (h)

- The slow, weak-field part of the theory has the scaling of K515: lengths by s, masses by s^3, a0 by s, times fixed. The push H^2 r scales the same way.
  If so, B2 to B5 cannot see kappa.
- B6, B7, B8, B16 are one condition, G M a0 < c^4, and need a mass.
- B11 and B12 span some 120 powers of ten.
- B14 near 0.003 to 0.03. B13 near 100. B15 with the static law would fall below the measured kappa (SV5: lensing 75 times too strong).
- B18 near 2. It reads a pull in the range where the law acts. It is one-sided and needs no rotation curve, but it is close to a measurement of a0, so it is
  reported on its own line.
