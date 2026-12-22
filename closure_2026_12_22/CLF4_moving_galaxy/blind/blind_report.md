# Blind check: growing push on a galaxy with held clock charge

Programs: `cheb.py` (main), `fv.py` (second method), `attack.py`, `strip.py`. Outputs: `table.txt`, `fv.txt`, `attack.txt`.
Units inside: length R_d, acceleration a0. x = |grad Xi|/a0. c_r = 1/(1+x)^2 (radial), c_t = 1/(1+x) (tangential).

## 0. An ambiguity that changes the answer completely
"-dphi/dz at (R, z=0)", first order, has two readings.
- At a point fixed in space. The stars have moved by a_s T^2, so this contains the galaxy's own pull (phi0'/R) a_s T^2.
  It grows as T^2 (S1, T = 1 Gyr: +225 at 0.5 R_d, +1.31 at 12 R_d) and has no T -> infinity limit.
- At a ring that rides with the stars. **Used in all tables.** P_ring = P_fixed - (phi0'/R)(a_s/p) T^2.
"Mean over the stars" was likewise taken over the displaced stars.
Smaller points: S1 with R_d = 3.860 kpc gives G M_b/(a0 R_d^2) = 0.99967, not 1 (R_d was used).
In S2 stars beyond R_edge (1.43% of them) exist and are kept in the average.
P(R) at R > R_edge (S2, 8 and 12 R_d) is a ring in the vacuum outside the held charge.

## 1. Equations solved
Background: x^2/(1+x) = [G M_b(r) - mu^2 int Xi r^2 dr]/(a0 r^2) for r < R_edge; vacuum clock equation outside; Xi matched by shooting.
Frame of the stars: U = u + xi_s phi0' + a_s r, Y = X + xi_s Xi0', psi = Y - U, s = 1/T.
 lap_1 U = -(4 pi G/s^2) div(rho_tau grad psi);  div(c-tensor grad Y) - mu^2 Y = the same right side.
U, Y, U' + w psi', c_r Y' + w psi' continuous at R_edge (w = 4 pi G rho_tau/s^2; this contains the surface layer).
Far: U -> (a_s - g) r, Y -> -p i(r). Stars: int rho_b (r^2 U)' dr = 0 fixes a_s. P = -U/(R p).
The surface layer is consistent to first order: the background restoring slope outside R_edge, 4 pi G rho(1/c_r - 1), exactly cancels the jump of the perturbed force across the layer.

| set | R_d kpc | R_edge/R_d | held charge / M_b | far clock tail Q / held charge | pull at edge / a0 |
|---|---|---|---|---|---|
| S1 | 3.8600 | 13.6528 | 13.1641 | 1 | 0.0760 |
| S2 | 12.2044 | 6.2278 | 12.7897 | 1.000346 | 0.1066 |
| S3 | 2.0269 | 26.0004 | 14.5197 | 1 | 0.0689 |

## 2 and 3. P(R), ring riding with the stars, p = g
| set | T (Gyr) | 0.5 | 1 | 2 | 3 | 5 | 8 | 12 | a_stars/g |
|---|---|---|---|---|---|---|---|---|---|
| S1 | 0.25 | -0.1087 | -0.0875 | -0.0483 | 0.0064 | 0.1524 | 0.3297 | 0.4413 | 0.43502 |
| S1 | 0.50 | -0.0606 | -0.0494 | -0.0301 | -0.0030 | 0.0866 | 0.2618 | 0.4356 | 0.28450 |
| S1 | 1.00 | -0.0271 | -0.0222 | -0.0141 | -0.0027 | 0.0374 | 0.1394 | 0.2971 | 0.17786 |
| S1 | 2.00 | -0.0097 | -0.0079 | -0.0051 | -0.0012 | 0.0130 | 0.0525 | 0.1301 | 0.11203 |
| S1 | inf | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.07060 |
| S1 | static | 0.3541 | 0.1509 | -0.0124 | -0.0874 | -0.1570 | -0.1965 | -0.2163 | 1.00000 |
| S2 | 0.25 | -0.3348 | -0.2138 | -0.0398 | 0.0935 | 0.2440 | 0.3600 | 0.4044 | 0.57688 |
| S2 | 0.50 | -0.2534 | -0.1772 | -0.0629 | 0.0520 | 0.2445 | 0.4862 | 0.5898 | 0.36657 |
| S2 | 1.00 | -0.1365 | -0.0998 | -0.0470 | 0.0110 | 0.1416 | 0.5187 | 0.7106 | 0.20858 |
| S2 | 2.00 | -0.0604 | -0.0457 | -0.0263 | -0.0056 | 0.0463 | 0.5030 | 0.7687 | 0.11939 |
| S2 | inf | -0.0191 | -0.0157 | -0.0132 | -0.0120 | -0.0108 | 0.4852 | 0.7967 | 0.07220 |
| S2 | static | 0.4195 | 0.1710 | -0.0185 | -0.1043 | -0.1938 | -0.1070 | -0.0286 | 0.99558 |
| S3 | 0.25 | -0.0202 | -0.0198 | -0.0161 | -0.0063 | 0.0380 | 0.1528 | 0.3032 | 0.38612 |
| S3 | 0.50 | -0.0099 | -0.0096 | -0.0079 | -0.0034 | 0.0174 | 0.0811 | 0.2011 | 0.25667 |
| S3 | 1.00 | -0.0041 | -0.0040 | -0.0033 | -0.0015 | 0.0071 | 0.0347 | 0.0956 | 0.16206 |
| S3 | 2.00 | -0.0014 | -0.0014 | -0.0011 | -0.0005 | 0.0025 | 0.0121 | 0.0345 | 0.10237 |
| S3 | inf | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.06443 |
| S3 | static | 0.2753 | 0.1281 | -0.0025 | -0.0685 | -0.1352 | -0.1775 | -0.2011 | 1.00000 |

(static row: a_stars/g is the mean pull on the pinned stars, which is what was subtracted)
Static momentum check: charge feels no net force, so M_b F = (M_b + M_tau) g - Q p. mu = 0 gives F = g exactly; S2 gives 1 - 0.00442 = 0.99558. Both met to 1e-7 or better. The "exactly g" check in the task holds only for mu = 0.

Convergence: (a) N = 14 points x 3 panels per e-fold, r0 = 1e-6 against N = 9 x 2, r0 = 1e-4: all printed digits agree (one a/g moves 1e-5).
(b) total momentum (M_b + M_tau) a_s + int rho_tau s^2 eta_z = (M_b + M_tau) g - Q p, not imposed: residual below 4e-8 of a total of about 15.
(c) finite volumes, inertial frame, (phi, Xi) unknowns, n = 4000/8000 + Richardson, 9 cases: S1 and S2 within 1e-4 to 2e-4;
S3 within 3e-4 at 1 Gyr and 7e-4 at 2 Gyr. The inertial frame subtracts numbers of order 1e3 there, so the star-frame values are the ones to keep.

## 4. Fall of the galaxy as a whole (slow push)
Sum of forces: int rho_b(-grad phi) + int rho_tau(grad Xi - grad phi). Poisson's own stress has no net self-force: (M_b+M_tau) g.
Clock: 4 pi G rho_tau grad Xi = [div(c grad Xi) - mu^2 Xi] grad Xi = div of a stress tensor, because c grad Xi = dF/d(grad Xi).
Its surface integral far away, where the clock equation is linear, only keeps the cross term of tail and push: -Q p, with Xi0 -> -G Q exp(-mu r)/r.
 **A = g - p Q/(M_b + M_tau)**; mu = 0: Q = M_tau exactly (flux); p = g: **A = g M_b/(M_b + M_tau)**.
Computed: 0.07060, 0.07220, 0.06443, equal to the formula. With T finite, A is the mass-weighted mean and the stars fall faster (table).
- mu = 0 is not needed for the form, only for Q = M_tau. With mu, Q - M_tau is +0.035% in S2.
- A push uniform over the galaxy is needed only for "one g, one p". In general A = [int rho g_loc - int rho_tau p_loc]/M, so tides enter at (R/D)^2.
  What is needed: a shell round the galaxy where its own field is weak and the push is both uniform and << a0.
- Inside the held region of a bigger galaxy: grad Xi = grad phi exactly, so p = g locally by construction, no far-field assumption.
  If the small galaxy drags a charge excess M_ex, A = g M_b/(M_b + M_ex); M_ex is no longer its isolated halo but is cut where its pull drops
  to the host's x_h. For small x_h, taking the linear anisotropic law, (M_b+M_ex)/M_b = 0.785/x_h, so A is about 1.27 x_h g (estimate; the
  1/r^3 tail makes M_ex shape-dependent). If the host's charge re-forms the halo round the stars instead (static answer), A = g. Nothing in
  the statement decides between them except time against the local charge period.

## 5. Slow limit and sign
**P = 0 exactly for r < R_edge if all stars lie inside R_edge.** Proof: T -> infinity forces psi -> 0 with w psi finite, so Y = U inside and
 (1/r^2)[r^2 (1-c_r) U']' - 2(1-c_t) U/r^2 + mu^2 U = 0. The regular solution f keeps one sign and rises if 2(1-c_t) > mu^2 r^2
 (smallest ratio 2.7 in S2; always for mu = 0). Then int rho_b (r^2 f)' dr > 0, but the stars' mean must vanish, so the amplitude is 0.
 The whole response is a dipole layer on R_edge, like a conductor.
What is left: only from stars beyond R_edge (they sit in a non-zero field). S1 and S3 below 5e-5 (star fraction outside 1.7e-5 and 1e-10), S2 -0.019 to -0.011 inside, i.e. about the outside star fraction 0.0143.
Outside R_edge P does not vanish: P = (1 - A/g)(1 - R_edge^3/R^3).
Approach: P = P_inf + K/T^2, K in Gyr^2 (0.5 ... 12 R_d): S1 -0.047 -0.039 -0.025 -0.006 +0.064 +0.264 +0.704; S3 -0.0070 ... +0.171.
So slow is not static: the static case needs an outside force holding the stars.
Sign: growing, P < 0 inside about 3 R_d and P > 0 outside; the outer disc leads toward the neighbour and the centre lags. Static: the opposite, P > 0 inside about 2 R_d and P < 0 outside (S2 crossover at T <= 1 Gyr lies between 2 and 3 R_d).
A sign change somewhere is forced, because the stars' weighted mean of the push is zero.

## 6. Attack
1. **Time dependence.** The response depends on s^2. Growth has s^2 > 0, a slow oscillation or rotation s^2 = -Omega^2: P -> -K Omega^2, the
   REVERSED sign, i.e. the static one. Charge also has its own period 2 pi/sqrt(4 pi G rho_tau (2x + x^2)): S1 0.11 Gyr at 0.5 R_d, 1.6 at 5, 6.3 at 12, 7.7 at the edge;
   S2 0.40 to 5.7; S3 0.04 to 7.7. Any orbital period in that range hits a resonant shell. With growth 0.3 Omega, |P| at 5, 8, 12 R_d in S1 is 0.46, 0.58, 0.62 at 1 Gyr period and
   0.09, 0.46, 0.79 at 4 Gyr. The values with weaker growth depend on the damping, so an undamped number does not exist.
   The exponential picture is the one choice that avoids every resonance.
2. **p = g.** For a neighbour built from the same theory, p/g at mu = 0 is its charge share, 0.93. The fall is then g(1 - 0.93^2) = 0.136 g, not 0.071 g: a factor 1.9 from a 7% change.
   With mu = 3.5/Mpc p/g is 0.44 at 0.5 Mpc, 0.13 at 1 Mpc, 0.007 at 2 Mpc (S2 twin), so the fall is 0.59, 0.88, 0.99 g. P (dphi/p) does not depend on g at all (free fall removes it), so the bend per unit g scales by p/g.
3. **Linearity and crossing streams.** The slow limit leaves a finite edge displacement: 20, 16, 22 kpc for p = 0.01 a0. Streams cross (|grad displacement| = 1) at p/a0 = 0.013, 0.017, 0.010 (slow) and 0.021, 0.024, 0.017 (T = 1 Gyr).
   The pull that holds edge charge is at most 0.0014, 0.0043, 0.0012 a0 just outside R_edge, so slow stripping starts near g = 0.020, 0.059, 0.018 a0 - far below the galaxy's own pull at the edge (0.07 to 0.11 a0). First order is good only below about 0.01 a0.
4. **Edge.** T = 1 Gyr, 12 R_d: S1 0.30 becomes 0.68 with half the edge; S2 at 5 R_d 0.14 becomes 0.56 (edge then at 3.1 R_d). Fall goes as M_b/(M_b+M_tau): share 7% becomes 14% (S1). Moving the edge out by 1.5 changes P by about 5% (S1). An edge that is smooth, or charge between galaxies, is not covered; both would alter the outer P and the fall.
5. **Rigid stars.** Bend height h/R is about P g/(own pull): for g = 0.01 a0, T = 1 Gyr, S1 0.002 at 5 R_d, 0.010 at 8, 0.034 at 12. Feedback on P is small inside 8 R_d. Rings cannot be left behind there, so rigidity is safe inside and poor only at the outskirts.
6. **Tides.** With the neighbour on the axis the l = 2 tide has no vertical pull in the mid-plane; the bowl-shaped part is l = 3, about 1.5 (R/D)^2 g: 0.013 at 12 R_d of S1 for D = 0.5 Mpc. Off-axis tides tilt, not bowl. The edge sees R_edge/D = 0.1, a 10% error.
7. **Spherical stars.** The model's stars have a 1/r cusp, so P near the centre varies strongly; a thin disc has a different background c and weights. I did not compute a disc; the inner numbers should not be carried over to real discs without that.
8. **Cold charge at rest** has no pressure and no spin. Any random speed or rotation removes the exact Xi - phi = const and the exact zero in item 5.

Most dangerous for the sign: 1. For the fall: 2. For validity at realistic pushes: 3.
