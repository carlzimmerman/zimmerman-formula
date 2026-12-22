# Blind check: clock stiffness that switches off where the clock is held

Programs: core.py (key, outer solver), t1.py and t1b.py (table), t2.py (health, bound), t4.py, t6.py, t8.py, t9.py (attacks), t5.py and t7.py (push, stability). In t6.py the overfull-halo block failed; t8.py replaces it.
Footings never pooled. Tasks 4 and 5 use theta 0.8, mu 10 per Mpc, canonical, unless said.

## 1. Outside equation and halos
Varying E: div[(1 - H_u/u) grad Xi] = 4 pi G rho_tau - a0 mu eta_S. With v* = J'(u1) = u1^2/(1+u1):
- eta_S = S for u < v*; S (1+u1)(1 - u/u1) for v* < u < u1; 0 above u1.
- Outside (no charge): d(r^2 f)/dr = -mu r^2 eta_S, dS/dr = -mu u, f = u/(1+u) - s(u). f rises with u, so u is continuous at R.
- Far away v* << u << u1, so the plain mu tail returns (corrections go like S^(1/3)).
- Xi = phi + constant is needed inside. Xi = phi exactly, no outside charge, and continuity together over-determine the problem.
  A constant is allowed (a clock running at a slightly different steady rate); it is what leaves R free.

Table (also blind_table.txt), R in kpc:

| case | M | R | u(R) | S(R) | u(1.3R) | u(2R) | u(4R) |
|---|---|---|---|---|---|---|---|
| A 0.8, 10, can | 1e9 | 26.13 | 0.04782 | 0.01034 | 0.02820 | 0.01161 | 0.002429 |
| A | 1e10 | 39.54 | 0.1025 | 0.03092 | 0.06003 | 0.02388 | 0.004194 |
| A | 1e11 | 59.96 | 0.2253 | 0.09129 | 0.1292 | 0.04740 | 0.006013 |
| B 0.5, 6.3, alt | 1e9 | 28.76 | 0.03936 | 0.006149 | 0.02312 | 0.009602 | 0.002176 |
| B | 1e10 | 43.33 | 0.08437 | 0.01855 | 0.04912 | 0.01994 | 0.004081 |
| B | 1e11 | 65.54 | 0.1843 | 0.05515 | 0.1050 | 0.04042 | 0.006776 |

Checks: start radius 18, 25, 35 over mu: change below 6e-9. Tolerance 1e-8 against 1e-10: 5e-7. A separate fixed-step integration outward (two cases) agrees to about 2e-9 at 4R.
Subtlety: for A 1e11 the point u(R) = u1 breaks the "everywhere inside" rule by 6e-5 near 59.4 kpc. Strict R is 59.961 against 59.965, the same to 4 digits. It gets much worse for bigger M or mu (section 4).

## 2. Health
Action (my reconstruction): -|grad phi|^2/(8 pi G) - rho_b phi + (a0^2/4 pi G)[u^2/2 - H], with Xi = phi + chi_t + |grad chi|^2/2.
It reproduces the given clock equation, Poisson's equation, the galaxy law and charge conservation.
For short waves let K = (1-H_uu) cos^2 + (1-H_u/u) sin^2 (angle to the pull). Eliminating phi:
L2 = (k^2/8 pi G) [K/(1-K)] chi_t^2 - (1/2) rho_tau k^2 chi^2, so omega^2 = 4 pi G rho_tau (1-K)/K.
Conditions, the same in falling and held regions: 0 < H_uu < 1, 0 < H_u/u < 1, rho_tau >= 0.
This H meets the H conditions for all 0 < theta < 1 (derived, and scanned over S from 1e-4 to 30).
- theta = 1: marginal. K = 0 below v* at small u, and K along the pull = 1 between v* and u1 (infinite kinetic term).
- theta > 1: fails both ways. theta < 0: fails, and cannot give S^2/2.
- rho_tau >= 0 is a condition on the solution, not on H. Negative charge gives slow growth at a Jeans-like rate, not a short-wave runaway.
Terms in eta_SS and eta_uS are of lower order; I only sampled eta_SS (positive where sampled, 0.75 to 3.5). H_uu jumps at v* and u1.

## 3. Is theta -> 1 the best?
Yes, under assumptions. Let s = -eta_u, zero above u1. H_u <= u gives s <= u/(1+u). H_uu >= 0 means s + J' never falls and cannot jump down at u1, so s(v) <= J'(u1) - J'(v).
Integrating, S^2/2 = eta(0,S) <= F(u1), F being the theta = 1 integral. F rises with u1, so u1 >= F^-1(S^2/2), about (3/4)^(1/3) S^(2/3) at small S.
theta -> 1 approaches this limit and never reaches it healthily. A linear-programme check gives the same maximum for four values of u1 (to 2e-5 or better).
Assumptions: a local function of u and S only; H_u exactly J' above u1 for every S; eta zero there; health at each S for all u from 0 to u1 and all directions; eta(0,S) = S^2/2. Nothing about eta_S is needed.
The proof bounds u1 at given S, NOT the halo size R, which also depends on eta_S and the outside solution. In this family R(1e10) = 23.95, 33.33, 39.54, 42.09, 42.87 kpc for theta 0.2, 0.5, 0.8, 0.95, 0.999: little left to gain.
Escapes: a key that saturates with depth; a small leftover stiffness where held; a different law above u1; a key on other things (charge density, clock expansion, time, second derivatives of Xi, non-local depth). Each needs its own health check.

## 4. Attacks, most deadly first
1. EARLY UNIVERSE. In a one-line linear estimate the clustering drive is cut by mu^2/(mu^2+k^2), k physical (K near 1 at tiny fields). With constant mu = 10 per Mpc half the drive is lost at comoving k = 0.009 per Mpc at z = 1100 and 2.5 per Mpc at z = 3. At z = 1100, k = 0.2 comoving keeps 0.2 per cent.
   So mu must be at least hundreds per Mpc early, and the key does not help: linear waves have u far below u1. Raising mu shrinks halos (strict R, 1e10): mu 10: 39.5 kpc; 40: 15.4; 100: 8.7; 240: 4.2 (r_M = 3.9). For 1e11 at mu 240 my scan found no halo. mu must fall steeply before galaxies form, by a rule this setting does not supply.
2. THE LAW STOPS AT R. Beyond R the pull is Newton's with fixed mass. Circular speed for 1e11: 198 km/s at 60 kpc, 153 at 100, 88 at 300, 48 at 1000 (law: 188 flat). For 1e10: 108 at R, 39 at 300 kpc. From memory, not checked here, weak lensing of lone galaxies follows the flat law to several hundred kpc.
3. DEPTH OF A BIGGER NEIGHBOUR. S adds up and u1 rises. Outside a 1e11 host at 1.3R (78 kpc) S = 0.060, u1 = 0.166: a 1e8 satellite keeps the law to 2.5 kpc (alone 17.3), 1e9 to 7.9 (alone 26.1). At 2R: 4.3 and 13.7 kpc.
   If the clock's depth is 3 sigma^2: group at 300 km/s, S 0.93, u1 1.8, law radius of a 1e10 galaxy 3.6 kpc; cluster at 1000 km/s, S 10, u1 72, 0.5 kpc. (Host pull neglected; it helps where the host still holds the clock.)
   Big bodies fail by themselves: strict R = 78 kpc for 1e12 and 94 kpc for 1e13. The second is inside r_M = 122 kpc, so such a group never reaches the weak-pull regime.
4. NOTHING SETS THE CHARGE. A continuous family of smaller R also solves the problem (the steady rate offset adjusts), so the law's reach is a free number per galaxy. Overfull halos exist too: at 1.05 R the charge is still positive and the law is kept only to 38.2 kpc; at 1.3 R the charge would have to be negative; none found at 2R.
5. THE PUSH ON NEIGHBOURS IS STRONGER, not weaker. Clock field with the key over constant mu everywhere, same charge distribution: at 2R 1.12, 1.25, 1.52 and at 4R 1.18, 1.35, 1.66 for 1e9, 1e10, 1e11.
6. CENTRES. Spherical exponential models: law lost inside 0.1 kpc (3e8), 0.2 (1e9), 1.0 (1e10, scale 3.2 kpc, low surface brightness), 0.3 (5e10). In the third the speed is 0.63 of the law at 0.8 kpc. Real but small; worse for flatter cores, larger mu or added depth (item 3).
7. NULL POINTS. Two 1e10 galaxies, null point 20 kpc from each: the unheld patch reaches about 2 kpc along the axis and 4 kpc across; at 40 kpc from each, about 16 and 32 kpc. Rough: Newton pulls added, u1 = 0.13 assumed.
8. EDGE STABILITY: this attack failed. Charge just outside is pulled back in (0.0006 a0 at 1.3R, 0.0017 a0 at 2R). Linear modes l = 0, 1, 2, 3, 5 with baryons held fixed all oscillate, for A 1e9, 1e10, 1e11 and B 1e10. They are slow: the slowest l = 1 has 1/omega = 1.24 Gyr at 1e10, so halos may not have settled.

## 5. A weak l = 1 clock push (theta 0.8, mu 10, 1e10, canonical)
Normalised to the gradient the same far push would give at the centre with constant mu and no galaxy. The answer depends on the set-up:
- (i) Only Xi and its flux continuous at R, phi outside ignored: 1.95 at the centre. Strengthened.
- (ii) Full static problem with the baryons PINNED: -14.2 at the centre, -10.7 at R-. Strengthened and reversed: the halo charge moves up the push and its gravity drags the disc. Two programs agree (-14.26, -14.24). Needs over a Gyr to set up.
- (iii) Galaxy falling freely, steady state: the whole galaxy accelerates at 1.33 times the push, but in its own frame the l = 1 pull on the disc is zero while the law holds (any uniform part would move the centre). An offset between baryons and halo remains.
Matching at R for (ii) and (iii): Xi continuous; phi continuous; the edge may move, so the jumps in the phi gradient and in the Xi flux are equal (moved edge charge); phi outside is a pure dipole; same law inside. (ii) is regular at the centre.
Plainly: the galaxy's surroundings strengthen the push; they do not screen it. What spares the disc in (iii) is free fall, not weakening, and only once settled.
The linear treatment fails far out, where the push exceeds the galaxy's own clock field.

## Not checked or unsure
No comparison with data. No time-dependent runs, so the unsettled stage between (i), (ii) and (iii) is open. No flattened discs, no relativistic terms, no stability run with free baryons. Linear growth is a one-line estimate. Depth in groups and clusters is assumed, not solved. Attacks run on canonical only except where said.
