# KYN1 frozen criteria: an acceleration-keyed stiffness K(Q, Y) in v3s (Neon's local acceleration selector)

Written and hashed before any KYN1 script or graded number. Owner: "Yes, swing it". TEST lane: it reopens v3s's K sector
(cold dark energy, a gravitating field component, never a particle). kappa = 1/2 and 5.41 FITTED. Footings canonical
(a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10 m/s^2) are graded separately and never pooled. Rule 6 stays ADOPTED.
Adopts nothing. Neon (an outside model) made the claim; every step is re-derived here, nothing is assumed. Literature not
read in full here is PROVISIONAL; no LCDM parameter value enters a graded line.

## 0. Record check (done before this file)

- `ls closure_2026_12_01` and `git log origin/main --grep=KYN1`: no KYN1 exists.
- v3s action: PAPER68 (qwen_claude_field_theory/papers_2026/PAPER68_screened_khronon_action_2026.tex), eq. (S), beta = 0,
  simple mu, K = mu_K^2 (Q-1)^2; weak-field system and the khronon pair's dispersion eq. (disp):
  omega^2 = 4 pi G rho_tau (M_theta - 1 + L*^2 k^2/2), M_theta in [1+x, (1+x)^2]; lobes N <= 0.048 (globulars), <= 0.013
  (satellites) e-folds, graded there as benign.
- KR1 (closure_2026_11_08/KR1_running_k_mass): section 1 static stationary branch Q - 1 = |psi|/c^2 (kinematic); kernel
  mass M^2 = Q^2 K_QQ/2; growth line 630.957 Mpc^-1 on z in [3, 1100] (GL1); GC-T (any convex K(Q): rho_ta at z_c = 2 is
  149.9 rho_K0 = rho_K(z 4.31), capture iff M > 2 pi / r_ta = 26.85 Mpc^-1; forest line 53 Mpc^-1 already captures).
- KD1: BBN alone needs mu_K >= 8.890e6 / 8.889e6 Mpc^-1 (quadratic K, B1b X <= 0.067).
- NEON07 (closure A): the record's true UV/ghost line for an algebraic K(Q, |P|) is D (1 - Z_a) > 1, i.e. the
  khronon's own gradient symbol must keep its sign. KYN1 carries the analogous condition for K(Q, Y) (section 2, G-line).
- KiDS: KO2 / RGK1 stacks use g_bar bins e_0 ... e_13 from 1e-15 to below 5e-12 m/s^2 (KO2 FROZEN_CRITERIA).
- SPARC: QX8's loader (`load_sparc`, real_research/data/sparc_data, 175 rotmod files + SPARC_Lelli2016c.mrt), as PD1 and
  HZN2 read it; g_obs = Vobs^2 / R at every point with Vobs > 0.

## 1. Setup as Neon states it (to be verified)

- Replace K(Q) by K(Q, Y), Y = A^2/c^4, with K(1, Y) = K_Q(1, Y) = 0, K >= 0; K(Q, 0) meets the growth floor
  M >= M_bg = 630.957 Mpc^-1 on the background charges of z in [3, 1100] (or the BBN floor mu_K >= 8.89e6 Mpc^-1);
  K drops to a small galactic stiffness (taken as 0, the most favourable reading) for Y >= (g1/c^2)^2.
- Static weak field: L = -(1/4 pi G) J(g) + (c^4/8 pi G) K(1 + Delta, g^2/c^4) - rho_b phi, Delta = |phi|/c^2,
  J(g) = a0^2 [u^2/2 - u + ln(1+u)], u = g/a0. At fixed Delta write k(g) = K(1 + Delta, g^2/c^4), h = (c^4/2) k,
  H = J - h. Flux F = H'(g); radial symbol A_par = H''; transverse A_perp = F/g.
- Floors: Phi_simple(u) = u^3/(1+u) - u^2/2 + u - ln(1+u); Sigma = M_bg |phi| / a0.

## 2. Questions, tests and words (each per footing)

**Q1 convexity bound and saturation (sympy + Lean).** Test: (a) J(0) = 0, J'(g) = g u/(1+u) (KA4: g_N = g^2/(g + a0));
(b) if H is convex on [0, inf), k(g) = 0 for g >= g1 and k >= 0, then h(0) <= g1 J'(g1) - J(g1) = a0^2 Phi_simple(u1)
(supporting line at g1; the step k'(g1-) = 0 is checked, not assumed); (c) k_ext >= 0, k_ext(g1) = k_ext'(g1) = 0,
H linear on [0, g1], k_ext(0) attains the bound. Words: BOUND HOLDS / HOLDS WITH A CORRECTED STEP / FAILS.
Also graded and reported beside Q1 (G-line, stated now from NEON07's ghost line, not yet computed): the khronon's own
symbol is B = A - 1; health needs 1 - A_par > 0 and 1 - A_perp > 0 (section Q3 decides whether A >= 1 gives a pole or an
unbounded growth rate). Whether k_ext obeys the G-line is reported.

**Q2 Part B and per-system floors.** Test: (a) c^4 k0 >= M_bg^2 phi^2 to 0.01 %, from K_QQ >= 2 M_bg^2 / Q^2 on the
window and the FRW identity K_Q(Qbar) = I0 (1+z)^3 (I0 = 4.036973e-8 / 4.035347e-8 Mpc^-2, KR1); the premise that the
system's charge Delta lies above the window's lowest charge q(z = 3) is checked and stated (if it can fail, the word
carries a corrected step). (b) Neon's numbers with |phi| = v_c^2 (a lower bound on |phi| for g falling no faster than
r^-2; it favours Neon): spiral 150 km/s u1 >= 5.11 / 4.27; KiDS early type 250 km/s 13.78 / 11.44; dwarf 50 km/s 0.748 /
0.644; r_max (point mass, |phi| = g r) 1.58 kpc (u >> 1), 579 pc (u = 0.1); BBN floor spiral u1 6.93e4 / 5.73e4,
r_max 0.11 pc. Each number REPRODUCED if within 1 % (2 % for r_max), else CORRECTED with the right value. (c) If Q1's
G-line binds, the healthy floor (convex AND ghost-free) per system is computed and reported as the corrected floor.
Word: NUMBERS REPRODUCED / REPRODUCED, FLOOR CORRECTED / FAILS.

**Q3 dispersion.** Re-derive (sympy) the WKB quadratic system from PAPER68's weak-field equations with K(Q, Y): khronon
density rho_tau = -(1/4 pi G)[div(B grad Xi) + M^2 Xi], continuity with v_tau = -grad sigma, Xi = phi - sigma_dot,
Poisson with self-gravity, stiffness as PAPER68's additive L*^2 k^2/2; eliminate Phi, Xi, sigma. Claim:
omega^2 = 4 pi G rho_tau [(A k^2 - M^2)/((1 - A) k^2 + M^2) + L*^2 k^2/2]. Known answer KA1: M = 0, K_Y = 0 gives
A_par = x(2+x)/(1+x)^2, A_perp = x/(1+x) and PAPER68's M_theta in [1+x, (1+x)^2]. The cross term K_QY at leading WKB order
is stated. The behaviour at 1 - A -> 0 (pole) is derived. Words: DISPERSION AS CLAIMED / CORRECTED / FAILS.

**Q4 folds.** Is A_par < 0 survivable? Per system (spiral 150, dwarf 50, KiDS early type 250 km/s), per footing:
- (a) Fold window: u1 values below Neon's convexity floor that keep the G-line (1 - A > 0 everywhere). If the window is
  empty, every fold-tolerant K for that system has A >= 1 somewhere and the word is FOLD FATAL for it (whatever N is).
- (b) E-folds, line N <= 1 (PAPER68's precedent N <= 0.048 is reported, not used as the line):
  N = sqrt(4 pi G |rho_tau|) x t_life, rho_tau in the shell from the construction's static K density
  s M_bg^2 |phi| / (4 pi G) at mid-drop s = 1/2 (the K_Q source of the static equation), |phi| = v_c^2.
  t_life = 10 Gyr if the static solution occupies the fold band over a finite radial range; if the stable static
  solution jumps across the fold (S-curve), fold states are not occupied and N is graded over one passage, t_dyn =
  r/v_c at r = r_max. Which case applies is derived (spherical static, F = g_N by Gauss). Bracket reported: the
  A-weighted rate sqrt(4 pi G rho_tau |A|/(1+|A|)) at |A| = 0.01.
- (c) S-curve barrier: derive or refute Neon's F(g_a) >= M_bg^2 phi^2 / (2 g1) and "free only if g_N g1 >= M_bg^2 phi^2/2".
- Words per system: FOLD FATAL / FOLD SURVIVABLE (CANDIDATE) / NOT EVALUABLE. Word per footing: FOLD FATAL if the spiral
  or the KiDS early type reads FOLD FATAL (they carry the SPARC and KiDS data); the dwarf is reported.

**Q5 escape 1 (forest-only stiffness, M = 53 Mpc^-1 on z 2-4.6, dropped above z 4.6).** Graded on (i) the growth line
min M over z in [3, 1100] >= 630.957; (ii) BBN: X <= 0.067 at T 0.1 MeV for a quadratic K at the high-z mass, X from KD1's
B1b statistic (stiff excess I0^2 (1+z)^6 / (4 mu^2) over 3 (100/c)^2 omega_r (1+z)^4, omega_r = 2.47e-5 (1 + 0.2271 x
3.046), 1+z = 1e5 eV / (k 2.7255 K)); a pole-type (DBI) high-z K is reported as the BBN escape; (iii) KR1 GC-T capture
at M = 53 > 26.85. Words: FAILS GROWTH / FAILS BBN / FAILS BOTH / PASSES.

**Q6 SPARC / KiDS consequence.** With each galaxy's floor u1 from Sigma at |phi| = Vflat^2 (Vflat = 0 -> max Vobs):
fraction of SPARC points with g_obs < u1 a0 (captured), all points and galaxy-weighted, on (i) Neon's convexity floor
(most favourable) and (ii) the healthy floor if Q2(c) applies; also with the point-local Sigma at |phi| = Vobs(R)^2.
KiDS early types: captured iff the stack's g range (<= 5e-12 m/s^2 in g_bar; g_obs below a0 at those radii) lies below
u1 a0, and radii beyond r_max. Words: SPARC LARGELY CAPTURED (>= 50 % of points) / SPARC LARGELY FREE; KiDS CAPTURED /
FREE.

**Overall per footing.** LOCAL ACCELERATION SELECTOR CLOSED if Q4 reads FOLD FATAL and Q6 reads SPARC LARGELY CAPTURED and
KiDS CAPTURED, with Q5 failing (no escape); OPEN (CANDIDATE) if some construction keeps growth/BBN, is healthy (or fold
survivable) and frees SPARC and KiDS; NOT EVALUABLE if a KA fails or a twin does not bite.

## 3. Known answers (stop and fix on a failure)

- KA1 PAPER68 dispersion limit (above), sympy residual 0.
- KA2 KR1 GC-T numbers: 5.55 x 3^3 = 149.85 rho_K0; 2 pi / 0.234 Mpc = 26.85 Mpc^-1; forest 53 > 26.85.
- KA3 k_ext saturation (Q1 c), sympy residual 0.
- KA4 v3s static law at K = 0: F = J'(g) = g^2/(g + a0) = g_N.
- KA5 BBN statistic: the quadratic-K mu at which X = 0.067 equals KD1's 8.890e6 / 8.889e6 to 1 % (I0 from KR1).

## 4. Twins that must bite (`--mutate`, outputs *_MUTATE.*)

- TW1 Neon's non-variational M(Y): div(mu grad phi) + M(Y)^2 phi = 4 pi G rho_b. Bites if sympy shows it is not an
  Euler-Lagrange equation (its linearisation is not self-adjoint) and its flux lacks the -(c^4/2) k' term, so it reports
  no convexity floor (u1 -> 0) where the variational form needs one.
- TW2 convexity sign flipped (h(0) >= g1 J' - J): bites if it fails on a convex example (k = 0) and in Lean.
- TW3 Part B with M_bg = 1.00 Mpc^-1 (KiDS's ceiling): bites if it frees most SPARC points (captured fraction < 50 %)
  AND fails the forest line (1.00 < 53).
- Lean: KYN1.lean exit 0; KYN1_MUTATE.lean (flipped sign, wrong PAPER68 limit) must fail, exit 1.

## 5. Outputs

`kyn1_sym.py` (sympy: Q1, Q3, KA1, KA3, KA4, TW1, TW2, the G-line, Part B identities) -> kyn1_sym.json/.out;
`kyn1_num.py` (Q2, Q4, Q5, Q6, KA2, KA5, TW3; `--mutate` twins) -> kyn1_num.json/.out and *_MUTATE.*. RESULT.md with every
word per footing, numbers, POST HOC apart, and how it could be wrong. Modest compute (seconds, one thread).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
