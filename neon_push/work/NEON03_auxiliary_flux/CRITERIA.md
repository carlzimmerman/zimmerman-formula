# NEON03 criteria: is OUT1's zero energy flux a property of Eq. A or of a class? (frozen 2026-11-29, before any script or number of this lane)

Written by Claude (Opus 5.5) on an idea proposed by Gemini's model "Neon"; it is not Neon's own work. Cold dark energy is
a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, side by
side, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing. Not blind. Anything decided after a number goes in
`AMENDMENTS.md`, marked POST HOC.

## 0. What I had seen when writing this

`../../01_THEORY.md`; `../README.md`; NEON01's CRITERIA.md and RESULT.md; OUT1's RESULT.md, FROZEN_CRITERIA.md,
out1_derive.py and its .out, out1_numbers.py and the twelve rows of out1_numbers.json (R_k, v_k, T, P_out, V printed);
PAPER70 lines 1-166 (Eq. A, E1-E5, the three stress tensors); MDF1 RESULT.md (grep for the held stress);
`../../02_RULED_OUT.md` section 2.8 and `../../03_THE_OPEN_PUZZLE.md` sections 3.5-3.7. No script of this lane has run.

By hand, before writing, I derived the identity of section 2 (the clock-frame flux is the response of the action to the
shift) and expect the intrinsic class to give zero and the extrinsic-curvature couplings to give a flux supported where
P is. The priors in section 8 rest on that and on the hand estimates quoted there.

## 1. Question and objects

S_k = -n^m h^n_k T_mn, the energy flux (momentum density) of a term's stress tensor in the clock's frame, with
T_mn = -(2/sqrt(-g)) dS/dg^{mn} (PAPER70's sign: G + Lambda g = 2K T). Units c = 1, K = 4 pi G in the derivation.
Is S_k = 0 on shell for every term of a grammar G in which P stays auxiliary, with c_T = c?

**Auxiliary, defined.** In unitary gauge tau = t the term, after dropping total derivatives, contains no time derivative
of P^i (no n.nabla P, no Lie_n P, no new propagating vector). A term linear in the slices' extrinsic curvature K_mn
qualifies: K_mn carries time derivatives of the metric, not of P. (K f is equal to -n.d f plus a divergence, so a time
derivative of P can be moved onto the metric; the P equation stays a constraint on each slice.)

**c_T = c, defined.** The term does not change the tensor speed on the cosmological background, P = 0 and A = 0 (the
falling clock), where GW170817 measures it. Terms that change it there are excluded (below). Whether a term changes
tensor propagation inside a held region, by an amount proportional to its coefficient times P^2, is not graded.

**On shell, defined as in OUT1's L2.** E1 (n.P = 0) and lambda at its on-shell value (the n-component of the P
equation). The spatial P equation and the clock equation are not imposed (L2 held for any P^i, any n.dF', any n.dl).
Section 6 reports, beside the word, what happens on the full P shell (a static law background) and on the clock shell.

**Convention.** The metric is varied at fixed contravariant P^m with P^t = 0 (n_m P^m = -P^t/Q, metric-free). Then
lambda's term contributes nothing to T and S_k does not depend on lambda. PAPER70 varies at fixed covariant P_m; the two
stress tensors differ by -2 E_(m P_n) (E_m the P equation, lambda included), so
S_k(PAPER70) = S_k(contravariant) + (n^m E_m) P_k, and n.E = 0 is exactly lambda on shell. OUT1's L1 (lambda differs
between the projected and unprojected writings of A) therefore does not move S_k: in the contravariant convention the
two writings are one functional.

## 2. The identity to be tested (derived by hand; the lane checks it)

In unitary gauge, varying the shift N^k at fixed lapse N, spatial metric h_ij and P^i gives
dS/dN^k = sqrt(-g) T^t_k = sqrt(h) S_k. So **S_k = (1/sqrt h) dS/dN^k**. The shift change is a boost of the metric
relative to the clock, delta g_mn = -2 n_(m beta_n) with beta spatial; it leaves Q, n_m, P^m and every slice-intrinsic
tensor (h_ij, A_i = d_i ln N, D_i P_j, D_i A_j, R^(3)_ij) unchanged, and changes K_ij = (1/2N)(dh_ij/dt - D_i N_j - D_j N_i).
Hence, for L = L(slice-intrinsic tensors, K_mn) with no derivative of K:

    S_k = D^b Pi_bk,   Pi^ab = dL/dK_ab   (on the shell of section 1),

and S_k = 0 for every term with no K. A K-linear term L = Y^ab K_ab gives S_k = D^b Y_bk; it is zero only if Y is
divergence-free on every slice identically (for example a constant times h_ab, which makes K a total derivative).

## 3. The grammar G (frozen), and what is outside it

**G_I, slice-intrinsic (no K).** I1 f(Q, A^2, P^2, P.A), a generic polynomial (covers P.A, W(K|P|), the dust term and
an alpha A^2 term). I2 f(Q, P^2, Pi), generic (covers gamma_L F(Pi) and Pi couplings). I3 (D_m P_n)(D^m P^n).
I4 (D_m P_n)(D^n P^m). I5 (D_m P^m)^2. I6 R^(3) P^2 (intrinsic curvature; it changes the tensor speed where P != 0,
kept to show the identity's reach). I7 P^m P^n D_m A_n.

**G_K, P coupled to the extrinsic curvature.** K1 K_mn P^m P^n. K2 K Pi. K3 K P^2. K4 K_mn D^m P^n. K5 K_mn P^m A^n.
K6 K P.A. K7 K^2 P^2. K8 K_mn K^mn P^2. (All vanish at P = 0, so c_T = c on the background.)

**G_C, the clock alone (beside the word; P not involved).** C1 K^2 (the khronometric lambda term). C2 Q^2 K (a kinetic
braiding form, f(Q) K). Reported with their flux and support; they do not enter the word.

**Positive control PC (not auxiliary).** V_m V^m with V^m = h^m_b n^a nabla_a P^b. It must show flux.

**Excluded, with the reason.** Any n.nabla P or Lie_n P (not auxiliary; PC is the one used). Four-dimensional curvature
couplings (R_mn P^m P^n, f(P^2) R, f(Q) R): by Gauss-Codazzi they carry Lie_n K or n.d f times K, which after
integration by parts is a time derivative of P or of the lapse. Terms that change c_T at P = 0 (f(Q) K_mn K^mn,
f(Q) R with f' != 0). Terms with derivatives of K (the identity of section 2 assumes L algebraic in K). Non-local terms
and any new field.

## 4. Computations

**Part A (known answer KA1, wrong twin MT2).** OUT1's L2 in a local frame from PAPER70's printed T^P, T^W, T^Q
(transcribed from the .tex, not from out1_derive.py), any F, any d_m F', any d_m l, arbitrary P1-P3. Pass: S_k = 0
symbolically with PAPER70's lambda, and S_k - (n.E) P_k = 0 symbolically (the convention relation of section 1).
**MT2** (`--mutate MT2`): the sign of lambda's gamma n.dF' piece flipped. It must give S_k != 0.

**Part B (full 3+1, no symmetry, exact rational arithmetic).** At a point, fields are quadratic polynomials with random
rational coefficients: N, h_ij, P^i, and the shift N^i. Every 4D quantity is built from the 4D metric covariantly
(Christoffels, n_m = -d_m tau / Q, A = n.nabla n, K_mn = h_m^a nabla_a n_n, D = h h nabla, Riemann). For 3 base draws and
2 shift draws each, a quantity is SHIFT-BLIND if its two values are equal exactly, SHIFT-DEPENDENT if they differ.
Checks: KA-B1 K_ij (4D) equals the ADM form (1/2N)(dh/dt - D_i N_j - D_j N_i) exactly; KA-B2 D_i P_j (4D projected)
equals the 3D covariant derivative, and A_i = d_i ln N, exactly; KA-B3 R^(3) from Gauss (h h Riem + K^2 - K_ab K^ab)
equals R^(3) computed from h_ij alone, exactly. Graded: the scalar density of every term of G_I, G_K, G_C and PC.
A pointwise shift-blind density has dS/dN^k = 0 identically, so S_k = 0.

**Part C (spherical reduction, direct variation).** Coordinates (t, r, theta, phi), fields of (t, r): lapse N, shift
beta = N^r, h_rr = c, h_thth = e (h_phph = e sin^2 theta), P^m = (0, p, 0, 0), tau = t. For each term the density
sqrt(-g) L is built covariantly; Euler-Lagrange expressions E_N, E_beta, E_c are taken on jets and evaluated on explicit
test fields (polynomials in t, r with random rational coefficients) at a point, 50 digits. Then
S_r = E_beta / (sqrt(c) e) (the chain rule of dS/dg_mn: identical to N (T^tt g_tr + T^tr g_rr)),
eps = n n T = -E_N / (sqrt(c) e), and on static fields sigma_rr = T_rr = 2 c^2 E_c / (N sqrt(c) e). Three non-static
configurations (time dependence and shift on) and one static (beta = 0, no t). Covered: E1-E4 (Eq. A's P.A, -W(K|P|)
generic, -gamma F(Pi) generic, the dust term), I1-I5, K1-K8, C1-C2, PC. I6 and I7 (second-order densities) are Part B
only. M = max(|L|, |eps|, 1) at the point.

- ZERO: |S_r| <= 1e-30 M on all three configurations. FLUX: |S_r| >= 1e-6 M on at least one. Otherwise AMBIGUOUS.
- KA2: E1, E2, E3, E4 each ZERO. KA4: eps of E1, E2, E3, E4 equals PAPER70 E5's share (Pi, W, gamma F,
  (mu^2/2K)(Q^2-1)) to 1e-30 M. KA5: for K1-K8, C1, C2, |S_r - D^b Pi_br| <= 1e-30 M (Pi^ab = dL/dK_ab, the 3D divergence
  taken on the slice). KA-T (T-parity, static configuration): every K and C term has |eps| and |sigma_rr| <= 1e-30 M.
- PC must be FLUX on at least two of the three configurations.
- **MT3** (`--mutate MT3`, the constraint off): P^t = q(t, r) != 0 in Part C; at least one of E1, I1, I3 must read FLUX.

**Part D (the record's cells).** OUT1's twelve rows (`closure_2026_11_28/OUT1_outlet_in_the_action/out1_numbers.json`):
R_k, v_k, V, T, F_T, P_out = F_T v_k / 2 = E_need. The static law profile as OUT1 (Plummer baryons of scale 0.3 r_M,
g = [g_N + sqrt(g_N^2 + 4 g_N a0)]/2, held charge Q_ph = g r^2/G - M_b(<r), K|P| = a0 s with s = G Q_ph/(a0 r^2),
Pi = rho_ph = Q_ph'/(4 pi r^2), A = g/c^2, flat slice and N = 1 to O(v^2/c^2) <= 1e-5). KA-D: W(R_k) =
a0^2 w(s)/(4 pi G) reproduces OUT1's T to 1e-9 relative and 4 pi R_k^2 T v_k/2 its P_out to 1e-9. Each FLUX term of
K1-K6 gets a new coefficient, normalised as below, and its law-face energy flux F_E at r = R_k (SI, W/m^2):

| term | Lagrangian (c = 1) | F_E at the law face |
|---|---|---|
| K1 | (l1/K) K_mn (K P^m)(K P^n) | c l1 a0^2 \|r^-2 d_r(r^2 s^2)\| / (4 pi G) |
| K2 | l2 K Pi | c^3 l2 \|d_r rho_ph\| |
| K3 | (l3/K) K (K P)^2 | c l3 a0^2 \|d_r s^2\| / (4 pi G) |
| K4 | l4 K_mn D^m P^n | c^3 l4 \|P'' + 2P'/r - 2P/r^2\|, P = a0 s/(4 pi G) |
| K5 | l5 K_mn P^m A^n | c l5 a0 \|r^-2 d_r(r^2 s g)\| / (4 pi G) |
| K6 | l6 K P.A | c l6 a0 \|d_r(s g)\| / (4 pi G) |

R_E^face = 4 pi R_k^2 F_E / P_out at l = L* (21.7 / 22.9 pc, the record's screening length), and l_need = L* / R_E^face,
in pc and in units of L*. Each l is a NEW CONSTANT (sign free). Also the direction of F_E for l > 0, and F_E / (T V)
(context only). K7, K8, C1, C2 are not sized (K7, K8 vanish where the clock stands, K = 0; C1, C2 are beside the word;
C1's sizing needs a solved moving front with the term in the clock's own equation, which this lane does not do).

## 5. Verdict words (frozen)

- **NO VERDICT** if any of KA1, KA2, KA4, KA5, KA-T, KA-B1, KA-B2, KA-B3, KA-D fails, if MT2 or MT3 does not bite, if PC
  is not FLUX on two configurations, or if any term of G reads AMBIGUOUS.
- else **ZERO FLUX FOR THE GRAMMAR** if every term of G = G_I + G_K is ZERO in Part C (where run) and SHIFT-BLIND in Part B;
- else **FLUX FOUND** (list the terms) if at least one term of G is FLUX in Part C and SHIFT-DEPENDENT in Part B;
- else **NO VERDICT**.

**Outlet reading, beside the word (per FLUX term).** EXIT ZERO if its S_k vanishes identically on any open region where
P = 0 and A = 0 (the falling clock, rule 3), so that no energy crosses a surface just outside the held region; EXIT
NONZERO otherwise. Decided from the closed form verified by KA5. Momentum line: R_p^face = 0 if KA-T passes (a static
face then carries no stress from the term). A FLUX term is an outlet in OUT1's sense only if EXIT NONZERO and
R_E >= 1 and R_p >= 1 in 6/6 cells on both footings; otherwise the reading is **NOT AN OUTLET** for that term.

## 6. Analytic statements reported beside the word (not computed by sympy)

- On the full P shell: on a static background K_ij = 0, so every G_K term drops out of the P equation and the law's
  slaved P is exactly on shell; Part D's law-face flux is then an on-shell value.
- On the clock shell: by the diffeomorphism Noether identity, on the P shell the clock equation is the energy balance
  n.d eps + eps K + D.S + 2 A.S + K^mn sigma_mn = 0. For a static clock it reads D.(N^2 S) = 0; in spherical symmetry
  with a regular centre this forces S^r = 0. So a term with a static law-face flux makes the static held state fail the
  clock equation; the size of that failure is reported as the rearrangement time E_W(<R_k) / (4 pi R_k^2 F_E) at
  l = l_need, with E_W the held field's W integrated over 0.05 r_M to R_k (an order of magnitude, not graded).

## 7. Scope of a zero and of a nonzero

A nonzero in Part C (a spherical reduction with time dependence and shift) is a valid 3+1 counterexample. A zero there
supports the general claim only: the reduction has radial P alone, so D_m P_n is symmetric there and I3 = I4. The general
3+1 claim rests on the identity of section 2 and Part B (pointwise, no symmetry). The word covers G as listed, at the
level of L2's shell; it says nothing about terms with derivatives of K, non-local terms or new fields.

## 8. Priors (before any number)

FLUX FOUND 94 %, ZERO FLUX FOR THE GRAMMAR 3 %, NO VERDICT 3 %. Every G_I term zero 97 %. Every FLUX term of G EXIT ZERO
97 %; NOT AN OUTLET for every term 97 %. Hand estimates of l_need on the law face: K1 about (v_k/8c) x_k R_k, 0.03-3 kpc;
K3 and K6 about (v_k/8c) R_k and (v_k/16c) R_k, 1-100 pc; K2 and K4 about (v_f/c)^2 (v_k/c) R_k / 8, below 1e-3 pc
(70 % that every printed value lands in its range). C1 EXIT NONZERO 90 %; C2 EXIT ZERO 90 %.

## 9. Compute

One process, nice 19, sympy and mpmath, a few minutes at most, under 1 GB. Runs: main, MT2, MT3.
