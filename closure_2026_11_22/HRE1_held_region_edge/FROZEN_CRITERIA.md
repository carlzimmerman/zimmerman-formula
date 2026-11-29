# HRE1 FROZEN CRITERIA: does a bounded static held region exist? (2026-11-22, US evening)

Scratch theory lane, untracked; no commit, no push, no download, no edit of an existing file. CPU only, nice -n 19,
< 1 GB, < 1.5 h, deterministic. Written after INVENTORY.md and before any script or number of this lane. Cold dark
energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2,
graded separately, never pooled. kappa = 1/2 FITTED; not theory closed. Adopts nothing. PMX1 is not touched.

Disclosure (not blind). Before freezing I read the RESULT files of MDF1, ACT2, SMF1 (S0b), STP1 (head), DSW1 (head),
CSD1 (head), MBS1 (escape table and requirements), CPF1 (grep lines on A2 and T*), EEK1 (head), the head of SWT1/HE1/
JNC1/BJ1/LFS1, MDF1's mdf1_numbers.py and one RRG1 row (log M_b 8.0). I know MDF1's Pi_W ranges (0.439-0.481 /
0.444-0.483), CPF1's gathering bound (<= 1.727 M_b) and the negative-layer sizes (-7.5 to -21.9 M_b). Before writing,
I worked out by hand the static-slaving argument of E1(c) and the spherical identity of T-S below; the hand estimates
in section 7 come after that and before any script.

## 1. Base and notation

ACT2's L_ACT2 in reading (O), Newtonian order, units K = 4 pi G, with the adopted polarization stiffness kept:

    L = (m/2) h^2 + h div P - W(|P|) - (gamma_L/2)[max(div P, 0)]^2 - |grad Phi|^2/(2K) - rho_b Phi,
    h = -(phi_t + |grad phi|^2/2 + Phi),  m = mu_K^2/K (any mu_K(x, t) >= 0: count-switched, thick, or keyed otherwise),
    W(p) = (a0^2/K) w(K p/a0), w(s) = -s - ln(1 - s);  N = m h + div P;  N_dust := N - div P = m h.

Field equations used: EL_P: -grad h - W'(|P|) P/|P| + gamma_L grad max(div P, 0) = 0; Poisson lap Phi = K(rho_b + N);
clock: d_t N + div(N v) = 0, v = grad phi, D_t v = -grad Phi - grad h.

Definitions.
- STATIC: v = 0 at every point and time (phi = -C t + const, so h = C - Phi).
- STATIONARY SKIN: time-independent single-stream flow, v continuous, v = 0 on the held side of the edge (held charge at
  rest, as the law needs).
- EDGE: a closed surface Sigma with P = 0 on Sigma and P != 0 just inside (held interior on the law).
- A+ (admissibility): N_dust >= 0 everywhere. N_dust < 0 is a negative layer, the escape MBS1 D2 lists as CLOSED
  (CPF1 A2, SWT1 T1). Graded as a separate branch, never as a pass.

Cells: RRG1 rows (closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json, read-only), log M_b 9.4 / 10.45 /
11.5, z 0 / 0.3, k 2 / 3, both footings (12 cells per footing). Units G = a0 = M_b = 1 (K = 4 pi), r_M = sqrt(G M_b/a0),
v_f = (G M_b a0)^(1/4). Law with point-mass baryons: s^2 + s y - y = 0, y = 1/x^2, Q(x) = X_law(x) = s x^2,
N_law(x) = Q'(x)/(4 pi x^2), total field g = y + s, W(x) = w(s)/(4 pi). mu_out = 8.89e6 per Mpc (skin delta = 1/mu_out).

## 2. E1 identity (sympy + Lean)

- E1(a) Gauss: for a ball (and a planar slab) whose boundary has P = 0, Int div P dV = boundary flux = 0. sympy residual 0.
- E1(b) gate force: on the dust side of a thin skin (N constant, gravity neglected over 1/mu_out, as MDF1 KA-SKIN), the
  gate takes G(N) = W(P_X) + N sqrt(2 W/m) + N^2/(2m). Claim: G = (sqrt W(P_X) + N/sqrt(2m))^2, W(p) >= 0 with equality
  iff p = 0, so G >= 0 and G = 0 iff either (P_X = 0 and N = 0) or N = -sqrt(2 m W(P_X)) < 0. sympy residual 0 and Lean.
- E1(c) static slaving: in a STATIC region where gamma_L = 0 or div P < 0, EL_P with h = C - Phi gives
  W'(|P|) P/|P| = grad Phi, i.e. K P = a0 g_vec/(a0 + |g|) (the law's relation to the LOCAL TOTAL field), and mu_K does not
  appear. sympy: residual 0 and d(slaving)/d(mu_K) = 0.
- E1(d) the law at an edge: |P| = 0 iff |g| = 0.
- E1 theorem word: **PROVED** if every residual is 0, the Lean file compiles (exit 0) and the twin fails; else NOT PROVED.

## 3. E2 existence

Theorems (sympy residual 0 + Lean):
- T-S (spherical static, slaving shell): K N_dust r^2 (r^2+M)^2 = M' [(r^2+M)^2 - r^4] - 2 M^2 r and
  K div P r^2 (r^2+M)^2 = M' r^4 + 2 M^2 r, with M(r) the total enclosed mass (G = a0 = 1). Hence div P <= 0 and M > 0
  imply N_dust < 0. An edge needs a shell with div P < 0 (Gauss: r^2 P must fall to 0), where gamma_L is off and
  slaving holds; so a static edge with M > 0 needs N_dust < 0. With M -> 0 at Sigma (the only static way P -> 0), the
  total non-polarization charge inside is -M_b.
- T-X (static exterior): where mu_K > 0 and A+, psi = Phi - C <= 0; F = r^2 mu(g) g is non-decreasing; mu(y) y <= y^2/a0
  gives psi' >= sqrt(a0 F_e)/r, so psi -> +infinity (log); contradiction. No static exterior with mu_K > 0 and A+ extends
  to infinity around M_b > 0.
- T-B (stationary skin): Bernoulli with v(R) = 0 gives v^2/2 = -Int_R^x (g - W'(P)) dx < 0 once P < P_X while g is not
  reduced across the skin (skin net charge >= 0, i.e. A+): no stationary skin.

Numbers per cell (ratios to W(P_X), outward positive; the edge needs a net OUTWARD support of +1):
- F1 edge tension on the skin: -1 (inward, MDF1).
- F2 gravity on the skin dust part (+Q_k column, ACT2 B2): -(Q_k g_R/(4 pi R^2))/W.
- F3 the skin dust's own stress: internal; its pressure at the gate m h_R^2/2 = W (N = 0) is the vehicle that carries the
  tension to the gate; net support 0.
- F4 streams through the skin, coupled as reading (O) couples them (force -N_s grad h over the skin): <= N_s delta g_R/W,
  N_s = 3 C_R_k/(4 pi x_k^3) (reference layout's mean density inside R_k, an upper bound on its local density).
- F4' streams, fully reflected (no such mechanism in reading O; bound only): 2 N_s v_max^2/W, v_max^2 = 2 Int_{x_k}^{x_ta} g dx
  on the law field.
- F5 conversion events: 0 at apocentre (CPF1 (c)); bound N_law(R_k) V v_f/W with V = (8/9) R_k/t (MDF1) and v_sw = v_f.
- F6 negative skin that zeroes the gate (E1(b)): total 4 pi R^2 sqrt(2 W/K) in M_b, compared with Q_k.
- Skin fall time t_ff = sqrt(2 delta/g_R) in years (T-B made concrete).

Numerical shooting (T-X / T-S check): exterior equations from R_k outwards, M' = [-mu^2 psi r^2 + 2M^2 r/(r^2+M)^2]/
[1 - r^4/(r^2+M)^2], psi' = M/r^2, start M = 1 + Q_k, psi(R_k) = -h_R, scanned over h_R in {0} U logspace(-8, 2, 41),
mu r_M in {10, 100, 1000} (scaled down from mu_out, stated); record the largest r where psi <= 0 (A+) still holds, up to
10 R_k. Quarter-wavelength bound for the real mu_out: pi/(2 mu_out) = 0.17 pc.

E2 word per footing:
- **DOES NOT EXIST (rule 5's truncated halo is not a static solution of the action)** if T-S, T-X, T-B hold (sympy 0,
  Lean), the shooting finds A+ violated before 10 R_k for every h_R, mu and cell, and F4 + F5 < 1 in every cell (no
  coupled support reaches the tension even ignoring F2).
- **EXISTS (support named)** if any cell has an A+ static solution to 10 R_k or F4 + F5 >= 1.
- **NO VERDICT** if a known answer it depends on fails.
- Reported in any case: the negative branch (A+ dropped) as EXISTS ONLY WITH NEGATIVE CHARGE, status ALREADY CLOSED
  (MBS1 D2) - never a pass.

## 4. E3 thick transition

- Analytic: E1(c) has no mu_K, so for ANY mu_K(x) profile (thin, thick, keyed on the local fraction of streams crossed
  k times, or anything else) a static region has P on the law of the local total field, and T-S holds unchanged. The
  gamma_L term is off where div P < 0. Word **DOES NOT HELP (STATIC)** if sympy confirms mu_K and gamma_L are absent from
  the slaving relation on the div P < 0 branch; **HELPS (width)** if a static profile with A+ and P -> 0 is found;
  **NO VERDICT** otherwise.
- Key status (text, frozen): the local stream-fraction key is DSW1's C1D class (Eulerian order parameter tilted by stream
  number: CONSTRUCTIBLE BUT UNHEALTHY, critical bubble) and fails DSW1 NG-E location (shared by every stream at x). So:
  CLOSED AS A COUNT KEY (DSW1), graded here only as a diagnostic.
- Diagnostic numbers: fraction of the held charge inside a transition of width l, f_l = 1 - X_law(x_k - l)/X_law(x_k),
  for l = 1/mu_out, 0.01 R_k, 0.1 R_k, 0.5 R_k (charge that is not static if the transition is non-static).

## 5. E4 consequence

- Lean + sympy: in a static region with N_dust = 0 (law-on, mu_K = 0), M' ((r^2+M)^2 - r^4) = 2 M^2 r, so M' > 0 and
  div P > 0: P != 0 outside with div P = 0 is impossible statically; the law-on exterior carries the law's own tail charge.
- Known answer KA2: integrating the static exterior with mu = 0 from x_k to 10 x_k reproduces 1 + X_law(10 x_k) to
  relative 1e-6.
- Gathering: X_law(x_k) and X_law(x_ta) (law-on charge a static exterior must hold) against CPF1 T*'s law-on gathering
  <= 1.727 M_b. Word **DILEMMA STANDS** if X_law(x_k) > 1.727 in every cell (static held region: negative layer [closed]
  or the law's unbounded tail [not gathered]); **ESCAPE** otherwise. The remaining non-static option (edge in free fall,
  gate force unreacted, MDF1) is stated, not graded.

## 6. Lane word, known answers, MUTATE

Lane word (both footings): E2's word, with E4's dilemma attached. If E2 = DOES NOT EXIST: "DOES NOT EXIST: rule 5's
truncated held halo is not a static solution of the action as written (reading O); a static edge needs negative charge
(ALREADY CLOSED, MBS1 D2) or the law's tail (not gathered)". Rule 5 as a bookkeeping rule is not graded here.

Known answers (each must PASS, else words depending on it are NO VERDICT):
- KA1 Pi_W per cell equals MDF1's (mdf1_numbers.json) to 1e-6.
- KA2 as section 5.
- KA3 E1(b) numerically: shoot the dust-side skin ODE (N constant, m = 1e4 in skin units) at N = 0, +0.5 sqrt(2mW),
  -0.5 sqrt(2mW); gate force agrees with the closed form to 1e-8 relative.
- KA4 (MT3 construction) the negative-charge static layer (A+ dropped, law-on zero-mass vacuum outside) has total
  non-polarization charge -M_b (+ interior dust) to 1e-6, by Gauss.

MUTATE (each must bite = flip its word):
- MT1 exterior law-on (P != 0 outside, mu = 0): gate force 0 and the shooting finds A+ to 10 R_k: E2 word must flip to
  EXISTS (law tail).
- MT2 tension sign flipped (slaving with -W, P antiparallel to g): T-S's implication must fail (sympy finds div P < 0
  with N_dust > 0).
- MT3 A+ dropped: the shooting finds a static layer with g -> 0: E2 word must flip to EXISTS ONLY WITH NEGATIVE CHARGE.
- Lean twin HRE1_MUTATE.lean (false versions of the gate-zero and T-S theorems) must fail to compile.

## 7. Hand estimates (before any script)

E1 PROVED 95 %. E2 DOES NOT EXIST 85 % (the risk: a stream coupling bigger than estimated). E3 DOES NOT HELP 85 %.
E4 DILEMMA STANDS 90 %. Lane DOES NOT EXIST 80 %.

Amendments only in AMENDMENTS.md (POST HOC if after any number). This file is never edited after its sha256 is taken.
