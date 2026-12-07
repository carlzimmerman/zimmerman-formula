# SBC1 frozen criteria: a smooth (C-infinity) rational screen in place of form B's Pi^6 blend

These criteria are committed alone, before any SBC1 script or number.

- This is a TEST lane, and it adopts nothing. Form B (RTS1), rule 6 and P9 stay ADOPTED. Changing form B's screen
  would be an owner decision.
- kappa = 1/2 and 5.41 are FITTED.
- Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2.
- Cold dark energy is a gravitating field component, never a particle.
- The candidate came from the outside model Neon. Its claims are graded here, not assumed.

## 0. Record check (done before writing; what is already there and what is new)

Grepped `closure_2026_12_0*`, `covariant_push_*`, `action_search_2026_11_05`, `rebuild_2026_10_22`, STANDING.md for
the rational form, `1 + u^4` / `1 + q^4`, `b^4 + Pi^4`, `a0/(K L*)` and "C-infinity". Found:

- **The adopted stiffness is one-sided.** AC21 (`action_search_2026_11_05/AC21_smooth_3d/FROZEN_CRITERIA.md:36`):
  "f = 0 for q <= 0; f = A q^6/30 on (0, tau]; a polynomial blend on [tau, 1]; f = q^2/2 for q >= 1". RTS1 quotes
  the q^6 piece "for q <= 1/2"; the q <= 0 branch is zero (v3s is the *switched* stiffness).
- **X3 (`rebuild_2026_10_22/X3_switched_stiffness/README.md`, criteria 8aeba82a87), B2-S:** the frozen-coefficient
  principal symbol is c^2 = (s0 + rho_d)(gamma_L/2) F''(s0) in X3's convention F = s^2; "Any convex F with F'' > 0
  somewhere on s < 0 puts c^2 < 0 there, and the Hadamard instability returns." AC20 (`FROZEN_CRITERIA.md:8`)
  restates it: "the only admissible smoothings keep F = 0 for Pi <= 0".
- **AC20 iter_2** already graded a one-sided rational contact form (gamma/2) Pi_+^4/(Pi_+ + a)^2 (1D repair, not 3D);
  **AC21 T1** gives the 3D hypotheses (F a pure power Pi^m near 0, m > d + 2).
- **CAN2** (`closure_2026_12_07/CAN2_pi_ratio_screen/`, running) grades a different Neon screen,
  (K L*^2/2) Pi^2 s(L*|Pi|/|P|). Its SPARC estimator (1c) and c_T design (7) are reused here, credited.
- **Not on the record:** the two-sided rational G below, its c_G, and the scale b = a0/(K L*).

**What is new in SBC1:** the first grading of an *even*, C-infinity, globally convex stiffness in form B; the first
use of b = a0/(K L*); and a check of Neon's claims against X3's soft-side theorem, which they do not mention.

## 1. The candidate, fixed for grading

Inside form B (RTS1 section 2), replace gamma_L F(Pi) by

    G(Pi) = c_G K L*^2 Pi^6 / (b^4 + Pi^4),   Pi = nabla_m P^m - P^m A_m,   L* = 25 pc.

Write G = gamma_L b^2 g(q), q = Pi/b, gamma_L = K L*^2/2, so g(q) = 2 c_G q^6/(1 + q^4).

**c_G, decided by hand now.** RTS1's large-Pi stiffness is gamma_L b^2 q^2/2 = K L*^2 Pi^2/4. G -> c_G K L*^2 Pi^2 at
large Pi. So **c_G = 1/4**, and g(q) = q^6 / (2(1 + q^4)) -> q^2/2. Neon's c_G = 1/2 doubles the stiffness (the
same as L*_eff = sqrt(2) x 25 = 35.36 pc). It is printed as information beside items 5 and 6, never graded.

**Two scale choices, graded separately, never pooled:**
- **b1 = rho_DE** (RTS1's). rho_DE = 4 a0^2/(c^2 G) from a0 = (1/2) c sqrt(G rho_DE).
- **b2 = a0/(K L*)** (Neon's "no extra scale"), in mass-density units a0/(4 pi G L*).

Static weak limit (C6's, `covariant_push_2026_10_22/C6_literal_cassini/README.md`), p = K P, D = div p = K Pi:
h(|p|) p-hat = grad chi, chi = Phi + U_D, lap Phi = K rho + D, h(p) = a0 p/(a0 - p),
U = (L*^2/2) beta^2 g(D/beta), beta = K b, so U_D = (L*^2/2) beta g'(D/beta). (At g = q^2/2, U_D = (L*^2/2) D: C6.)

## 2. Items (in order; the final word names the first failing item)

### Item 1: convexity and the soft side

- **1a (sympy).** G'' = c_G K L*^2 u^4 (30 + 2u^8)/(1 + u^4)^3, u = Pi/b (Neon's formula); G'' > 0 for Pi != 0;
  G(0) = G'(0) = G''(0) = 0; the large-Pi difference g(q) - q^2/2 -> 0 at c_G = 1/4. With X3 B3-S (W strictly
  convex in the vector P), the static leaf functional is convex. **HOLDS** iff all of these; else **DOES NOT**.
- **1b (sympy + numbers): the soft side, X3's test.** c^2(s0) = (s0 + rho_d) gamma_L G''(s0) (X3 B2-S in this lane's
  normalization; G'' replaces gamma_L F''). Evaluate at rho_d = 0, s0 = -b/2, -b, -2b, for b1 and b2, both footings.
  - **HYPERBOLIC ON BOTH SIDES** iff c^2 >= 0 at every s0 < 0 (as for the adopted one-sided blend);
  - **SOFT-SIDE HADAMARD** otherwise: the frozen-coefficient growth rate is sqrt(|c^2|) k, unbounded in k.
  - Printed beside: sqrt(|c^2|) at s0 = -b (m/s); the record's Pi < 0 regions (X3: outer globulars'
    external-field lobes, r ~ 180-1555 pc, carried); X3's qualifier that positive dust rho_d > |s0| cures it locally.
- **1c (information, not the candidate): the one-sided variant G+ = G Theta(Pi).** c^2 >= 0; the order of its first
  discontinuous derivative at Pi = 0; and the expansion of c(w), w = int sqrt(G''/Pi) dPi, near 0: AC21 T1
  hypothesis (i) (c linear in w) **MET** or **NOT MET** (print the first non-linear exponent).

**Item 1 word:** PASSES iff 1a HOLDS and 1b HYPERBOLIC ON BOTH SIDES; **FAILS AT 1** otherwise.

### Item 2: c_T (exact second-order tensor action, CAN2 section 7 design)

sympy at the origin of a static background: spatial metric delta_ij + eps H_ij, TT wave along z, both polarizations
(plus H = diag(gam, -gam, 0); cross H_xy = gam), gam = G0 + G1 z + G2 z^2/2; generic lapse N and generic P_j as
quadratic polynomials in (x, y, z) with symbolic coefficients; generic function G(Pi). Pi is computed as the full 4D
nabla_m P^m - P^m A_m on the static metric with P_0 = 0 (checked equal to the 3D slice divergence, item 4).
- **2a:** in the eps^2 coefficient of N sqrt(gamma) G(Pi), [coef(G1^2) - coef(G0 G2)], coef(G1 G2), coef(G2^2) vanish
  identically, both polarizations.
- **2b:** with P_j -> P_j + delta q_j(z) (q_j quadratic in z), the eps delta coefficient has no monomial with G1 or G2.
- **2c (size):** m^2 = 8K |coef(eps^2 G0^2)| from the new term, evaluated with |P| = |p|/K, gradients |p|/(K r),
  second gradients |p|/(K r^2), each coefficient term taken in absolute value: at the Sun (|p| = G Msun/L*^2,
  D = 2|p|/r, r = 1 AU) and at galaxy nuclei (|p| = a0, D = 2 a0/r, r = 1e-3, 1e-2, ..., 100 pc). |dv| = m^2/(2 k^2)
  at f = 10 Hz.
- **PASSES (c_T = 1 EXACTLY AT THE PRINCIPAL LEVEL)** iff 2a and 2b hold and max |dv| <= 7e-16 (GW170817's upper
  side, CAN1's line) on both footings and both b; **FAILS LOCALLY** otherwise. RTS1's G4 (c_T = c, |dv/c| <=
  5.1e-32) printed beside.

### Item 3: Minkowski / FRW (GDS1)

sympy: G(0) = G'(0) = G''(0) = 0, so on Pi0 = 0 backgrounds G adds no quadratic term and GDS1 / X14's dispersion is
form B's (theta = 0, as for the blend, whose f''(0) = 0 too). **UNCHANGED (PASSES)** iff so. Printed beside, carried
and not a word: form B's rho0 < 0 gradient class (RGR1 C2 A-UV; CAN1 item 4) is **NOT REMOVED**: G adds nothing at
Pi0 = 0. On Pi0 < 0 backgrounds G'' > 0 where form B has 0: that is item 1b.

### Item 4: degrees of freedom

sympy: on a static metric with generic lapse N(x) and spatial metric, nabla_m P^m - P^m A_m with P^0 = 0 equals
(1/sqrt(gamma)) d_i(sqrt(gamma) gamma^{ij} P_j) (no lapse); P carries no time derivative in Pi. **3 DOF (DOF1 LEVEL,
STRUCTURAL)** iff so (P stays auxiliary; the count is DOF1's, an information lane); else **COUNT OPEN**. CAN2's
general-shift identity (its 4a) is cited if it has landed.

### Item 5: Solar System (both b, both footings)

- **5a (Neon's spherical relation, a check, not a word):** radial BVP for the isolated Sun with the exact G:
  unknowns P(r) = r^2 p and w = U_D; dP/dr = r^2 D(w), dw/dr = h(p) - p - GM/r^2, D(w) = beta (g')^{-1}(2 w/(L*^2 beta));
  r from 0.05 AU to 1e4 pc (log mesh); P(inner) = 0, w(outer) = the unscreened law's U_D. **CLAIM HOLDS** iff
  w r/(GM) is within [0.99, 1.01] at 1 AU and 10 AU; else **DOES NOT HOLD**. The radius where w r/(GM) = 1/2 is
  printed.
- **5b planetary anomaly:** p at Mars (1.524 AU) and Saturn (9.537 AU) from 5a's solution against 1.4e-15 / 7.0e-15
  m/s^2 (ARA2 S2). **PASSES** iff both under, both footings.
- **5c Cassini Q2 at g_ext = 1.778e-10 (line 9.0e-27, Hees 2014; pass at a tenth, 0.9e-27, CAN1's margin):**
  - **b1, exact carry.** On C6's solution the total Pi >= Pi_min = 0.0055 / 0.0062 Msun/pc^3 (canonical / alt, X3
    D2) everywhere within 1 kpc. If eps = sup over q >= Pi_min/b1 of max(|g''(q) - 1|, |g'(q)/q - 1|) <= 1e-6, G's
    static problem equals C6's / RTS1's there to relative eps, and Q2 is RTS1's G1 value (C6 24 pc max 1.86e-34 /
    1.58e-34, scaled to 25 pc by C6's L*^-3): **PASSES (CARRIED EXACTLY)**. Otherwise NOT DECIDED.
  - **b2, a local-stiffness bracket (NOT A SOLVE; printed so).** From 5a: q(r) = D/beta2,
    L_eff(r) = L* sqrt(g''(q(r))). r* = the smallest r >= 9.537 AU with L_eff(r) <= r (capped at 100 pc).
    Q2_hi = C6max(24 pc) x (24 pc / r*)^3; if r* < 1.78 r_M (CQ2X1 R5's lower bound on a working screen length)
    then Q2_hi = the unscreened 3.114e-26 / 3.480e-26. Q2_lo = C6max(24 pc) x (24 pc / L_eff(9.537 AU))^3.
    The Galactic background Pi (which only raises q) is left out: conservative.
    **PASSES (BRACKET)** iff Q2_hi <= 0.9e-27 on both footings; **FAILS** iff Q2_lo >= 9.0e-27 on either;
    **NOT DECIDED** otherwise. Neon's ~1.4e-28 printed beside.

**Item 5 word, per b:** PASSES iff 5b and 5c PASS; FAILS AT 5 iff 5b or 5c FAILS; NOT DECIDED otherwise.

### Item 6: SPARC (CAN2 1c's frozen estimator, verbatim except U)

175 galaxies, QX8's loader, Vobs > 0, Upsilon 0.5 / 0.7, rho_* = (Ud SBdisk + Ub SBbul)/(2 z_d),
z_d = 0.196 R_d^0.633 kpc. Per point: nu = 1/2 + sqrt(1/4 + a0/g_N), g = nu g_N, p0 = a0 g/(a0 + g);
D0 = (nu - 1) K rho_* + (d nu/dR) g_N (centred differences in ln R); U_D = (L*^2/2) beta g'(D0/beta);
delta g = (dU_D/dR)/(h'(p0) - 1), h'(p) = a0^2/(a0 - p)^2; Delta = log10(1 + delta g/g).
- Words per b and footing (CAN1's lines): **LAW KEPT** iff max |Delta| <= 0.010 dex; **LAW MOVED** iff some SBdisk
  tercile's median |Delta| >= 0.020 dex; **SMALL SHIFT** otherwise. **Newtonian points**: count with Delta <= -0.3 dex.
- Printed beside: median, p05, p95, tercile medians; the innermost points of CamB and UGC 4305 (Newtonian in CAN1
  family B) with their q = D0/beta (Neon's "u ~ 0.125 at r = 100 pc, screen ~2.4e-4"); RTS1's own one-sided blend
  through the same estimator (information: the record's form B on this estimator).

**Item 6 word, per b:** PASSES iff LAW KEPT or SMALL SHIFT on both footings with zero Newtonian points;
**FAILS AT 6** otherwise.

## 3. Final word, per b

**CANDIDATE PASSES ITEMS 1-6, STILL NEEDING RULES 5/6** iff every item passes (a bracket PASS counts, labelled); else
**FAILS AT <first failing item>**, naming every other failing item. Rules 5/6 are not touched by a screen change.

## 4. Controls (all required; GRADER FAILED otherwise)

- **K1:** at c_G = 1/4, g(q) - q^2/2 -> 0 (sympy limit); at c_G = 1/2 the ratio g/(q^2/2) -> 2.
- **K2:** X3's symbol reproduced: v3's F = s^2 gives c^2 = gamma_L (s0 + rho_d); the eps-smoothed max
  [(s + sqrt(s^2 + eps^2))/2]^2 gives eps gamma_L (5 sqrt 2 - 8)/16 at s0 = -eps, rho_d = 0 (X3 B2-S).
- **K3:** the 5a BVP with RTS1's quadratic stiffness (b1) gives the hedgehog p = G Msun/L*^2 at Mars within 1 % and
  w r/(GM) in [0.99, 1.01] at 1 AU.
- **K4:** the 5a BVP with the stiffness off returns the law's p at 1 kpc within 1e-3 relative.
- **K5:** the item 6 estimator at L* = 0 gives Delta = 0 (<= 1e-12) everywhere; at b1, G and RTS1's blend agree
  within 1e-6 dex at every point where both have q >= 1.
- **KC:** C6's quoted table is L*^-3 within 5 % (24 -> 50 -> 90 pc), the scaling 5c uses.

## 5. MUTATE twin (`--mutate`; exit 1 required, with words flipped)

- M1: c_G = 1/2 -> K1 fails.
- M2: G -> G+ (one-sided) in 1b -> 1b flips to HYPERBOLIC ON BOTH SIDES.
- M3: in item 2, G(Pi) -> G(|D_i P_j|^2) built with the Christoffels (CAN1 family B's kind) -> 2a shows a nonzero
  principal coefficient and item 2 flips to FAILS LOCALLY.

## 6. By-hand expectations (written now, before any number)

- 1a HOLDS (by hand: f'' = u^4 (30 + 2u^8)/(1+u^4)^3 for f = u^6/(1+u^4); Neon's formula is right).
- **1b SOFT-SIDE HADAMARD on both b**: G is even, so G''(s0) > 0 at s0 < 0 and c^2 = s0 gamma_L G'' < 0 at rho_d = 0.
  This is exactly the case X3 ruled out in 2026-10. Expected final word: **FAILS AT 1** for both b.
- 1c: G+ is C^5 at 0 (the sixth derivative jumps), not C-infinity; c(w) = a w + b w^(13/5) + ..., so AC21 T1 (i) NOT
  MET (C^2, not C^3 in w).
- 2 PASSES (Pi's only metric dependence for TT waves is sqrt(gamma) and gamma^ij, both algebraic; mass terms ~1e-40).
- 3 UNCHANGED. 4: 3 DOF.
- 5 b1: q_min ~ 6e4, eps ~ 1e-19, PASSES (CARRIED EXACTLY). b2: beta2 ~ 2.5e7 x rho_DE's, q ~ 2.4 at 10 AU;
  Mars / Saturn at the hedgehog values (~0.16 / ~0.03 of the bounds); r* ~ 1-2 pc; Q2_hi ~ 1e-30; PASSES (BRACKET).
- 6 b1: equal to RTS1's blend on this estimator, LAW KEPT or SMALL SHIFT; b2: q << 1 in galaxies, LAW KEPT; no
  Newtonian points.

## 7. Lean, run, outputs

`SBC1.lean` decides the word logic on the printed numbers as integer instances (c^2 sign at s0 = -b, the item lines,
the final word), exit 0; `SBC1_MUTATE.lean` plants a reversed inequality, exit 1. Run from the repo root:
`OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/SBC1_smooth_convex_screen/sbc1.py [--mutate]`; Lean from
`fable_independent_2026/lean_2026` with `lake env lean`. Outputs `sbc1.out/.json` and `_MUTATE` twins.
