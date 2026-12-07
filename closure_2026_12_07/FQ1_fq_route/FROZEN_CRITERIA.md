# FQ1 criteria: the f(Q) (symmetric teleparallel) route graded at the next gate (FROZEN; committed alone before any number)

Lane: the owner said "open a lane for f(Q)". FPP2 (origin of `closure_2026_12_07/FPP2_open_cells_O3_O6/RESULT.md`, local
1a95dc4095) left cell O5b, f(Q) in the coincident gauge, as **SURVIVES TO THE NEXT GATE**: Phi = Psi solves every
off-diagonal and nn equation, E00 = -div(f'(Q) grad Phi)/(8 pi G), so the static sector is AQUAL with gamma = 1.
Id check: `ls closure_2026_12_07/` and `git log --all` show no FQ1.

kappa = 1/2 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Law: g^2/(a0 + g) = g_N,
nu(y) = 1/2 + sqrt(1/4 + 1/y), y = g_N/a0, i.e. AQUAL mu(x) = x/(1 + x), x = g/a0. Form B, rule 6 and P9 stay ADOPTED.
Not theory closed. **Adopts nothing.** Gate template: CAN1's items 1-7 (`CAN1_candidate_covariant_action/RESULT.md`),
cut to the five items below.

## 0. Record and literature check (before freezing; no FQ1 number)

- Record: FPP2 O5b (above) is the only f(Q) result. CQ2X1 (`CQ2X1_cassini_efe_quadrupole`) holds the exact-AQUAL Cassini
  Q2 of mu_1 = x/(1+x): 3.114e-26 / 3.480e-26 s^-2 at g_ext = 1.778e-10 vs Hees 2014 line 9.0e-27. MGMI1
  (`MGMI1_mixed_gravity_inertia/RESULT.md`): eta = 0 (pure AQUAL lensing, gamma = 1) is the only member inside the KiDS
  lensing-RAR window; eta = 1 (baryon-only lensing) is +694.2 / +719.1.
- Literature (subagent web check 2026-12-07; marked as read):
  - **Prior art:** D'Ambrosio, Garg, Heisenberg, arXiv:2004.00888 (abstract + body hits), "Non-linear extension of
    non-metricity scalar for MOND": MOND from f(Q) in the coincident gauge; deep MOND needs f(z) ~ z^{3/2} as z -> 0,
    i.e. f'(0) = 0. So FQ1's item 1 is a known construction; FQ1 grades it with the record's own law and gates.
  - Gomes, Beltran Jimenez, Jimenez Cano, Koivisto, arXiv:2311.04201 (abstract + body hits): of the three flat-FRW
    connection branches two are "infinitely strongly coupled", the third has 7 DOF with at least one ghost; f(Q) is
    "infinitely strongly coupled around maximally symmetric backgrounds"; conclusion "nonviability of all the spatially
    flat f(Q) cosmologies". PROVISIONAL (not re-derived).
  - Beltran Jimenez, Heisenberg, Koivisto, Pekar, arXiv:1906.10027 (body hits): tensors massless, GR speed, Planck mass
    rescaled by f_Q. Soudi et al. arXiv:1810.08220 (abstract): same speed and polarisations as GR.
  - DOF counts disputed: 8 (Hu, Katsuragawa, Qiu, arXiv:2204.12826, abstract), upper bound 7 (D'Ambrosio, Heisenberg,
    Zentarra, arXiv:2308.02250, abstract). Heisenberg review arXiv:2309.15958: abstract silent on strong coupling.
  - Bahamonde & Jarv arXiv:2208.01872 (abstract): static spherical connection not fixed uniquely by the coincident gauge.

## Conventions (fixed here)

Coincident gauge, Gamma = 0, Q_{a m n} = d_a g_{mn}, Q = -1/4 Q_{amn}Q^{amn} + 1/2 Q_{amn}Q^{man} + 1/4 Q_a Q^a
- 1/2 Q_a Qtilde^a (FPP2's combination, sign fixed by the GR control). Expected (to be CHECKED, control K0): flat FRW in
Cartesian comoving coordinates, cosmic time, gives Q = +6 H^2/c^2; the static weak field gives Q = -2 |grad Phi|^2/c^4.
Action (c^4/16 pi G) int sqrt(-g) f(Q) + S_m, f = Q is STEGR = GR. l = c^2/a0 per footing; u = l sqrt(|Q|/2).

**The law's f (item 1 construction).** On Q < 0, f'(Q) = mu(u) = u/(1+u), with f -> Q at large |Q|:
f(Q) = -(4/l^2) [u^2/2 - u + ln(1+u)]. Small u: f ~ -(4/3) l (-Q/2)^{3/2} (D'Ambrosio et al.'s z^{3/2}). The law fixes
f only on Q < 0. Two extensions to Q > 0 are graded, never pooled: **E1 (even correction)** f = Q + Ft(|Q|), Ft the Q < 0
correction (f' = (2+u)/(1+u) on Q > 0); **E2 (even f')** f'(Q) = u/(1+u) on both signs.

## Items (one word each, per footing; E1/E2 where they differ)

1. **Static weak limit (asymptotically Minkowski).** (a) sympy: d f/dQ of the explicit f equals u/(1+u) and f/Q -> 1;
   (b) spherical Plummer (M = 1e10 Msun, b = 1 kpc, r 0.1-300 kpc): solve mu(g/a0) g = g_N(r), compare to nu(y) g_N;
   (c) Kuzmin disc (5e10 Msun, h = 3 kpc), off-disc grid: g = nu(|g_N|) g_N must be curl-free and satisfy
   div(mu(|g|/a0) g) = div g_N = 0 (Brada-Milgrom exactness). **PASSES** if max relative residual <= 1e-8 in (b) and
   normalised curl and divergence residuals <= 1e-5 in (c) (finite differences); **FAILS** otherwise.
2. **Solar System + lensing.** The static sector is AQUAL exactly (FPP2), so Cassini Q2 is CQ2X1's mu_1 number. Recompute
   |q_zz| at g_ext = 1.778e-10 with CQ2X1's primary solver (read-only import) and convert to Q2; control: matches CQ2X1's
   0.2642 / 0.2221 within 1e-3. **FAILS (CASSINI)** if Q2 > 9.0e-27. Also check whether f(Q) adds any static term AQUAL
   lacks (FPP2: E00 exactly AQUAL; nn and delta parts solved by Phi = Psi; no further static freedom in this gauge).
   Lensing: gamma = 1 -> MGMI1's eta = 0 row (inside the KiDS window) **HOLDS** (carried). The item word is Cassini's.
3. **Beyond static: DOF and strong coupling.** Compute: the quadratic action around Minkowski = f'(0) x STEGR (Q is
   O(h^2)); for the law's f, f'(0) and f(0). **STRONGLY COUPLED (FAILS)** if f'(0) = 0 exactly (the quadratic action of
   every mode, tensors included, vanishes; the leading action is O(|dh|^3)). Information beside: around the static
   galactic background the tensor kinetic coefficient is f'(Qbar) = mu(x) (printed at x = 0.01, 0.1, 1). FRW: the
   literature words above, PROVISIONAL, not graded here.
4. **GW speed.** sympy, flat FRW coincident gauge, + polarisation h(t, z): expand sqrt(-g) f(Q) to O(h^2) with generic
   f, read c_T^2 = (coefficient of (d_z h)^2 a^2) / (coefficient of (d_t h)^2) up to sign. **PASSES** if c_T = 1
   exactly (sympy zero) and the kinetic coefficient is proportional to f'(Qbar) > 0 for E1 and E2 at today's Q;
   GW170817 line |c_T - 1| <= 7e-16 (on the FRW background; propagation through galaxies not graded).
5. **Cosmology quick read.** (a) Background: Friedmann 6 f' H^2 - f/2 = 8 pi G rho/c^2 (curvature units); print the
   effective Omega_f today, Omega_f = -(6 F' H^2 - F/2)/(3 H^2), F = f - Q, at H0 = 67.4 and 73 km/s/Mpc, E1 and E2;
   check the sqrt term drops out (analytic). (b) **Embedding (graded):** a point mass inside the flat-FRW coincident
   connection. In comoving Cartesian coordinates g_ij = a^2 (1 - 2 Psi) delta_ij, so the scalar the law's switch sees is
   Q_tot = 6 H^2/c^2 - 2 g^2/c^4 (+ terms of relative order H Phi/c^2; check with sympy, control K0). Solve the spherical
   static equation f'(Q_tot) g = g_N at today's H0 = 67.4 km/s/Mpc and read nu_eff = g/g_N at y = 0.01, 0.1, 1.
   **LAW LOST IN COSMOLOGY (FAILS)** if |log10(nu_eff/nu)| > 0.1 dex at y = 0.1 for E1 and E2;
   **LAW KEPT** if <= 0.1 dex for either; information at H0 = 73. Background word (a): **SANE** if |Omega_f| <= 0.1 and
   f' > 0 today, else **NOT SANE**.
   **Not covered:** connections that follow physical (non-comoving) coordinates inside bound systems (a different
   Stueckelberg branch), and the other two FRW connection branches.

**Final word** = the first item that FAILS (order 1-5), with every failing item listed; else SURVIVES ITEMS 1-5.

## Controls
- K0: the full nonlinear Q (sympy) gives +6 H^2 on flat FRW (lapse 1) and -2 |grad Phi|^2 at O(eps^2) for the static
  isotropic weak field with Phi = Psi; f = Q reproduces GR's Friedmann 3 H^2 = 8 pi G rho.
- K1: the solver of item 2 reproduces CQ2X1's q (above); Newton mu = 1 gives |q| <= 1e-6.
- K2: item 4 with f = Q gives c_T = 1 and coefficient a^3/(some constant) as in GR.
- K3: item 5b with H = 0 returns the law (nu_eff = nu within 1e-8).

## MUTATE (must flip words; exit 1 when it bites)
M1: replace mu by x/sqrt(1+x^2) in item 1(b)/(c) -> item 1 FAILS. M2: f = Q + Ft with f'(0) set to 1 (add Q) is not run;
instead M2 sets H = 0 in item 5b -> LAW KEPT (word flips). M3: drop the Q.Qtilde term in K0 -> the FRW value is not 6 H^2.

## By-hand expectations (written before any number)
1 PASSES (spherical algebra is exact; Kuzmin exact by Brada-Milgrom). 2 FAILS at 3.114e-26 / 3.480e-26 (identical to
CQ2X1's mu_1 by construction), lensing HOLDS. 3 STRONGLY COUPLED: f'(0) = 0. 4 PASSES, c_T = 1, Planck mass f'.
5a SANE: the sqrt term drops out of Friedmann; the log term gives Omega_f ~ 2[ln(1+u) - u/(1+u)]/u^2 ~ 0.02 at u ~ 12 (E1
sign; E2 differs). 5b LAW LOST: Q_FRW/Q_static(a0) = 3 (cH0/a0)^2 ~ 150, so f' is pinned at mu(u_FRW ~ 12) ~ 0.92
(E2) or ~ 1.08 (E1) through the whole MOND regime: nu_eff ~ 1.1 vs nu(0.1) = 3.70, ~0.5 dex.
Final word expected: FAILS AT 2 (also 3 and 5b).

Runs: one thread, nice 15. Lean: `decide` on printed scaled numbers vs lines, exit 0; MUTATE file exit 1.
