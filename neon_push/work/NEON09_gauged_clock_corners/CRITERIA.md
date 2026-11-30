No part of this lane adopts or adds a constant to the record's action. The variants it tests carry their own new
constants and functions, named where they appear: V1a the Proca mass m_B; V1b a potential V(B^2); V2 a function
f(Q_B); V3 a function theta(Q_B) (or a constant theta, or a constant k_CFJ); Q2 the coupling alpha_D. q_B and alpha_B
are NEON07 part B's. They are tested, not adopted.

# NEON09 CRITERIA: the open corners of NEON07 part B, the gauged clock (frozen before any script or number)

Written by Claude (Opus) as a follow-up to NEON07 on an opening named in round 3 to Gemini's Neon; not Neon's work.
Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, run side by side, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing. Nothing here will say
the data favour the framework or LCDM.

## 0. The construct and conventions

NEON07 part B (`../NEON07_three_class_closures/CRITERIA.md` section 1, `RESULT.md` section 3, `neon07.py` part B):

    L/sqrt(-g) = -(1/4) F^2 + alpha_B F_mn u^m P^n + P^m a_m - W_bare(K|P|) + (mu^2/2K)(Q_B - 1)^2,
    Q_B = sqrt(-g^mn (d_m tau - q_B B_m)(d_n tau - q_B B_n)),

with u AEK1's independent frame (`closure_2026_11_28/AEK1_aether_kinetic_law_frame/RESULT.md`), a its acceleration,
K = 4 pi G, c = 1 in the derivations, metric signature (-,+,+,+). The clock's charge density (NEON07's N_d) is
rho_c = (mu^2/K)(Q_B - 1) on a background where the clock is at rest in the cosmic frame. D_m tau = d_m tau - q_B B_m.

NEON07 B4: on exact FRW, F = 0 and EL(B_0) reads (mu^2/K) q_B (Q_B - 1) = 0, so q_B != 0 forces Q_B = 1, zero cosmic
charge; with rule 2's 5.41 per baryon, q_B = 0, and the mediator does not reach dust.

"Second carrier": any field component other than the clock's charge that carries a conserved or freely chosen cold
energy density (forbidden by the record). A field slaved to the clock's charge by a constraint (no own initial data)
is not a second carrier; its energy is reported and graded.

## 1. Questions

### Q1. Is "zero cosmic charge" robust? One word per variant, per footing:
**CHARGE FORCED TO ZERO** / **CHARGE SURVIVES (CANDIDATE)** / **NOT EVALUABLE**. A CANDIDATE is then graded for
health (HEALTHY / GHOST (mode) / NOT EVALUABLE) and for acting on dust (ACTS ON DUST (CANDIDATE) / DOES NOT ACT ON
DUST / NOT EVALUABLE), with the gates of section 3.

- **V0 (the general gauge-invariant family, a theorem attempted first).** Any local action in which B enters only
  through F_mn and D_m tau (so it is invariant under tau -> tau + q_B lambda, B -> B + d lambda), with any further
  fields that are gauge invariant (u, P, g). Claim to be derived or refuted: EL(B_n) has the form
  q_B J^n = d_m G^{mn} (times sqrt(-g) conventions), G antisymmetric, J the tau-shift Noether current; on any
  spatially homogeneous slicing d_i G^{i0} = 0, so q_B J^0 = 0. V2, V3 and Q2's coupling are members; each is also
  checked by direct computation on FRW.
- **V1-0.** A nonzero homogeneous B_0(t) with no potential: is it pure gauge, and is NEON07 B4 unchanged?
- **V1a (new constant m_B).** A Proca mass, -(1/2) m_B^2 B_m B^m. Gauge invariance broken explicitly.
- **V1b (new function V).** A potential -V(X), X = B_m B^m, V(0) = 0.
- **V2 (new function f).** Nonminimal kinetic term -(1/4) f(Q_B) F^2 in place of -(1/4) F^2.
- **V3 (new function or constant).** (a) a constant theta F F~ (F~ the dual); (b) theta(Q_B) F F~; (c) a
  Carroll-Field-Jackiw-like term k_CFJ eps^{mnab} u_m B_n F_ab (not gauge invariant off du = 0).
- **V4.** Exact homogeneity broken at first and second order (a periodic box, then a statistically homogeneous
  universe): does a nonzero mean charge survive? Also: can the charge be nonzero locally with zero mean while the
  cold component stays nonnegative (Q_B >= 1, rule 3)?

### Q2. The derivative coupling (new constant alpha_D)
Replace alpha_B F_mn u^m P^n by alpha_D F_mn u^m a^n (a = u's acceleration). With q_B as Q1 leaves it, derive its
quadratic action (a) about FRW and (b) about a static spherical galaxy with AEK1's standing frame (u static, a = g, the
law's field), at AEK1's c14 = 0 pole (no bare c14; the frame's |a|^2 coefficient C is the law's own, C_law =
2 a0^2/(a0+a)^2 longitudinal, 2 a0/(a0+a) transverse; with gamma_L on, AEK1's C_law(k)). Questions: is it ghost- and
gradient-free; does it shift AEK1's c14 effectively (by how much, sign); what does it do to the static law? Word per
footing: **HEALTHY** / **GHOST (which mode, where)** / **NOT EVALUABLE**. HEALTHY means: no ghost and no gradient
instability in the ultraviolet for every regime the record uses (FRW a = 0; galaxy outskirts a <= 10 a0 without
gamma_L; screened regions with gamma_L on, k -> infinity; the Solar System at the Earth's orbit), at some alpha_D != 0.
If health needs alpha_D = 0 exactly, the word is GHOST (with the mode named), with "alpha_D = 0 forced".

### Q3. Off spherical symmetry, a local outward force on dust
Only for variants that come out CHARGE SURVIVES (CANDIDATE) in Q1; if none, **EMPTY**. Otherwise, with the cleared
state (N_d = 0 in the region; NEON07 B7's setting), eta = -q_B alpha_B/K, zeta = q_B^2/K, the mediator's mass m
(m_B for V1a; the local m_0 for V1b):
- Q3-S, spherical symmetry with m >= 0 (extends NEON07 B7, which was m = 0): prove or refute that for eta, zeta < 1 and
  nonnegative sources the dust force never points against the law's field g.
- Q3-D, an axisymmetric disc. Two outward tests at every grid point of the evaluation region:
  O1 (graded): f_d . g < 0 (dust pushed against the field the baryons feel);
  O2 (reported): f_d . xhat > 0 with xhat the unit vector from the centre (dust pushed away from the centre).
  For m = 0 derive the exact pointwise criterion. For m > 0 report, per footing and per m, the smallest
  eta_crit(x) = |g|^2 / (g . g_ph^Y) over points with g . g_ph^Y > 0 (g_ph^Y the Yukawa-kernel field of the phantom
  density): O1 occurs for some eta < 1 iff min eta_crit < 1.
- Word per footing: **LOCAL OUTWARD FORCE POSSIBLE (CANDIDATE, named eta range)** if Q3-S holds and min eta_crit < 1
  for some tested m (or the m = 0 criterion is met somewhere); **NO LOCAL OUTWARD FORCE IN THE TESTED CONFIGURATIONS**
  otherwise; **EMPTY** as above; **NOT EVALUABLE** if Q3-S is refuted (then the spherical case itself pushes out) or
  the disc numerics fail KA7.

## 2. Inputs (read only)

- `neon_push/01_THEORY.md`; `../NEON07_three_class_closures/neon07.py` part B (B1, B4, B9 forms), `RESULT.md` 1, 3.
- `closure_2026_11_28/AEK1_aether_kinetic_law_frame/aek1_derive.py` (A2 spin-0 Lagrangian with the GR constraint:
  (C/16 pi G) k^2 (psidot + phi)^2 - (s2/16 pi G) k^4 psi^2 - (1/8 pi G) k^2 phi^2; K_0 = 2C/(2 - C),
  c_S^2 = s2 (1 - C/2)/C), `RESULT.md` (c14 = 0 pole, C_law, C_law(k) = C_law/(1 + (Lstar k)^2 (a0/(a0+a))^2/2)),
  `aek1_numbers.py` (LSTAR_PC 21.7 / 22.9 pc).
- R_3 (kpc), z = 0, k = 3, log M_b 9.4 / 10.45 / 11.5: `closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json`
  rows `<footing>|z0.0|k3|<logMb>`, field R_k_kpc.
- omega_b, omega_d, h per footing: `closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json` ['footings'][f]['setting']
  (QX15 primary-CMB fit on each footing's background). rho_c0 = omega_d 3 (100 km/s/Mpc)^2/(8 pi G).
- Constants (SI): G = 6.67430e-11, c = 2.99792458e8, Mpc = 3.0856775814913673e22 m, kpc = Mpc/1000, Msun =
  1.98847e30 kg, AU = 1.495978707e11 m, GM_sun = 1.32712440018e20 m^3/s^2.
- PROVISIONAL (from memory, not read from a paper): T_CMB = 2.7255 K; N_eff = 3.046; T_BBN = 1 MeV; the two loose
  early-universe lines of section 3.

## 3. Frozen tests

- **T-V0** (sympy): the Noether identity for a generic L(F, D tau) in 1+1 (generic function) and the explicit 3+1 FRW
  B_0 equations of V2, V3a-c and Q2's coupling, with B = (B_0(t), 0), tau(t), P = 0, u = (1, 0) in FRW
  (lapse N, scale factor a).
- **T-V1a** (sympy, NEON07 B9's flat-space WKB longitudinal sector, gravity dropped as there): variables b_L, b_0, chi
  with -(1/2) m_B^2 B^2 added; b_0 auxiliary. Health = kinetic matrix T > 0 and potential matrix U >= 0 after b_0 is
  eliminated, at every k; also the transverse mode. FRW energy of the slaved B_0 derived from -d(N L)/dN.
  Acts on dust (frozen gates, both footings, R_3 of the 10.45 cell):
  - D1: the dust-dust Yukawa force ratio zeta e^{-m R_3}(1 + m R_3) >= 0.1, with zeta = q_B^2/K <= 1 (NEON07's
    clustering line kept as an upper bound), or the phantom-dust ratio eta e^{-m R_3}(1 + m R_3) >= 0.1 with
    eta <= sqrt(zeta) (NEON07 B3's alpha_B^2 < K).
  - S1 (PROVISIONAL, a loose BBN-type line): rho_B <= 0.1 rho_rad at T = 1 MeV, rho_rad = (1 + 0.2271 N_eff) rho_gamma.
  - S2 (PROVISIONAL, loose): rho_B <= 0.01 rho_c at z = 1089.
  - V1a's word on dust: ACTS ON DUST (CANDIDATE) iff some (q_B, m_B) passes D1, S1 and S2 together; report the largest
    D1 ratio allowed by S1 and S2, maximised over m_B.
- **T-V1b**: the charge condition, the health conditions (masses of b_0 and b_L from V'(X), V''(X)), the energy
  rho_B(rho_c) of the slaved B_0, and whether some V passes D1 (with the Yukawa mass at the cleared region's local
  background, X -> 0, at most 1/R_3), S1 and S2 together (an existence construction or a bound).
- **T-V4**: the periodic-box identity (mean of q_B J^0 = mean of d_i G^{i0} = 0, to every order), the statistically
  homogeneous limit (boundary flux / volume -> 0), and the positivity lemma (rho_c >= 0 with zero mean gives
  rho_c = 0 everywhere).
- **T-Q2**: (a) FRW: the longitudinal sector of Maxwell + alpha_D + AEK1's spin-0 Lagrangian with b_0 eliminated
  (Coulomb gauge) and phi eliminated; K_0 and c_S^2 as functions of C and alpha_D; the transverse sector's kinetic
  matrix (photon b_T, frame v_T; Newtonian reduction, no vector metric constraint). (b) galaxy: the background
  electric field sourced by alpha_D on the static frame; the ultraviolet principal part of the quadratic action
  (terms of order k^2, k omega, omega^2 kept; order k g and g^2 reported as subleading); the static law with the
  background field eliminated. Numbers per footing: the spin-1 ghost acceleration, the spin-0 condition in screened
  regions, the largest healthy delta = 2 K alpha_D^2 at the Earth's orbit (a = GM_sun/AU^2), the departure of the
  static law, all as functions of delta.
- **T-Q3** (only if Q1 gives a CANDIDATE): Q3-S by the shell formulas of the Yukawa kernel (sympy) and a dense numerical
  check of the shell inequality; Q3-D: a Miyamoto-Nagai disc, M_b = 10^10.45 Msun, a_MN = 3 kpc, b_MN = 1.5 kpc
  (frozen; a thick disc so the grid resolves it), the law's field in the QUMOND approximation (g = g_N + g_ph, the
  phantom density rho_ph = -div[(nu - 1) g_N]/K with nu(y) = (1 + sqrt(1 + 4/y))/2, the record's law; an approximation
  to the record's AQUAL-type field, named as such); fields of rho_ph by zero-padded FFT convolution with the exact
  isolated Newtonian and Yukawa kernels; grid N = 128 (graded) and N = 96 (convergence, reported) on a cube of side
  16 r_M; phantom truncated outside the sphere of radius 8 r_M; evaluation region 2 cells <= |x| <= 4 r_M.
  m in {1/R_3, 3/R_3, 1/r_M, 3/r_M}; m = 0 by the exact criterion. Both footings (r_M and a0 differ).

## 4. Verdict words (frozen)

Per variant and question as in section 1. Lane word per footing:
- **ZERO CHARGE ROBUST IN THE GAUGE-INVARIANT FAMILY; ESCAPES ONLY BY BREAKING GAUGE INVARIANCE (named)** if V0, V1-0,
  V2, V3a, V3b, V4 read CHARGE FORCED TO ZERO and at least one of V1a, V1b reads CHARGE SURVIVES (CANDIDATE);
- **ZERO CHARGE ROBUST IN EVERY VARIANT** if every variant reads CHARGE FORCED TO ZERO;
- **ZERO CHARGE NOT ROBUST (named)** if any gauge-invariant variant (V0, V1-0, V2, V3a, V3b, V4) reads CHARGE SURVIVES;
- **NO VERDICT** if a known answer fails or a wrong twin does not bite.
Precedence: NO VERDICT > NOT ROBUST > the others.

## 5. Known answers (all must pass, else every word is NO VERDICT)

- KA1: NEON07 B4 reproduced from new code: minimal construct on FRW, q_B != 0 gives Q_B = 1 (sympy residual 0).
- KA2: NEON07 B9 reproduced: at alpha_B = 0, m_B = 0, the longitudinal dispersion omega^2 = c_d^2 (k^2 + mu^2 q_B^2/K)
  and the N_d = 0 kinetic term (1/2) m^2/(k^2 + m^2) |bLdot|^2; V1a's dispersion reduces to it at m_B -> 0.
- KA3: AEK1's frame kinetic structure at alpha_D = 0: K_0 = 2C/(2 - C), c_S^2 = s2 (1 - C/2)/C (sympy residual 0),
  and the pole at C = 2 = C_law(a = 0).
- KA4: NEON07 KA_B2: at alpha_B = 0, m = 0 the dust-dust B force is -(q_B^2/K) times gravity; the Yukawa form reduces
  to it at m -> 0.
- KA5: r_M(10.45, canonical) = 6.4783 kpc; 4 pi G rho_c0 = 1.906e-36 s^-2 on canonical (AEK1's SI hand check), both to
  4 digits.
- KA6: NEON07 B7 reproduced at m = 0: point mass, cleared, eta = 0.99: min f_d/g_N = 1.000 (3 digits) and no outward
  force; eta = 1.342 (NEON07 MT2b) turns outward from x = 3.40 r_M.
- KA7 (Q3-D numerics): the FFT Newtonian field of the gridded Miyamoto-Nagai density matches the analytic g_N to
  <= 3 % (max relative error) in the evaluation region; the FFT Yukawa field of a gridded Plummer sphere matches the
  quadrature of the exact shell formula to <= 3 % at three radii.

## 6. Wrong twins (each must bite; flags, separate outputs)

- MT1 (Q1): an index error in the field strength, F_0i := d_t B_0 (so a homogeneous B_0(t) has F != 0). Required: the
  FRW check "q_B J^0 = 0" fails (the B_0 equation becomes dynamical and the charge is no longer forced).
- MT2 (Q2): the Maxwell sign flipped (+(1/4) F^2). Required: the shift comes out +2 K alpha_D^2, the check of the
  derived shift fails, and FRW at C = 2 + delta is ill-posed (AEK1's c14 > 0 line).
- MT3 (V1a): the Proca mass sign flipped (m_B^2 -> -m_B^2). Required: det T < 0 (a ghost) and the health flag fails.
- MT4 (Q3): eta = 1.3 (hypothesis eta < 1 dropped). Required: Q3-S's spherical check finds an outward force.
- Lean: `NEON09_MUTATE.lean` with at least three false variants of the certified cores must fail (exit 1).

## 7. Lean

`NEON09.lean` certifies algebraic cores only (no number, label or verdict): the periodic telescoping sum (mean of a
discrete divergence is 0), nonnegative-with-zero-sum gives zero, FRW neutrality from q J = 0, V1a's det T and its
sign, the slaved B_0 energy, Q2's elimination (shift -2 K alpha^2), the sign of K_0 on both sides of the pole, the
transverse determinant, Q3's m = 0 pointwise identity and its factorised form.

## 8. Priors (before any number)

- V0 theorem holds 90 %; V1-0, V2, V3a, V3b, V4 CHARGE FORCED TO ZERO 90 % each; V3c forced to zero 75 %.
- V1a CHARGE SURVIVES (CANDIDATE) 85 %; healthy for m_B^2 > 0 80 %; DOES NOT ACT ON DUST under S1 70 %.
- V1b CHARGE SURVIVES (CANDIDATE) 80 %; acts on dust (CANDIDATE) 50 %.
- Q2 GHOST with alpha_D = 0 forced 70 %; HEALTHY 15 %; NOT EVALUABLE 15 %.
- Q3 (if not EMPTY): Q3-S holds 75 %; disc LOCAL OUTWARD FORCE POSSIBLE 40 %.
- Lane: ROBUST IN THE GAUGE-INVARIANT FAMILY; ESCAPES ONLY BY BREAKING GAUGE INVARIANCE 75 %.

## 9. What I had seen when writing this

- Read: `neon_push/START_HERE.md`, `01_THEORY.md`, `work/README.md`; NEON07 CRITERIA.md in full, RESULT.md in full,
  `neon07.py` lines 1-40 and part B (261-381), the head of NEON07.lean, run_commands.txt; NEON08 run_commands.txt and
  the head of its AMENDMENTS.md; AEK1 RESULT.md in full, `aek1_derive.py` in full, `aek1_numbers.py` lines 36-60; the
  KD1 footing settings (omega_b, omega_d, h) and the RRG1 R_3 values at z = 0, k = 3 (printed while choosing inputs:
  74.55 / 74.53 kpc for 10.45).
- Reasoning done in my head before freezing (not lane numbers; to be checked by the scripts):
  (1) gauge invariance makes EL(B_0) a spatial divergence plus q_B times the charge, so on any homogeneous slice the
  charge vanishes whatever f, theta or a linear-in-F coupling is added; V2, V3a, V3b, Q2's coupling fall under it;
  (2) on a periodic box the mean of a divergence is zero to all orders, and nonnegative charge with zero mean is zero;
  (3) a Proca mass lets B_0 = q_B rho_c/m_B^2 absorb the charge, with an energy q_B^2 rho_c^2/(2 m_B^2) that scales
  as a^-6, which looks dangerous at BBN for a galaxy-scale range; a nonlinear V may evade that, at the price of a free
  function; (4) with q_B = 0 the alpha_D coupling, after the longitudinal B_0 is eliminated, looks like a negative c14
  of size 2 K alpha_D^2, which lifts AEK1's FRW pole but reproduces AEK1's c14 < 0 ill-posedness where gamma_L
  screens C_law, and gives a spin-1 ghost where the transverse C_law falls below 2 K alpha_D^2; it also renormalises
  the local Newton constant; (5) at m = 0 the cleared dust force is (1 - eta) g + eta g_N, so pushing against g needs
  g_N . g < 0; a Yukawa kernel breaks the shell theorem, so Q3-S needs the shell formulas. None of these was computed
  before this file was hashed.
