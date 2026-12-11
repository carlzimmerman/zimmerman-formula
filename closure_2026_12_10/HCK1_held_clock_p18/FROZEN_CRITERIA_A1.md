# HCK1 A1 — the S12d fork: a consistent held-clock completion, or a no-go in a stated class (frozen criteria, 2026-12-11)

Committed ALONE, before any A1 script, Lean file or number. Carl's decision (2026-12-11): keep pushing; data decide;
Lean certifies. Information only: adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L*
FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Cold dark energy is a gravitating
field component.

## 1. Read before this file (not blind)

HCK1 base (`RESULT.md`, origin 588db0e449): P18 literal INCONSISTENT for a moving source at mu_K != 0
(E_chi = 2 i k m_K2 v_z A_h00); the completion H (sigma = -rho_Q) gives linear GR. DeepSeek SPINE2
(`deepseek_push/AGENTS_2026_12_10/SPINE2/S12d.lean`, `SPINE2.md` section 2, origin e096fab082), read as data:
`stress4 J v = (1/2)(J.v) delta - (1/2)(J v + v J)`, `stress4_contract`: sum_j T_ij v_j = -(1/2) J_i |v|^2,
`current_no_stress_zero`, `current_carries_stress`. As read: `dot4` is a Euclidean sum labelled Minkowski;
`delta_ij` is Euclidean; v = d chi; the stress formula is the one for a current with a LOWER index held fixed.
PNX1: form B's screened (S-fall) PN values are GR's (gamma = beta = 1, xi = zeta_i = 0, alpha1 = alpha2 = 0).
BHS1 A1: in action (A) the only regular static clock around a star is held everywhere and carries the a0 boost into
the Newtonian zone. Record gates: G1 = Cassini quadrupole Q2 <= 5.2e-27 s^-2 (record max 1.9e-34; DRV1 SPINE.md:153;
ARA3 TABLE:40); Mars constant-acceleration bound 1.4e-15 m/s^2 (BOUNDS.md 1.2), whose a0/2 tail exclusion is 34,000 /
41,000 times (canonical / alt, BOUNDS.md section 2); SKY1: the P14 hedgehog G M / L*^2 gives Mars 0.173 of its
bound; Cassini |gamma - 1| < 2.3e-5; pulsars alpha-hat1 in [-3.5e-5, 3.3e-5], |alpha-hat2| < 1.6e-9 (G9P1).

## 2. Items

**V (SPINE2's identity, independent).** In Minkowski signature eta = diag(-1, 1, 1, 1), with
T_mn = -2 dL/dg^mn + g_mn L (no 1/2), prove in Lean:
- V1: for L = g^mn J_m v_n with J_m (lower) metric-independent, T_mn = eta_mn (J.v) - (J_m v_n + J_n v_m), and
  sum_n T_mn v^n = -J_m (v.v). This is SPINE2's identity up to its overall factor 1/2 (normalisation).
- V2: if T = 0 and v.v != 0 (v timelike, as d tau is), J = 0.
- V3: for J^m (upper) metric-independent, only sqrt(-g) varies: T_mn = eta_mn (J.v) (no J v terms), and T = 0 with
  J != 0 whenever J.v = 0 (an explicit instance).
- V4: for a current DENSITY (no sqrt(-g), no metric), T = 0 identically for every J.
- V5: at the held configuration v = d chi = 0, V1's stress vanishes for every J.
Words: SPINE2's identity **VERIFIED** (V1, up to the factor) / **FAILS**; SPINE2's claim "any action-level current
carries stress-energy" **GENERAL** / **CONVENTION-DEPENDENT** (V3, V4, V5).

**N (no-go).** Class Z, stated exactly: any holder H (action-level or not; local or not; any derivative order; any
auxiliary fields; with or without background fields) such that
(Z1) the metric equation is G_mn + Lambda g_mn = 8 pi G (T^m + T^Q + T^H) (Einstein-Hilbert gravity, so the
contracted Bianchi identity forces the total source to be conserved);
(Z2) matter is minimally coupled and on its own shell (div T^m = 0);
(Z3) the clock sector is action (A)'s K(Q) term, diffeomorphism-invariant, so off the clock's shell
div T^Q = -E_tau d tau (Noether identity);
(Z4) T^H = 0 through the order considered (P18's clause).
Lean N1: Z1-Z4 imply E_tau d tau = 0, hence E_tau = 0 (d tau != 0); N2: with D1's E_tau = 2 k m_K2 v_z A_h00
(k, A_h00 != 0), m_K2 v_z = 0. So no holder in class Z holds the clock for a moving source at mu_K != 0.
Class P(A): the holder is action (A)'s own P-sector. Screened (P = 0, P14): its stress and its force on the clock both
vanish, so P(A)-screened lies in Z: NO-GO by N1. Unscreened (P != 0): BHS1 A1's held clock carries the a0 boost; the
record's a0/2 tail fails Mars (34,000 / 41,000 times): NO-GO by data (carried, not recomputed).

**C (completion with stress).** Class S: a holder with stress-energy, from a local, diffeomorphism-invariant action,
first order in derivatives of its fields, no background field. Candidate M (mirror clock): in the screened region add
- sqrt(-g) mu_K^2 (Q' - 1)^2 / (2K) + sqrt(-g) lambda (tau - tau'), with tau' a second clock field and lambda a
multiplier. On shell tau' = tau, T^M = -T^Q, and the clock's equation is empty, so the held clock tau = t_c is admitted.
Checks: sympy (HCK1 D2 machinery) linear moving source at symbolic m_K2 with tau held: status CONSISTENT and
G_N/G = 1, gamma = 1, alpha1 = alpha2 = 0; static 1PN: with T^Q + T^M = 0 the field equations are Einstein's and PNX1
D3's unique solution applies (gamma = beta = 1, xi = 0, k = (4, 2, 6), zetas 0), cited, not rerun. Lean C1: the
algebra (T^Q + T^M = 0 on shell; div of the total is div T^m, so Z1 is consistent with any E_tau).

**G (grades of M, both footings).** Mars (held-clock term 0 + the record's P14 hedgehog 0.173 of the bound):
PASSES iff the sum < 1. Cassini gamma: PASSES iff |gamma - 1| < 2.3e-5. Binary pulsars: PASSES iff alpha-hat1 and
alpha-hat2 are inside G9P1's bounds (M is GR in the screened region at all orders, so the strong-field h1 caveat does
not arise there). G1: M adds nothing to the law's external-field quadrupole; the record's Q2 (max 1.9e-34 against
5.2e-27) is carried. PASSES iff carried Q2 + 0 < 5.2e-27.

## 3. Words

- Per class: Z **NO-GO IN CLASS Z** iff N1 and N2 compile; P(A) **NO-GO IN CLASS P(A)** iff the screened half is N1 and
  the unscreened half's carried Mars ratio exceeds 1 on both footings; S **COMPLETION EXISTS (graded)** iff M is
  CONSISTENT with the PN values above and all four grades PASS on both footings.
- **Overall:** COMPLETION EXISTS (graded) iff class S gives one; otherwise NO-GO IN CLASS Z and P(A) iff both hold;
  otherwise NOT DECIDED. The P18 text itself (zero stress) is in class Z and is reported with Z's word.
- A cost line (information, not a word): whatever M cancels, it cancels; state which of mu_K's roles survive in
  screened regions.

## 4. Checks and MUTATE

- K1: HCK1 base controls re-run (GR, Foster-Jacobson, D1 INCONSISTENT, D2 completion H UNIQUE with GR).
- Sympy MUTATE: the mirror term with the wrong sign (+K(Q')) must NOT give GR (G_N/G != 1, or INCONSISTENT).
- Lean, standalone `HCK1_A1.lean` (`lake env lean`, no lakefile edit; standard axioms, zero sorry). Twin
  `HCK1_A1_MUTATE.lean` must fail to compile, one error per mutant: (M1) V1 contraction with +J (v.v);
  (M2) N1 without Z4 (T^H arbitrary) still concluding E = 0; (M3) V3 claimed to force J = 0.
- Compute: one process each, peak RSS <= 6 GB, measured; never import ChainCert.

## 5. By-hand guess

V1 VERIFIED up to the 1/2; claim CONVENTION-DEPENDENT (V3-V5). N: NO-GO IN CLASS Z (Noether plus Bianchi,
independent of any action for the holder) and P(A). M: consistent, GR in the screened region, every grade PASSES;
overall COMPLETION EXISTS (graded), with the cost that K(Q)'s gravity is off in screened regions (the held clock's
charge never gravitates there), which is exactly P18H written as an action.
