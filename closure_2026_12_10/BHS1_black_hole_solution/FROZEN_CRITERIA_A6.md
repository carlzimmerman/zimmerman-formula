# BHS1 addendum A6 — the matter variations of (A) in Lean; CovariantELForm reduced to Hilbert (frozen criteria)

Committed ALONE, before any A6 script, Lean module or number. Carl's decision (2026-12-10): open addendum A6 to BHS1
(chain closure for DRV1 row S18; Lean certifies the answer). DRV1 A16 (af8bf7031e): S18 earns the A14 word once the
mu_K and P variations inside `CovariantELForm` are Lean theorems, leaving Hilbert's variation of sqrt(-g)(R - 2 Lambda)
as the only (literature) premise. Information only: adopts nothing, changes no gate word, edits no DRV1 file (a patch
is written instead). kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED.

## 1. Jet density (explicit, finite-dimensional)

At one point the matter density of (A) is an explicit real function of the jet
(G^ab, d_c G^ab, d_aT, d_a d_bT, P_a, d_b P_a, lambda):

  L_m = sqrt(-g) [ mu_K^2 (Q-1)^2/(2K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P ]

- sqrt(-g) = 1/sqrt(-det G), with det written out (Leibniz). g_ab = cof(G)_ba/det G, written out.
- d_c g_ab = -g_ad d_cG^de g_eb. Gamma from g and dg.
- Q = sqrt(-G^ab T_a T_b), n_a = -T_a/Q, d_aQ and d_a n_b from the jets.
- A_m = n^a (d_a n_m - Gamma^c_am n_c).
- Pi = G^bc (d_bP_c - Gamma^d_bc P_d) - G^bc P_b A_c, |P| = sqrt(G^ab P_a P_b).

## 2. What Lean must prove (Mathlib HasDerivAt along each slot line)

- **mu_K sector, at ANY jet** (det G < 0, Q > 0, G symmetric):
  - the G^mn variation of sqrt(-g) mu^2 (Q-1)^2/(2K) is
    sqrt(-g) [-mu^2 (Q-1) T_m T_n/(2KQ) - (1/2) g_mn mu^2 (Q-1)^2/(2K)] along every direction E. This includes
    Jacobi's d sqrt(-g) = -(1/2) sqrt(-g) g_mn dG^mn, proved from the written determinant.
  - the d_mT variation is -sqrt(-g) (mu^2/K) (Q-1)/Q G^mn T_n.
- **P sector, at any jet with P = 0, dP = 0, W(0) = 0, W'(0) = 0, F differentiable at 0:**
  - variations in G^mn: -(1/2) sqrt(-g) g_mn (-W(0) - gamma_L F(0)), i.e. 0 here;
  - variations in dG, d_aT and d_a d_bT: 0;
  - in P_c: sqrt(-g) [G^cb A_b + lambda n^c + gamma_L F'(0) (G^ab Gamma^c_ab + G^cb A_b)];
  - in d_bP_c: -gamma_L sqrt(-g) F'(0) G^bc;
  - in lambda: sqrt(-g) n.P = 0.
- **Euler-Lagrange operators**, defined from those derivatives (`deriv` along slot lines) and Lean's chart `pd`:
  E_slot - sum_c d_c(E_{d_c slot}) (+ d_a d_b for the second-derivative clock slot). The total derivatives dropped by
  the integration by parts are written explicitly (d_c(E_{d_c slot} delta-field)). On the PG SdS chart (r > 0,
  0 < f < 1, sin theta > 0) Lean proves:
  - the metric matter EL is (1/2) sqrt(-g) g_mn (W(0) + gamma_L F(0)) (= 0);
  - clock EL = 0;
  - P EL = 0, using d_b(sqrt(-g) G^bc) + sqrt(-g) G^ab Gamma^c_ab = 0 on the chart and A = 0;
  - lambda EL = 0.
- **The premise** `CovariantELForm` is restated as `HilbertVariation` only: the metric EL of
  sqrt(-g)(R - 2 Lambda)/(4K) is sqrt(-g)(G_mn + Lambda g_mn)/(4K). With A5's `sds_einstein`, (A)'s full equations then
  hold.

## 3. Checks

- **K0:**
  - sympy differentiates the same jet density (symbolic and random-rational jets);
  - Lean's variation formulas are printed beside sympy's and differenced, term by term;
  - background values on the chart are printed as well.
- **MUTATE:** twin `BHS1_A6_MUTATE.lean` with a wrong sign in one variation (+1/2 g_mn in the Jacobi term, and the
  gamma_L term of the P variation with -) must fail (exit 1).
- Standard axioms, zero sorry; lakefile.toml re-read before any edit; report actual memory (footprint) beside maximum
  RSS.

## 4. Words

- **S18 PROVED MODULO HILBERT (literature)** / **NOT DONE (which variation)**.
- By-hand guess: PROVED MODULO HILBERT; the cost is the written determinant and the Gamma-from-jets bookkeeping.
