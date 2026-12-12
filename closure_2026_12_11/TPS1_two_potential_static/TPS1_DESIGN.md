# TPS1 design note: the two-potential weak field of action (A)'s reduced static density (slip kept)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Design files (all in this folder or next to it): `TPS1_Defs.lean` (definitions, namespace `TPS1`, `import SRA1_Link`),
`../stubsrc/TPS1_Density.lean`, `TPS1_Slots.lean`, `TPS1_Equations.lean`, `TPS1_Var.lean` (34 statements, every proof
`sorry`), `TPS1_STATEMENTS.txt` (the same statements verbatim), `tps1_check.py` and its output `tps1_check.out`
(every line True). Compile lines (the lane's compile script, Defs first, then the stubs, into the stub folder):

    TPS1_Defs exit 0 errors 0 sorry-warnings 0
    TPS1_Density exit 0 errors 0 sorry-warnings 7
    TPS1_Slots exit 0 errors 0 sorry-warnings 12
    TPS1_Equations exit 0 errors 0 sorry-warnings 10
    TPS1_Var exit 0 errors 0 sorry-warnings 5

The only warnings are `declaration uses sorry`. Smoothness is `∞` (`open scoped ContDiff`); no bare top level is used.
Five statements were proved in a scratch file while testing truth (lstar_two, L2_diag, Rem2_diag, Rem2_zero, Rem2_ne;
proofs are short `unfold; field_simp; ring` / `simp; norm_num`); they are NOT in the stubs.

## 0. What SRA1 left and what this lane removes

SRA1 proved `lstar_weak`: on the one-potential slice N = 1 + phi, B = 1 - phi the P-eliminated reduced density is
r^2 (A5's L_static with density slot -Lam/K + Rem). The slice ("no slip") was put in BEFORE varying. Here N = 1 + phi
and B = 1 - psi are varied separately at first order; the result is that the two first-order equations give exactly
the one-potential equation (A5's `ELsph` with slot rho - Lam/K), while the slip itself is psi' - phi' = Lam r/2 + c/r^2,
not zero when Lam != 0. So "no slip" is not what the equations give, but the Phi equation they give is the same.

## 1. Hand derivations

Notation: n = 1 + phi, b = 1 - psi, n1 = q, b1 = -s; h = `SRA1.legH`, h(u) = u - ln(1 + u), h'(u) = u/(1 + u).

**(1) Identity.** `lstar = lgrav + lmatstar`.
- gravity: r^2 (4 n1 b1 + 2 n b1^2/b)/(4K) = r^2 [-q s/K + (1 + phi) s^2/(2K(1 - psi))], and
  (1 + phi)/(1 - psi) = 1 + (phi + psi)/(1 - psi), so this is r^2 [-q s/K + s^2/(2K) + s^2 (phi + psi)/(2K(1 - psi))].
- Lambda: -Lam (1 + phi)(1 - psi)^3 r^2/(2K) = r^2 [-Lam (1 + phi - 3 psi)/(2K) - Lam((1+phi)(1-psi)^3 - (1+phi-3psi))/(2K)].
- mass: (1+phi)(1-psi)^3 mu^2 (phi/(1+phi))^2/(2K) = mu^2 phi^2/(2K) + mu^2 phi^2 [(1-psi)^3/(1+phi) - 1]/(2K).
- law: (1+phi)(1-psi)^3 (a0^2/K) h(|q|/(a0 (1+phi)(1-psi))) = (a0^2/K) h(|q|/a0) + (a0^2/K)[... - h(|q|/a0)].
Sum: r^2 (L2 + Rem2) with the brief's L2 and the four-part Rem2 (tps1_check K1, residual 0, H generic).

**Diagonal.** L2(phi, phi, q, q) = -q^2/(2K) - Lam/(2K) + Lam phi/K + mu^2 phi^2/(2K) + (a0^2/K) h(|q|/a0), and
A5's Lgrad = -(a0^2/K) Fj(q^2/a0^2) = -q^2/(2K) + (a0^2/K) h(|q|/a0) (Fj(X) = (X - 2 sqrt X + 2 ln(1 + sqrt X))/2,
sqrt(q^2/a0^2) = |q|/a0 is SRA1 `wk_sqrt`); the constant is -Lam/(2K) and the slot -Lam/K gives +Lam phi/K
(K2, both signs of q and q = 0). Off the diagonal: L2 - L2(diag) = (s - q)^2/(2K) + 3 Lam (psi - phi)/(2K) (K2c; used
in D7 `lstar_two_link`). Rem2(phi, phi, q, q) = SRA1.Rem (K3: (1+phi)(1-phi)^3 - (1 - 2 phi) = 2 phi^3 - phi^4;
a0 (1+phi)(1-phi) = a0 (1 - phi^2)). Rem2(0, 0, q, s) = 0 (K4).

**Bound (hand, per term).** e = |phi| + |psi| <= 1, |phi|, |psi| <= 1/2, u = |q|/a0, D = (1+phi)(1-psi) in [1/4, 9/4],
c = (1+phi)(1-psi)^3 = D (1-psi)^2 <= 5.0625. K Rem2 = T1 + T2 + T3 + T4:
- T1 = s^2 (phi + psi)/(2(1 - psi)): 1 - psi >= 1/2 gives |T1| <= e s^2.
- T2 = -Lam[3 psi^2 - psi^3 - 3 phi psi + 3 phi psi^2 - phi psi^3]/2: the bracket is at most 3.5 psi^2 + 4.75 |phi psi|
  <= 3.5 (psi^2 + 2|phi psi|) <= 3.5 e^2, so |T2| <= 1.75 |Lam| e^2 <= 2 |Lam| e e.
- T3 = mu^2 phi^2 [(1-psi)^3 - 1 - phi]/(2(1+phi)): |(1-psi)^3 - 1| = |psi||3 - 3 psi + psi^2| <= 4.75 |psi|, 1 + phi >= 1/2:
  |T3| <= 4.75 e mu^2 phi^2 <= 5 e mu^2 phi^2.
- T4 = a0^2 [(c - 1) h(u) + c (h(v) - h(u))], v = u/D. |c - 1| = |phi + a(1+phi)|, a = (1-psi)^3 - 1, so
  |c - 1| <= |phi| + 1.5 * 4.75 |psi| <= 7.125 e. h' (x) <= x gives |h(v) - h(u)| <= |v - u| max(u, v);
  |v - u| = u |1 - D|/D, |1 - D| = |psi - phi + phi psi| <= 1.5 e, max(u, v) = u max(1, 1/D); so
  c |h(v) - h(u)| <= (1-psi)^2 |1-D| u^2 max(1, 1/D) <= max(2.25, (1-psi)/(1+phi) <= 3) * 1.5 e u^2 <= 4.5 e u^2.
  With a0^2 u^2 = q^2: |T4| <= 7.125 e a0^2 h(u) + 4.5 e q^2.
Total: |K Rem2| <= e [s^2 + 4.5 q^2 + 5 mu^2 phi^2 + 2 |Lam| e + 7.125 a0^2 h(u)] <= 7.125 e (leading bracket).
Every per-term bound holds on all 400,000 sampled points (K6b). Worst sampled ratio |K Rem2|/(e * bracket): **2.875**,
at phi = psi = -1/2, mass term only (T3 = 2.875 mu^2 phi^2 there, exactly). Chosen constant **40**: 13.9 times the
worst ratio (brief asks at least 5) and 5.6 times the hand constant 7.125, the same numeral as SRA1 `Rem_bound`.
SRA1's `wk_h_nonneg`, `wk_h_diff` (needs u <= v; here v may be below u when D > 1, so the prover needs the symmetric
form, or the mean-value bound with h' <= x) are the reusable lemmas.

**Non-zero point.** Rem2 1 1 1 1 0 (1/2) 0 0 = -[(1)(1/8) - (1 - 3/2)]/2 = -5/16 (pure slip, Lambda part only; K5).

**(2) Slots of L2.** d/ds = (s - q)/K; d/dpsi = 3 Lam/(2K); d/dphi = -Lam/(2K) + mu^2 phi/K;
d/dq = (-s + a0 q/(a0 + |q|))/K: d/dq (a0^2/K) h(|q|/a0) = (a0/K) h'(|q|/a0) sign q = (1/K) a0 q/(a0 + |q|) for
q != 0, and 0 at q = 0 (h(|q|/a0) <= q^2/(2 a0^2)); all K7. The flux x -> a0 x/(a0 + |x|) has derivative
a0^2/(a0 + |x|)^2 at every x (K7c), and x - a0 x/(a0 + |x|) = x|x|/(a0 + |x|) = muB(|x|/a0) x (`lawflux_muB`).

**(3) Equations.** With the brief's sign (d/dr of r^2 x gradient slot minus r^2 x field slot) of r^2 (L2 - rho phi):
EPsi = (r^2 (Psi' - Phi')/K)' - 3 Lam r^2/(2K), EPhi = (r^2 (-Psi' + a0 Phi'/(a0 + |Phi'|))/K)' - r^2 (-Lam/(2K)
+ mu^2 Phi/K - rho) (K8, both branches of Phi'). These are the first-order parts of the EXACT N and B equations of
`lstar` with the dust -rho N r^2 (a0, Lam, rho of first order): N equation -> EPhi, B equation -> -EPsi (K9; the sign
is B = 1 - psi). Note FPC1A5.ELsph uses the opposite sign (field slot minus d/dr gradient slot); all statements are
"= 0", so nothing depends on it.
- (a) EPsi = 0 iff (r^2 (Psi' - Phi') - Lam r^3/2)' = 0 (K > 0), so on a preconnected open U iff
  r^2 (Psi' - Phi') = Lam r^3/2 + c (Mathlib `IsOpen.is_const_of_deriv_eq_zero`, MeanValue.lean).
- (b) Pointwise: from EPsi = 0, (t^2 Psi'/K)' = (t^2 Phi'/K)' + 3 Lam r^2/(2K); so
  K EPhi = -(t^2 [Phi' - a0 Phi'/(a0 + |Phi'|)])' - 3 Lam r^2/2 + Lam r^2/2 - mu^2 r^2 Phi + K r^2 rho
         = -[(t^2 muB(|Phi'|/a0) Phi')' + mu^2 r^2 Phi - K r^2 rho + Lam r^2]  (K10b),
  which is minus SRA1 `EL_link`'s equation; with `FPC1A5.ELsph_iff` this is ELsph(slot rho - Lam/K) = 0. The source
  -Lam r^2 is -3 Lam r^2/2 carried over from the psi equation plus +Lam r^2/2 from the phi field slot.
- (c) Conversely the first integral gives t^2 (-Psi' + a0 Phi'/(a0 + |Phi'|)) = -(t^2 muB Phi') - Lam t^3/2 - c near r
  (no division; K10c), and the computation above runs backwards.
- Slip: Psi' - Phi' = Lam r/2 + c/r^2 (r > 0); zero on an open U iff Lam = 0 and c = 0 (two distinct points of U).
- Witness (a0 = K = mu = Lam = 1): Phi = r, Psi_c = r + r^2/4 - c/r, rho = 1/r + 1 + r; both equations hold on
  r > 0 for every c, the one-potential equation holds, first integral r^3/2 + c (K11).

**(4) Variation.** d/deps at 0 of the integral of r^2[(L2 - rho phi)(varied) - (L2 - rho phi)] =
integral r^2 [slots . (dPhi, dPsi, dPhi', dPsi')] (weak form); integrating the dPhi', dPsi' terms by parts gives
-integral (EPhi dPhi + EPsi dPsi) (sign checked numerically, K13: -4.94066052031 against -4.9406605202, with Phi'
changing sign inside the support, so the |Phi'| branch point is crossed).

**(5) Exact slots of lstar** (n, b > 0, K12 both signs of n1, residual 0):
d/db1 = r^2 (n1 + n b1/b)/K; d/db = -r^2 n b1^2/(2K b^2) - 3 Lam n b^2 r^2/(2K) + n b^2 r^2 [3 mu^2 (1/n - 1)^2/(2K)
+ (a0^2/K)(3 h(u) - u^2/(1+u))]; d/dn1 = r^2 b1/K + r^2 b p* (p* = `SRA1.pstar`, through (a0^2/K) h'(u) sign n1/(a0 n b)
= b^2 ... a0 y/(a0 + |y|)/K); d/dn = r^2 b1^2/(2K b) - Lam b^3 r^2/(2K) + b^3 r^2 [mu^2 (1 - 1/n^2)/(2K)
+ (a0^2/K)(h(u) - u^2/(1+u))] (d/dn [(1-n)^2/n] = 1 - 1/n^2; du/dn = -u/n), u = |n1|/(a0 n b).

## 2. Statement table (34)

| name | plain meaning | route / lemmas | risk |
|---|---|---|---|
| **TPS1_Density** (7) | | | |
| lstar_two | lstar(1+phi, q, 1-psi, -s) = r^2 (L2 + Rem2), abs < 1 | unfold; generalize the two h's; field_simp; ring (done in scratch) | low |
| L2_diag | L2 on diagonal = A5 Ldens slot -Lam/K | `SRA1.wk_sqrt`, generalize log, field_simp, rw sq_abs (done in scratch) | low |
| Rem2_diag | Rem2 on diagonal = SRA1.Rem (no hypothesis) | a0(1+phi)(1-phi) = a0(1-phi^2); case K(1-phi) = 0 for the gravity term (done) | low |
| Rem2_zero | Rem2(0,0,q,s) = 0 | simp (done) | low |
| Rem2_bound | |K Rem2| <= 40 e (bracket), abs <= 1/2 | four per-term lemmas as in SRA1 `wk_T1..T4`; T4 needs a two-sided h difference | medium (effort, not truth) |
| Rem2_ne | Rem2 1 1 1 1 0 (1/2) 0 0 = -5/16 | simp [Rem2, legH]; norm_num (done) | low |
| lstar_two_link | lstar = r^2 (A5 Ldens + (s-q)^2/(2K) + 3 Lam(psi-phi)/(2K) + Rem2) | lstar_two + L2_diag + ring | low |
| **TPS1_Slots** (12) | | | |
| L2_ds, L2_dpsi, L2_dphi | polynomial slots | HasDerivAt arithmetic | low |
| L2_dq | q slot at every q, q = 0 included | the q part of L2 is FPC1A5.Lgrad a0 K q + q^2/(2K) - q s/K (as in L2_diag), so `FPC1A5.Lgrad_hasDeriv` (every real q) plus `lawflux_muB` gives it | low |
| lawflux_hasDeriv | x -> a0 x/(a0+|x|) has derivative a0^2/(a0+|x|)^2 | branches x > 0, x < 0; at 0 squeeze (|f(x) - x| <= x^2/a0) | medium |
| lawflux_muB | x - a0 x/(a0+|x|) = muB(|x|/a0) x | unfold muB; field_simp | low |
| ELpsi_eq, ELphi_eq | Mathlib-`deriv` EL expressions = EPsi, EPhi (every Phi, Psi, rho, r) | funext inner deriv via S1-S4 `.deriv`; outer deriv congruence; ring | low-medium |
| lstar_db1, lstar_db, lstar_dn1, lstar_dn | exact slots of lstar | chain rule; lstar_dn1 through n1 = 0 via the C^1 law term (reuse L2_dq-type lemma with a0 n b in place of a0); lstar_db, lstar_dn: u = |n1|/(a0 n b) smooth in n, b for fixed n1 | medium |
| **TPS1_Equations** (10) | | | |
| slip_first_integral | EPsi = 0 on preconnected U iff first integral | `IsOpen.is_const_of_deriv_eq_zero`; deriv of t^2 Psi' from C^2 (`ContDiffOn.differentiableOn` of deriv on open U); converse by `Filter.EventuallyEq.deriv_eq` | medium |
| two_to_one | both equations => ELsph(slot rho - Lam/K) = 0 (pointwise, no preconnectedness) | deriv_sub/ deriv_add with differentiability (t^2 Phi', t^2 Psi', t^2 a0 Phi'/(a0+|Phi'|) via lawflux_hasDeriv); lawflux_muB; `SRA1.EL_link` | medium |
| one_to_two | ELsph + first integral => both equations (Phi C^2, Psi free, U open) | eventual equality of the flux near r; deriv of polynomial; EL_link | medium |
| two_iff_one | both equations iff ELsph and first integral (preconnected) | Q1 + Q2 + Q3 | low |
| slip_value | Psi' - Phi' = Lam r/2 + c/r^2 | field_simp | low |
| noslip_of_lam_zero | Lam = 0, c = 0 => Psi' = Phi' | r^2 != 0 | low |
| noslip_iff | no slip on open non-empty U iff Lam = 0 and c = 0 | two distinct points of U (`Metric.isOpen_iff` ball); r1^3 = r2^3 with r > 0 | low-medium |
| slip_ne | Lam != 0 => slip somewhere on U | from noslip_iff | low |
| c_free | witness family solves both equations for every c; c not fixed | eventual equality of deriv (Psiw c) on r > 0; deriv of polynomials | medium (bookkeeping) |
| eqs_witness | TData, preconnected, continuity, both equations, ELsph, slip != 0 | c_free; `isPreconnected_Ioi`; contDiffOn of rational on Ioi 0 | low-medium |
| **TPS1_Var** (5) | | | |
| tvar_weak | weak first variation (C^1 data) | `hasDerivAt_integral_of_dominated_loc_of_deriv_le`; integrand continuous on R (zero off Kc); bound on Kc by compactness; law slot Lipschitz (|d/dq| <= a0/K) | high (effort) |
| tvar_value | strong form: derivative = -integral(EPhi dPhi + EPsi dPsi) (C^2 data) | tvar_weak + `integral_mul_deriv_eq_deriv_mul_of_integrable` twice | high (effort) |
| tvar_equations | stationary for all variations iff both equations on U | tvar_value; `IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero` + continuity of EPhi, EPsi on U (C^2 data, lawflux C^1) | high (effort) |
| tvar_nontrivial | TVar has a member non-zero at any r0 in U | `ContDiffBump` centred at r0 inside U | low-medium |
| tvar_not_stationary | Phi = Psi = rho = 0, Lam = 1 not stationary | tvar_equations; EPsi = -3 r^2/2 | low (given V3) |

## 3. Least sure / where care is needed

All 34 are true on the checks above; none rests on a junk value of `deriv` (every statement that uses `deriv Psi`
or `deriv Phi` inside a `deriv` has C^2 data on an open U, or an eventual equality that fixes the germ). The ones to
watch:
1. **Rem2_bound** — true (hand constant 7.125 < 40, all per-term bounds hold on every sampled point), but the law
   term needs |h(v) - h(u)| for v on either side of u; SRA1 `wk_h_diff` has only u <= v. Effort, not truth.
2. **tvar_weak / tvar_value / tvar_equations** — true (K13 numerically; standard calculus of variations), heaviest
   Lean: dominated differentiation under the integral with only C^1 (C^2) on U (integrand is zero off Kc, so it is
   continuous on R), the |Phi'| branch inside the support (handled because the q slot is C^1), integration by parts on
   R, fundamental lemma on an open U in R. SRA1_PVar did the four-dimensional analogue in about 620 lines; the
   one-dimensional version should be shorter.
3. **lawflux_hasDeriv at x = 0** — the derivative a0^2/a0^2 = 1 at 0 comes from a squeeze, not from a branch formula.
4. **one_to_two** asks nothing of Psi beyond the first integral (the relation fixes deriv Psi on U); stated so on
   purpose (stronger). **two_to_one** needs no preconnectedness (pointwise argument); also on purpose.
5. **ELpsi_eq** holds with no hypothesis at all (K = 0 makes both sides 0); ELphi_eq needs only 0 < a0.

## 4. Proposed twins (each keeps every defined name; each fails on content)

- T1 `slip_first_integral` with `Lam * r ^ 3 / 3 + c` (false: witness Lam = 1 gives r^3/2 + c).
- T2 `two_to_one` with density slot `(fun t => ρ t - Lam / (2 * K))` (false at Lam != 0: eqs_witness data).
- T3 `lstar_two` with `2 * Rem2 a0 Lam mu K φ ψ q s` (false: Rem2 != 0 at Rem2_ne's point, r = 1).
- T4 `tvar_equations` with the right side `∀ r ∈ U, EPhi a0 K mu Lam ρ Φ Ψ r = 0` (EPsi dropped). False at
  a0 = K = mu = Lam = 1, Phi = Psi = 0, rho = -1/2 (constant), U = Ioi 0: there EPhi = -r^2(-1/2 + 0 + 1/2) = 0 but
  EPsi = -3 r^2/2 != 0, so the twin's right side holds while (by tvar_equations) its left side fails. A control (the
  unmutated statement) compiles.
- Optional T5 `Rem2_bound` with constant 2 (below the worst sampled 2.875; false at phi = psi = -1/2, mu = 1, rest 0).

## 5. Block (4): strong or weak

The strong form is within reach of one proof agent at medium-to-high effort, since everything is one-dimensional and
Mathlib has integration by parts on R (`integral_mul_deriv_eq_deriv_mul_of_integrable`) and the fundamental lemma on
open sets (`IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero`). Recommendation: freeze all three (V1 weak, V2
strong, V3 equations) as separate statements, so that V1 stands if V2 or V3 run long; the module is the heaviest of
the four and could be given its own agent. If a single medium-effort agent must carry it, freeze V1, V4, V5 and keep
V2, V3 as stretch statements.

## 6. Limits

- First order only for the equations: EPhi, EPsi are the Euler-Lagrange expressions of the LEADING density L2 (plus
  the dust -rho phi by hand); the exact equations of lstar are tied only through the slot derivatives of block 5 and
  the computer-algebra expansion K9, not by a remainder bound on the equations.
- One static spherical configuration in isotropic gauge (SRA1's), P = P* eliminated pointwise (SRA1), gam = 0, the
  metric equations at P != 0 still cited as in SRA1.
- The constant c is not fixed by the reduced equations (c_free); fixing it (regularity at r = 0, matching to an
  exterior) is outside this lane. The de Sitter weak field (Phi = -Lam r^2/6, Psi = Lam r^2/12) is the lead's
  known answer; at c = 0 the slip Lam r/2 is its slip.
- The bound on Rem2 is for |phi|, |psi| <= 1/2; the identity for |phi|, |psi| < 1.
- No file of SRA1, FPC1, DRV1 or the record is edited; the lakefile is not edited.
