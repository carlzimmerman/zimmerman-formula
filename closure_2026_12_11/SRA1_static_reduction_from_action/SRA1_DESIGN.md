# SRA1 design note: the static reduction of action (A) to the law, from the covariant density, in Lean

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Design files: `SRA1_Defs.lean` (definitions, namespace `SRA1`),
`SRA1_STATEMENTS_FROZEN.txt` (the interface: 44 statements, every proof `sorry`), `sra1_check.py` and its output `sra1_check.out`.
Both Lean files compile with exit 0 against the compiled record chain + HIL1 + FEQ1 (`SRA1_Defs exit 0 errors 0
sorry-warnings 0`; `SRA1_Iface exit 0 errors 0 sorry-warnings 44`; the only warnings are `declaration uses sorry`).
Smoothness is `∞` (`open scoped ContDiff`) everywhere.


Note by the lead at the freeze: the constant in `Rem_bound` was changed from 12 to 40 before the statements were
frozen (the design's own advice: weaken before the freeze, not after). Where this note says 12, the frozen statement
says 40. The worst sampled ratio is 5.75 in the design's check and 5.7486 in the lead's own check.

## (a) What the cited reduction really is

The citation in FPC1_A5.lean points to QX17 RESULT.md section 0 and JOINTS J3 (`j3_audit.py`, "sympy residual 0").
Reading the script:

- J3 does NOT start from (A). It starts from an asserted weak-field density
  L = -(1/(2K))[(grad Phi)^2 + J(|grad Phi|^2)] + mu_K^2 Phi^2/(2K) - rho Phi
  and checks two things with sympy: (i) the algebraic identity (grad Phi)^2 + J - Lambda = 2 a0^2 F(X); (ii) the
  Euler-Lagrange equation of that asserted L on the Phi' > 0 branch. Both are exact, but neither touches a metric,
  sqrt(-g), Q, the curvature, or P. "Residual 0" is exact algebra on an ASSUMED form.
- QX17 K0 (sympy, exact) is the one genuine step from (A): max over P of [P.A - W(K|P|)] = (a0^2/K)[u - ln(1+u)],
  u = |A|/a0, reached at K|P| = a0 u/(1+u). It is a pointwise Legendre identity at gamma_L = 0.
- Everything else is argued, not computed: the Newtonian term -(grad Phi)^2/(2K) from R (needs the spatial potential
  and no slip Psi = Phi imposed BEFORE varying), sqrt(-g) -> 1, (Q - 1)^2 -> Phi^2, |A| -> |grad Phi|, gamma_L = 0, and the
  baryon term -rho Phi added by hand (not in (A)'s Lean density).

What is true on the static spherical configuration (sra1_check.py K1-K14, residual 0 where stated):

- Configuration: G^ab = diag(-1/N^2, 1/B^2, 1/(B^2 r^2), 1/(B^2 r^2 sin^2)), tau = t, P = (0, p(r), 0, 0).
- EXACT, matter (K1-K4): sqrt(-g) = N B^3 r^2 sin, Q = 1/N, n^a = (1/N,0,0,0), A = (0, N'/N, 0, 0),
  |P| = |p|/B, Pi = (B r^2 p)'/(B^3 r^2), and the record's `Ldens` =
  sin * N B^3 r^2 [mu^2 (1/N - 1)^2/(2K) + p N'/(N B^2) - W(K|p|/B) - gam F(Pi)].
- EXACT, gravity (K5, K6): sqrt(-g)(R - 2 Lam)/(4K) = sin [ Vg'/(4K) + r^2 (4N'B' + 2N B'^2/B)/(4K) - Lam N B^3 r^2/(2K) ],
  Vg = -r^2 (4 N B' + 2 B N'). On flat slices (B = 1) the Hilbert density is a divergence plus -Lam N r^2/(2K): there is
  NO |grad N|^2 term (K13). The Newtonian term of L_static exists only because B carries a potential.
- EXACT, P (K7, K8): with W = Wlaw and gam = 0 the radial P equation is N'/(N B) = a0 sigma/(a0 - |sigma|),
  sigma = K p/B, solved uniquely by p* = (B/K) a0 y/(a0 + |y|), y = N'/(N B); the P_0 equation forces lam = 0; and the
  p-part is at most (a0^2/K) h(|y|/a0), h(u) = u - ln(1+u), with equality only at p*. The proof is log x <= x - 1 with
  x = (1 - |sigma|/a0)(1 + |y|/a0) (K7, residual 0).
- TRUNCATED (K10-K12): with N = 1 + Phi, B = 1 - Phi (no slip imposed) the P-eliminated reduced density is EXACTLY
  r^2 [ FPC1A5.Ldens a0 K mu 0 Lam (-Lam/K) Phi Phi' + Rem(Phi, Phi') ] with an explicit Rem. So J3's L_static is the
  leading part, with two corrections: (1) Rem, of relative size O(|Phi|) (sampled bound 5.75 |Phi| x leading terms,
  claimed with constant 12), and not zero (Rem = -11/96 at a test point); (2) a density slot -Lam/K: (A) carries the
  Newtonian Lambda source (div(mu grad Phi) + mu_K^2 Phi = K rho_b - Lam), which J3's L_static drops (J3 keeps only
  the constant -Lam/(2K), which does not enter the equation). Same order as the -rho Phi term; numerically
  Lam/K = 2 rho_Lambda, negligible against galactic baryon densities, but it is there.

So the "residual 0" is exact only for the algebra and the Euler-Lagrange equation of the assumed weak form; the
reduction from (A) to that form is first order in Phi (1PN size, ~1e-6 in galaxies) and needs no slip imposed by hand.

## (b) Proposed statements (`SRA1_Iface.lean`), block by block

Notation: x in D6 U (r = x 1 in U, sin(x 2) > 0); hS : SData U N B (U open in r > 0, N, B smooth and positive).

**Block A (static configuration, exact matter density)**
- A1 `sGf_background`: Background (D6 U) (sGf N B).
- A2 `sq_static`: sqrt(-g) = N B^3 r^2 sin.  A3 `Q_static`, `nu_static`: Q = 1/N, n^a = (1/N,0,0,0).
- A4 `A_static`: A_m = (0, N'/N, 0, 0) from the jet's own Christoffel symbols and dQ.
- A5 `Pn_static`, `Pi_static`: |P| = |p|/B; Pi = p'/B^2 + 2p/(rB^2) + pB'/B^3.
- A6 `Ldens_static` (main): Ldens = sin * lmat(...) for every mu, gam, K, W, F, lam.
- A7 `Elamj_static`: sqrt(-g) n.P = 0.  Witnesses `witness_SData` (N = 2 - 1/(r+1), B = 1 + 1/(r+1)), `witness_deriv`.

**Block C (Hilbert density, exact)**
- C1 `RsG_static`: HIL1's R = RsS N B r = -2N''/(NB^2) - 4B''/B^3 + 2B'^2/B^4 - 2N'B'/(NB^3) - 4N'/(rNB^2) - 8B'/(rB^3).
- C2 `LEH_static` (main): LEH = sin [Vg'/(4K) + lgrav].
- C3 `lgrav_flat`: B = 1, B' = 0 => lgrav = -Lam N r^2/(2K).  C4 `lgrav_noslip`: N = 1 + phi, B = 1 - phi, Lam = 0 =>
  r^2 [-q^2/(2K) + q^2 phi/(K(1 - phi))].  Witness `lgrav_witness`: -1/(32K) at r = 1.

**Block B (P slot at P != 0, the law's W, Legendre)**
- B1 `var_P_gen`: any jet with G(P,P) > 0, W'(K|P|) = w1, F'(Pi) = f1: d/deps Ldens(P + eps e) =
  Sg [G(e,A) - w1 K (G(e,P) + G(P,e))/(2|P|) - gam f1 piE + lam n.e] (Pi is affine in P: Pi(P + eps e) = Pi + eps piE).
- B2 `Wlaw_zero`, `Wlaw_hasDeriv`: W(0) = 0; W'(s) = a0 s/(K(a0 - s)) for s < a0.
- B3 `var_P_law`: same with W = Wlaw at every jet inside the domain, P = 0 included; `var_P_EPj` (gam = 0, coordinate
  direction c): derivative = EPj c = Sg [G^cb A_b - a0 K (G^cb + G^bc)/2 P_b/(a0 - K|P|) + lam n^c].
- B4 `EPj_static`: c = 0: Sg lam/N; c = 1: Sg (N'/N - a0 K p/(a0 - K|p|/B))/B^2; c = 2, 3: 0.
- B5 `P_eq_iff`: n1/n = a0 K p/(a0 - K|p|/b) iff p = p*; `pstar_dom`: K|p*|/b < a0.
- B6 `legendre_le`, `legendre_eq_iff`: sigma y/K - W(|sigma|) <= (a0^2/K) h(|y|/a0) for |sigma| < a0, equality iff
  sigma = a0 y/(a0 + |y|).
- B7 `lmat_le_lmatstar`, `lmat_pstar`, `lmat_eq_iff` (gam = 0): the matter part is at most lmatstar, equal at p* only
  (r != 0).  Witness `pstar_witness_ne` (p* = 3/20 at the witness).

**Block D (link to FPC1 A5)**
- D1 `total_static`: LEH + Ldens = sin [Vg'/(4K) + lred] (exact, every W, F, gam).
- D2 `total_static_star`, `total_static_le`: at p = p* the total is sin [Vg'/(4K) + lstar]; for every p in W's domain
  it is at most that (P enters as a maximum, not a minimum).
- D3 `lstar_weak`: lstar(1 + phi, q, 1 - phi, -q) = r^2 [FPC1A5.Ldens a0 K mu 0 Lam (-Lam/K) phi q + Rem] for |phi| < 1.
- D4 `Rem_phi_zero`; `Rem_bound`: |Rem| <= 12 |phi| (q^2/K + mu^2 phi^2/K + |Lam| phi^2/K + (a0^2/K) h(|q|/a0)), |phi| <= 1/2.
- D5 `Rem_ne`: Rem = -11/96 at (a0, Lam, mu, K, phi, q) = (1, 0, 1, 1, 1/2, 0).
- D6 `Ldens_baryons`: A5's density - rho2 phi = A5's density with rho1 + rho2 (the baryons enter here, by hand).
- D7 `static_weak_link` (main): with N = 1 + Phi, B = 1 - Phi on U and p = p* at x, the full chart density (gam = 0,
  W = Wlaw) = sin [Vg'/(4K) + r^2 (FPC1A5.Ldens a0 K mu 0 Lam (-Lam/K) Phi Phi' + Rem(Phi, Phi'))].
- D8 `EL_link`: A5's `ELsph` with density slot rho_b - Lam/K is zero iff
  d/dr[r^2 muB(|Phi'|/a0) Phi'] + r^2 mu^2 Phi = K r^2 rho_b - Lam r^2 (through A5's `ELsph_iff`).

**Block E (the P and multiplier equations of the chart action, gam = 0)**
- E1 `pvar_value`: for smooth compactly supported variations of P (all four slots) and lam inside D6 U, metric and clock
  held, p continuous and inside W's domain on U, lam continuous: d/deps of the matter action difference at 0 =
  int [sum_c EPj_c dP_c + Elamj dlam].
- E2 `pvar_equations` (main): stationary for every such variation iff lam = 0 on D6 U and p = p*(N, N', B) on U.
- Witnesses: `pvar_nontrivial` (a member non-zero in every slot at any chosen point); `pvar_not_stationary` (on the
  witness with p = 0, lam = 0 stationarity fails: E2 is not 0 = 0).

**Block E as asked (full first variation at P != 0)**: not proposed now. It needs FEQ1's `matter_density_variation` at
P != 0: the metric slot of `Ldens` at P != 0 (A, Pi and |P| all depend on G, dG; A on T1, T2), the clock slots
(Q, n, A depend on d tau and dd tau), the integration by parts of the A- and Pi-terms (second-order in tau), and the
dominated differentiation with W = Wlaw, which is not continuous on R (FEQ1's M/T/E assume `Continuous W`). That is a
lane of its own (FEQ1-sized or larger). The honest reachable statement is E1/E2: the P and lam equations of the full
chart action at static configurations, with all components of P varied, metric and clock held.

## (c) Hand derivations and sympy checks (sra1_check.out)

| check | identity | result |
|---|---|---|
| K1 | Sg = N B^3 r^2 sin | 0 |
| K2 | Q = 1/N; nu; A = (0, N'/N, 0, 0) | 0 |
| K3 | Pi = p'/B^2 + 2p/(rB^2) + pB'/B^3 = (B r^2 p)'/(B^3 r^2); Pn = |p|/B | 0 (Pn: sympy leaves sqrt(p^2) - |p|) |
| K4 | Ldens(static jet) = sin * lmat | 0 up to W(K sqrt(p^2)/B) - W(K|p|/B) (same thing) |
| K5 | HIL1 RsG = RsS; Ricci off-diagonal 0 | 0; True |
| K6 | LEH = sin [Vg'/(4K) + lgrav] | 0 |
| K7 | Legendre value, d/dsigma = 0 at sigma*, d2 = -a0^2/(K(a0 - sigma)^2) < 0, K W' = a0 s/(a0 - s), W(0) = W'(0) = 0, gap = (x - 1) - log x | all 0 |
| K8 | E_P^1 = 0 at p*; E_P^0 = lam/N | 0, 0 |
| K9 | var_P_gen W term on a random non-symmetric-direction jet | 0 |
| K10 | lstar(1+phi, q, 1-phi, -q) = r^2 [A5 Ldens (rho = -Lam/K) + Rem] | 0 (and 5 exact rational spot checks 0) |
| K11 | Rem bound, 400000 log-uniform samples, |phi| <= 1/2 | 0 violations of 12; worst ratio 5.7495 |
| K12 | Rem(1/2, 0) at mu = K = a0 = 1, Lam = 0; d/dphi at 0 of the r^0 part = Lam/K | -11/96; Lambda/K |
| K13 | flat slices: no q^2/(2K) term | printed |
| K14, K15 | witness: N' = (r+1)^-2; lgrav at r = 1 = -1/(32K); p* = 3/20; lgrav_noslip | 0 |

Hand derivation of the main lines: A_m = n^a(d_a n_m - Gamma^c_am n_c) with n_a = (-N,0,0,0), n^a = (1/N,0,0,0), static
=> d_0 n = 0, so A_m = N Gamma^0_0m / N = (1/2) G^00 d_m g_00 = N_m/N. The gravity split uses
sqrt(-g) R = N sqrt(gamma) R[gamma] - 2 sqrt(gamma) Lap_gamma N and, for gamma = B^2 (flat), N B^3 R[gamma] =
-4N Lap B + 2N |grad B|^2/B; integrating -4N Lap B by parts gives 4 grad N.grad B. The weak expansion: N B^3 =
1 - 2 phi + 2 phi^3 - phi^4 (gives the Lam phi/K source), (1/N - 1)^2 N B^3 = phi^2 (1 - phi)^3/(1 + phi),
u = |q|/(a0 (1 - phi^2)).

## (d) Non-vacuity

| class / identity | witness statement |
|---|---|
| SData | `witness_SData` (non-flat N, B, N' != 0) |
| Ldens_static (A6) | `pstar_witness_ne` + `lmat_eq_iff`: at the witness the P-part changes with p (not 0 = 0) |
| LEH_static (C2) | `lgrav_witness`: gradient part -1/(32K) != 0 |
| lstar_weak (D3) | `Rem_ne`: the remainder is not 0; `Rem_bound` is not 0 <= x either (Rem_phi_zero shows the factor) |
| PVar (E) | `pvar_nontrivial` (non-zero in every slot) |
| pvar_value / pvar_equations | `pvar_not_stationary` (p = 0 on the witness is not stationary) |
| Legendre | `legendre_eq_iff` (unique maximiser; strict elsewhere) |

## Statement table, difficulty, tools

| statement | difficulty | existing lemmas |
|---|---|---|
| A1 sGf_background | medium | BHS1.A6 `isOpen_D6`, `det4` simp as `det_j0`; ContDiffOn comp with `continuous_apply` |
| A2-A5 values | medium (Fin 4 sums, cofactor inverse) | `pd1`, `pd0`, `pd2`, `pd3`, `pd_const`, `pdT`, `gl` via `cof`/`det4` simp (`gl_j0` pattern), `Q_j0` pattern |
| A6 Ldens_static | easy given A2-A5 | `Ldens` unfold, `field_simp` |
| A7, witnesses | easy | |
| C1 RsG_static | HARD (largest symbolic step) | BHS1.A5 pattern: closed-form tables for low, Gam, pd1 Gam (`Gam_eq_on`, `pd_congr`, `hd_close`), FEQ1_FRWAux `christoffel_at`, `ricci_loc`; HIL1 `GamG`, `RicG` |
| C2 LEH_static | medium given C1 | `deriv` product rule on Vg (N, B, N', B' differentiable from ContDiffOn ∞ on open U) |
| C3, C4, witness | easy (ring / norm_num, `deriv` of 1/(r+1)) | |
| B1 var_P_gen | medium | A6 `var_P` pattern: `HasDerivAt.sqrt`, `comp`, `Jet.A_P`, `Gm_P`, `nu_P` |
| B2 Wlaw | easy | `Real.hasDerivAt_log`, `HasDerivAt.comp` |
| B3 var_P_law, var_P_EPj | medium | B1 + A6 `W_sqrt` (P = 0 case) |
| B4 EPj_static | easy given A | |
| B5 P_eq_iff, pstar_dom | medium (abs cases) | |
| B6 Legendre | medium | `Real.log_le_sub_one_of_pos`, strict `Real.log_lt_sub_one_of_pos` (x != 1) |
| B7 | easy given B6 | |
| D1, D2, D2' | easy given A6, C2, B7 | |
| D3 lstar_weak | medium (sqrt(q^2/a0^2) = |q|/a0, field_simp) | FPC1A5 `Ldens`, `Lgrad`, `Fj` |
| D4 Rem_bound | HARD (log inequalities) | h monotone, h(u) >= u^2/(2(1+u)), mean value; per-term bounds 2, 2, 5.75, 10 |
| D5, D6, D8 | easy | FPC1A5 `ELsph_iff` |
| D7 static_weak_link | medium | D2 + D3, `Filter.EventuallyEq.deriv_eq` on open U |
| E1 pvar_value | HARD (analysis) | FEQ1 `MainAux` / HIL1.A7s route: `hasDerivAt_integral_of_dominated_loc_of_lip'`; Lipschitz of omega(s) = Wlaw(K sqrt(max s 0)) on s <= s1 < (a0/K)^2 (do NOT differentiate |P| directly: time-like dP makes G(P,P) cross 0) |
| E2 pvar_equations | medium-hard | E1 + HIL1_Cert `elDensity_unique` technique (`IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero`), B4, B5 |
| E witnesses | medium | FEQ1 `mvar_nontrivial` pattern (bumps) |

Estimated size: about 1,800-2,400 Lean lines.

## Proposed split (four proof agents; interface = `SRA1_Defs.lean` + every statement of `SRA1_Iface.lean`)

- **P1 `SRA1_Static.lean`** (imports SRA1_Defs): A1-A7, `witness_SData`, `witness_deriv`, `EPj_static`.
- **P2 `SRA1_Geom.lean`** (imports SRA1_Defs): `RsG_static`, `LEH_static`, `lgrav_flat`, `lgrav_noslip`, `lgrav_witness`.
- **P3 `SRA1_Legendre.lean` and `SRA1_Weak.lean`** (import SRA1_Defs): B1-B3, `var_P_EPj`, B5-B7, `pstar_witness_ne`;
  D3-D6, D8. Pure finite-dimensional / real analysis; no dependency on P1, P2.
- **P4 `SRA1_PVar.lean` and `SRA1_Link.lean`** (import P1, P3; Link also P2): E1, E2, `pvar_nontrivial`,
  `pvar_not_stationary`; D1, D2, D2', D7. P4 can start at once against the sorry'd statements of P1/P3 (used as black
  boxes: `Q_static`, `nu_static`, `A_static`, `Pn_static`, `EPj_static`, `var_P_EPj`, `P_eq_iff`, `pstar_dom`,
  `Ldens_static`, `LEH_static`, `lmat_le_lmatstar`, `lmat_pstar`, `lstar_weak`) and close once they land.

## Numbered points I am unsure about

1. Palais / symmetric criticality is NOT proved: the reduced density's Euler-Lagrange equations in N and B are not
   shown to be (A)'s metric and clock equations at P != 0. Block E covers only P and lam. This is the largest piece
   that stays cited.
2. No slip is imposed (B = 1 - Phi) before varying. The Euler-Lagrange expression of the substituted density is
   E_N - E_B (chain rule), not E_N; exact solutions need not have B = 2 - N. SRA1 shows the density identity only.
3. `Rem_bound` bounds the density, not the Euler-Lagrange expression; a bound on the equation's remainder needs bounds
   on dRem/dphi and dRem/dq (not proposed). Constant 12 is from sampling (worst 5.75) and hand per-term bounds
   (2, ~1.3, 5.75, ~10); if the log part resists, weaken the constant (e.g. 40) before freezing, not after.
4. The Lambda source (density slot -Lam/K) is a finding against J3's printed L_static, not against A5's Lean (A5 takes
   rho as a free function). With Lam > 0 the effective density is negative far out, so A5's L3 hypothesis g > 0
   eventually fails (de Sitter); L3 is used where rho_b dominates. Worth a sentence in the spine, no word changes.
5. gam = 0 in B3', B7, D2, D7, E. With gamma_L > 0 the static law needs F'(Pi) = 0 and F(Pi) = 0 (Pi <= 0 for the
   record's F = max(Pi,0)^2/2); A6 and D1 keep gam general. P14 stays as it is.
6. W's domain: `Wlaw` uses `Real.log`, junk at s >= a0; every statement restricts to K|P| < a0. `Wlaw` is not
   continuous on R, so FEQ1's M/T/E (which assume `Continuous W`) do not apply to it as stated.
7. E1's domination: the agent must bound the W term through omega(s) = Wlaw(K sqrt(max s 0)) (Lipschitz, kink at 0)
   because time-like dP_0 makes G(P + eps dP, P + eps dP) negative near points where p is small. I believe E1 is true
   as stated (pointwise derivative exists everywhere: at p = 0 the W term is O(eps^2)), but it is the riskiest proof.
8. Isotropic spherical gauge only (diag with one B for r and angles). A5's planar `ELplanar` is not linked.
9. The clock is fixed at tau = t; the clock equation at P != 0 (QX17 E3) is not derived (expected to hold identically
   on static configurations with lam = 0).
10. Statement `EL_link` uses `DRV1.muB`; A5's `ELsph_iff` writes `muB` with DRV1 opened (same constant). Checked by
    compiling, not by proof.

## (e) What stays cited after SRA1

- The metric and clock field equations of (A) at P != 0 (symmetric criticality for the static spherical class; QX17
  E3/E4 sympy only).
- No slip, Psi = Phi (P12), imposed before varying.
- The weak-field truncation: dropping Rem (relative O(|Phi|), quantified by `Rem_bound`, not zero by `Rem_ne`).
- The baryon coupling (minimally coupled static dust -> -rho_b Phi); (A)'s Lean density has no baryons.
- gamma_L = 0 (or Pi <= 0) in the static sector (P14).
- The 1+1 reductions (untouched).
- kappa = 1/2, 5.41 and L* stay FITTED; nothing here derives them.

## Predicted plain-language reading

From the record's own covariant density, on a static, spherical, isotropic configuration with clock t: the action is
exactly a divergence plus a two-potential radial density. The P and multiplier equations of the full chart action
(every compactly supported variation of P and lambda) hold exactly when lambda = 0 and P takes the Legendre value; P
then turns W into the law's function a0^2 h(|A|/a0)/K, as a maximum. With no slip imposed and N = 1 + Phi, the radial
density is FPC1 A5's L_static (the start of A5's Lean) plus an explicit remainder smaller than 12 |Phi| times the
leading terms, plus a Lambda source that J3's printed form omits. The law follows through A5's existing theorems.
Still cited: the metric and clock equations at P != 0, no slip, dropping the remainder, the baryon coupling, and
gamma_L = 0.
