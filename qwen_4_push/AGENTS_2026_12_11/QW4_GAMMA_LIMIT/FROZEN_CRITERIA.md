# QW4_GAMMA_LIMIT — frozen criteria: the lattice limit of DRV1 S10c-disc (Γ-convergence to AQUAL)

Lane QW4_GAMMA_LIMIT, qwen_4_push wave 2026-12-11. Written and committed ALONE, before any script, number, Lean
file or build output exists in this folder. Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 1. The frozen question

DRV1 row S10c-disc is **PROVED-DISCRETE** (A8: `DRV1.LAT.formB_lattice_existsUnique`, `formB_lattice_EL`). Its own
named residual for COMPLETE, quoted from `closure_2026_12_10/DRV1_derivation_spine/SPINE.md`:

> "residual for COMPLETE only: the continuum limit (Gamma-convergence of the lattice energy to AQUAL). A11 (SOB1):
> the continuum target on boxes is `SOB1.Box.aqual_existsUnique`; Gamma-convergence of a variational lattice to it
> is not proved (SOB1 T11 not attempted), so the word stays PROVED-DISCRETE"

and from SPINE.md's CLOSED-margin list: "Beside CLOSED, for SPINE COMPLETE only: S10c-disc's continuum limit
(Gamma-convergence of the lattice energy to `SOB1.Box.aqual_existsUnique`)". `astra_63_push/CLOSURE.md` §3:
"Complete the lattice limit and Boltzmann step." SOB1 T11 (Galerkin) was "not attempted"
(`closure_2026_12_10/SOB1_sobolev_box/RESULT.md`, DEPARTURES D4).

Frozen question: **define the lattice energy family from A8's exact functional and the continuum AQUAL functional on
a frozen admissible class; prove the Γ-limit (liminf inequality for every sequence of admissible lattice
configurations; recovery sequence for a named dense subclass) and, if reachable, minimiser convergence (energy
convergence + compactness + identification of the limit). If full Γ-convergence is out of reach, deliver the proved
halves with explicit hypotheses and name the exact missing compactness/coercivity step.**

## 2. Objects frozen here

**2.1 Domain and constants.** d ∈ {1,2,3} (physics d = 3); Q = prod_{i<d}(0, L_i), L_i > 0, |Q| = prod L_i; Q-bar its
closure. a0 > 0, G > 0; c_d := a0^2/(8 pi G) > 0. Profile f := `DRV1.LAT.fB`, f(t) = t^2 - 2t + 2 log(1+t) on t >= 0;
Phi(v) := f(|v|) for v in R^d (this is `ELV1.D3.Fabs(|v|^2)` by `fB_eq_Fabs`, unedited). mu(x) = x/(1+x) = `DRV1.muB`.

**2.2 Data class (frozen, printed in every theorem).** g in C^{0,1}(Q-bar; R^d) (Lipschitz external field), rho in
C^{0,1}(Q-bar). Nothing else about g, rho is assumed. (The L^2 data class of SOB1/Lattice.lean is NOT frozen here;
§6 C2 states the extension as a corollary only.)

**2.3 Continuum functional (the target).**
  S(u) := int_Q c_d f(|grad u + g|/a0) dx + int_Q rho u dx,   u in H^1_0(Q),   grad u + g = grad(u + Phi_ext).
S is form B's static functional with the external potential absorbed into g; its stationary points solve
div(mu(|grad u + g|/a0)(grad u + g)) = 4 pi G rho, i.e. AQUAL. The frozen target functional of S10c-disc is
`SOB1.Box.aqual_existsUnique`'s S, read in the classical H^1_0(Q) representation.

**2.4 Lattice family (frozen; exactly A8's functional).** For each h in a sequence h -> 0: T_h a conforming
partition of Q-bar into closed simplices (P1) or boxes, shape-regular with constants independent of h; V_h :=
{u in C(Q-bar) : u|_K affine (resp. multilinear) for every K in T_h, u = 0 on dQ}; interior nodes p, dual volumes
|p|_h := sum_{K contain p} |K|/(d+1) (so sum_p |p|_h = |Q|); I_h : R^{N_h} -> V_h the nodal interpolant. Cell
barycentres x_K.
  E_h(u) := sum_{K in T_h} |K| c_d f(|grad(I_h u)|_K + g(x_K)|/a0) + sum_p |p|_h rho(p) (I_h u)(p).
This is A8's `latE fB` with K the index set, w_K = |K| c_d > 0, G_K u = grad(I_h u)|_K / a0 (linear R^{N_h} -> R^d),
g_K = g(x_K)/a0, c_p = |p|_h rho(p). Poinc (no nonzero u with all lattice gradients zero) is a THEOREM for every
conforming T_h of a connected Q-bar: all cell gradients zero => I_h u locally constant => constant on Q-bar =>
0 on dQ. d = 1 with a uniform mesh gives A8's two-point-flux lattice.

**2.5 Families also examined (outside the frozen class; reported, not graded as the limit).**
(F-A10) the production face lattice of `FROZEN_CRITERIA_A10.md` §1: face field g_f = (n_f, t_f) (normal difference
plus transverse component interpolated from the adjacent cell gradients by HLZ1's `face_fields`), weights
w_f = (1/2) A_f d_f. This is A8's `latE fB` with d = 2 and linear G_f.
(F-N) the normal-only face lattice: the same faces and weights with the transverse component dropped (t_f = 0), which
is the energy of `drv1_a8_regress.py`'s `energy(u)` and HLZ1's `no_transverse` mode, i.e. A8 R1/R2's own lattice.

**2.6 NOT frozen / NOT attempted.** Sobolev-space formalisation in Mathlib; R^3 and non-box domains; densities without
compact support; the mu_K != 0 (Helmholtz) sector; strong-form regularity of the AQUAL minimiser (S2b's residual);
the QUMOND second solve; S13d; S2b; S14b. See §9.

## 3. Proof targets (frozen statements; T1–T3, T7 are Lean, T4–T6 paper-grade, T8–T9 numerical)

**T1 (LEAN, `family_is_A8`, `family_poinc`, `family_existsUnique`, `family_EL`).** Uniform 1-D mesh: N >= 1 cells of
width h > 0, L = N h; unknowns u : Fin N -> R (nodes 0..N-1; node N carries the Dirichlet value 0). Define
  D_h u (j) := (u(j+1) - u(j))/h  for j+1 < N,   D_h u (N-1) := (0 - u(N-1))/h,
  E_h(u) := sum_j h c_d f(|D_h u(j) + g_j|/a0) + sum_j h rho_j u_j.
Then there is a continuous-linear family Gm : Fin N -> (Vn N ->L[R] Vn 1) with Gm_j u = (D_h u(j)/a0) e_1 and
  E_h(u) = DRV1.LAT.latE fB (fun _ => h c_d) Gm (fun j => (g_j/a0) e_1) (fun j => h rho_j) u   for all u,
Poinc Gm holds, and applying A8 UNEDITED (`formB_lattice_existsUnique`, `formB_lattice_EL`) gives exactly one
minimiser of E_h and its EL equations, for every h.

**T2 (LEAN, `discrete_poincare`).** For every N >= 1, h > 0, L = N h and every u : Fin N -> R:
  sum_{j<N} h * (u_j)^2  <=  L^2 * sum_{j<N} h * ((D_h u)(j))^2 .
(The mesh-uniform discrete Poincaré constant L; A8's own residual list names "a mesh-uniform Poincare constant" as
missing. In the conforming reading this is the restriction of the continuum Poincaré inequality to V_h; the Lean
statement is the purely algebraic nodal form.)

**T3 (LEAN, `grad_bound_uniform`).** In T1's setting with c_d, a0, h > 0: there is R >= 0, an explicit expression in
L, c_d, a0, G2 := sum_j h g_j^2, P2 := sum_j h rho_j^2 (no h in the constants beyond these discrete norms), such that
  E_h(u) <= E_h(0)   implies   sum_j h (D_h u (j))^2 <= R^2 .
Corollary: if G2, P2 are bounded along h -> 0, R is bounded, so the minimisers' discrete gradients are bounded
uniformly in h. This is the a priori estimate of the compactness step (T6).

**T4 (PAPER, Γ-liminf).** For every h_n -> 0 and every u_n in R^{N_{h_n}} with sup_n E_{h_n}(u_n) < infinity and
I_{h_n}u_n -> u in L^2(Q) (u in L^2(Q)):
  liminf_n E_{h_n}(u_n) >= S(u).
In particular u in H^1_0(Q) and the inequality holds for every L^2-cluster point.

**T5 (PAPER, Γ-limsup / recovery).** For every u in H^1_0(Q) there are u_h in R^{N_h} with I_h u_h -> u in L^2(Q) and
E_h(u_h) -> S(u). The named dense subclass on which the recovery sequence is constructed explicitly is C^inf_c(Q)
(then all of H^1_0(Q) by density and a diagonal argument).

**T6 (PAPER, compactness + minimiser convergence).** (a) Every sequence with sup_h E_h(u_h) < infinity is relatively
compact in L^2(Q) (Kolmogorov–Riesz on the zero-extended interpolants, using T3). (b) If u_h minimises E_h then
I_h u_h -> u* in L^2(Q), E_h(u_h) -> S(u*), and u* is the unique minimiser of S on H^1_0(Q) (identification).
(c) T6b: grad(I_h u_h) -> grad u* in L^2(Q; R^d) strongly.

**T7 (LEAN, stretch, `affine_exact`).** Affine nodal data u_j = p (j h) and constant g_j = g, rho_j = 0: then
E_h(u) = |Q| c_d f(|p + g|/a0) for EVERY h, and S of the affine function with that slope equals the same number. The
recovery sequence is exact, not merely convergent, on affine data.

**T8 (NUMERIC, production family F-A10).** On HLZ1's own grid and face fields (`hlz1_core.Grid.face_fields`, imported
unedited) with A10's frozen weights w_f = (1/2) A_f d_f: for a smooth analytic u, the ratio
R_h := E^{A10}_h(u) / S(u) tends to 1. H-CONS (the transverse interpolation is a consistent approximation of the
tangential derivative and the 1/2 per orientation is the correct constant) is thereby tested, not assumed.

**T9 (NUMERIC + STATEMENT, normal-only family F-N).** For the same grid and u with t_f = 0 (A8's regress energy), the
ratio tends to 1/2 (int f(|d_R u|) + int f(|d_z u|)) / int f(|grad u|), which is not 1 in d >= 2. Therefore the
statement "this lattice's Γ-limit is AQUAL" is FALSE for F-N; the family for which S10c-disc can be completed is
A10's full face field, and A8's R1/R2 lattice energy alone does not suffice.

## 4. Thresholds (frozen; readings are reported separately in REPORT.md)

- Lean: every target theorem compiles with zero sorry, standard axioms only; T1's identity is by construction, no
  tolerance.
- Numerical identity checks (T1/T2/T3/T7): relative residual <= 1e-13 over h in {2^-4, ..., 2^-10}; the Poincaré ratio
  (LHS/RHS) <= 1 + 1e-12; the gradient bound satisfied at every h.
- T4 stress: over >= 400 admissible random sequences and every sampled h, min (E_h(u_h) - S(u_h)) >= -1e-10 (a
  violation would refute the liminf inequality and the word would be STATEMENT FALSE).
- T5/T6 order: measured L^2 and energy orders >= 1.6; H^1 order >= 0.8 (reference solution on h = 2^-12, Richardson
  in h); a measured order below the threshold is a FAIL and is reported as such.
- T8: |R_h - 1| <= 2e-2 at the finest grid, and R_h monotone in the sense that |R_h - 1| does not increase on the
  last three refinements.
- T9: |R_h - R_aniso| <= 5e-2 and |R_h - 1| >= 0.10 at the finest grid, where R_aniso is the printed anisotropic
  value for the same u.
- Twins: each must fail by >= 1e-2 in the frozen scaled quantity, with the control residual <= 1e-10 on the same
  quantity.

## 5. Words (fixed decision table)

| outcome | word |
|---|---|
| T1–T6 close (T7–T9 as support), every hypothesis printed | **GAMMA LIMIT PROVED (scope)** |
| T4, T5 close; T6's compactness or the identification step does not | **LIMINF+RECOVERY PROVED, COMPACTNESS OPEN (step)** — the missing step named exactly |
| T4 fails for the frozen family | **STATEMENT FALSE** |
| lane does not reach a decision | **NOT EVALUATED** |

Scope of any PROVED word, fixed now: box Q in R^d; the conforming P1 cell-gradient family of §2.4 with A8's f and
cell-volume weights; g, rho Lipschitz; homogeneous Dirichlet data in the offsets; certification Lean for T1–T3 (T7 if
reached) and paper-grade for T4–T6 with every cited classical lemma listed by name and hypothesis. The production
face family is covered only as in T8 (hypothesis H-CONS verified numerically, not proved). The row word
S10c-disc -> COMPLETE is Carl's to change; this lane reports only.

## 6. Twins (predictions written before the run) and controls

- **W1 sign-flipped lattice energy** (density -f, i.e. flux -mu). Prediction: the T4 liminf inequality FAILS. An
  explicit admissible sequence (affine minimiser + zero-mean sawtooth of amplitude h^{1/4}) has I_h u_h -> u* in L^2
  and E^-_h(u_h) -> -infinity, so liminf E^-_h < S(u*). Frozen detection: E^-_h(u_h) - S(u*) <= -1 for the smallest
  h, with the control (unflipped) residual >= -1e-10. Expected FAIL-PASS pattern: W1 caught, C1 passes.
- **W2a recovery candidate that converges to the minimiser but is not a recovery sequence** (oscillatory
  perturbation of amplitude h^{1/4}). Prediction: caught — E_h(u_h) - S(u*) >= 1 and growing like h^{-3/2}.
  C2a control: the true recovery sequence on the same u* has |E_h - S| <= 1e-9.
- **W2b recovery candidate missing the minimiser** (converges in L^2 to u^dag := u* + 0.05 psi, a non-minimiser).
  Prediction: caught — E_h(u_h) - S(u*) -> S(u^dag) - S(u*) = Delta > 0 (Delta printed and >= 1e-2).
  C2b control: the sequence for u* itself gives |E_h - S(u*)| <= 1e-9.
- **W3 doubled face weight** (F-A10 with w_f = A_f d_f instead of (1/2) A_f d_f). Prediction: the recovery half
  FAILS — the measured constant is 2, so E_h(u) - S(u) -> S_grad(u) > 0. C3 control: 1/2 weights give |R_h - 1| <=
  2e-2.
- **W4 normal-only family F-N** (t_f = 0) claimed to have Γ-limit S. Prediction: FALSE — measured R_h equals
  R_aniso != 1 by >= 0.10. C4 control: the full face field gives R_h -> 1.
- Lean twins: `GL_M1_drop_dirichlet` (Poincaré inequality without the Dirichlet node: FALSE, the constant vector
  refutes it), `GL_M2_no_growth` (T3's gradient bound with the growth hypothesis deleted: FALSE), and
  `GL_M3_sign_flip` (T3 with f replaced by -f: FALSE). Each must FAIL to compile on content; each control (mutation
  undone) must compile with exit 0.

## 7. Lean hygiene

`lake` 4.34.0-rc2, Mathlib rev 85e3a25e006c; LEAN_NUM_THREADS=2; peak RSS under 6 GB; build from source into an
empty folder OUTSIDE the repository, with the record's own `.lake/build` OFF the search path (pattern:
`closure_2026_12_11/SLP1_radial_slip/build_slp1.py`, REPO depth 3 for this folder). Zero sorry/admit; axioms only
propext, Classical.choice, Quot.sound; `#print axioms` over every theorem under `QW4.GL`; record sources in the
import closure hashed before = after; the run ends with `QW4_GAMMA_LIMIT BUILD OK` only if all holds.

## 8. Deliverables in this folder

FROZEN_CRITERIA.md (this file, first and alone); REPORT.md; `QW4GL_Lattice.lean` (+ twins/controls); `build_qw4gl.py`
and `qw4gl_*.py` scripts with their `.out` captures; `QW4_GAMMA_LIMIT_results.json`; DEPARTURES.md; SOURCES.md
(every record file read, with commit pin). `_scratch/` is not committed.

## 9. Explicitly outside the frozen class (named, not attempted)

R^3 and unbounded domains; non-box domains other than those used in the numerical consistency tests; rho without
compact support; the mu_K != 0 Helmholtz sector (A13's scope statement covers it); strong-form C^1/C^2 regularity of
the AQUAL minimiser (S2b's residual); Mathlib formalisation of H^1_0, weak lower semicontinuity, Kolmogorov–Riesz
and the P1 interpolation estimate; the QUMOND second solve; S13d. No network. No fabricated numbers.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
