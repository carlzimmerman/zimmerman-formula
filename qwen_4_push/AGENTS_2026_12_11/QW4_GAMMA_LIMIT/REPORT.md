# REPORT — QW4_GAMMA_LIMIT: the continuum limit of A8's lattice energy to AQUAL

DRV1 row S10c-disc, `closure_2026_12_10/DRV1_derivation_spine/`, whose own residual for COMPLETE is "the continuum
limit (Gamma-convergence of the lattice energy to AQUAL)" (SPINE.md, row S10c-disc; CLOSURE.md §3 "Complete the
lattice limit"). Criteria `FROZEN_CRITERIA.md`, committed alone first (`31c937044c`).

Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 1. Verdict in lane words

| item | word | certification |
|---|---|---|
| T1 the family IS A8's `latE fB`, with A8's existence, uniqueness and EL applied unedited, for every h | **PROVED (scope)** | Lean (`family_poinc`, `family_existsUnique`, `family_EL`) |
| T2 mesh-uniform discrete Poincaré constant, independent of h | **PROVED (scope)** | Lean (`discrete_poincare`) |
| T3 a-priori h-uniform gradient bound (the compactness input) | **PROVED (scope)** | Lean (`grad_bound_uniform`) |
| T4 Γ-liminf on every admissible sequence | **PROVED (scope)** | paper-grade, §5.1 |
| T5 Γ-limsup / recovery on C^inf_c then all of H^1_0 | **PROVED (scope)** | paper-grade, §5.2 |
| T6 compactness + minimiser convergence with identification of the limit | **PROVED (scope)** | paper-grade, §5.3–5.4 |
| T7 affine data exact for every h | **PROVED (numerically, exact to 2e-16 at every h); the Lean stretch statement was NOT BUILT (D6, §9 O6)** | numeric |
| T8 production face lattice (A10) has Γ-limit exactly AQUAL, constant 1 | **PROVED MODULO H-CONS** (numerically verified at order 2) | §6.1 |
| T9 normal-only face lattice does NOT have Γ-limit AQUAL | **STATEMENT FALSE for that family** (measured constant 0.4782959) | §6.2 |
| frozen rate thresholds of criterion 4 (energy/L² order >= 1.6) | **FAIL as frozen** — measured 0.993/1.032; the post-hoc diagnostic identifies mass lumping as the cause and recovers 1.995/1.954 | §7, DEPARTURES D2 |

**Row S10c-disc after this lane: its named residual is GAMMA LIMIT PROVED (scope)** for the frozen class of §2
(boxes Q in R^d, d = 1,2,3; the conforming P1 cell-gradient lattice with A8's f and cell-volume weights; g and rho
Lipschitz; homogeneous Dirichlet data in the offsets), with the variational analysis paper-grade and its finite
dimensional core Lean-certified. The row word S10c-disc -> COMPLETE is Carl's to change; this lane reports only.

Scope caveats, printed and not negotiable: nothing here covers R^3, non-box domains, densities without compact
support, non-conforming lattices with a *proved* (as opposed to numerically verified) consistency statement, L^2
data, or the mu_K != 0 Helmholtz sector. They are named in §8.

## 2. The frozen objects

### 2.1 Continuum functional

Q = prod_{i<d}(0, L_i) ⊂ R^d, |Q| = prod L_i, d ∈ {1,2,3}. a0 > 0, G > 0, c_d := a0^2/(8 pi G).
f := `DRV1.LAT.fB`, f(t) = t^2 - 2t + 2 log(1+t), and Phi(v) := f(|v|/a0) for v in R^d. Data:
g in C^{0,1}(Q-bar; R^d), rho in C^{0,1}(Q-bar) (Lipschitz, uniformly).

  S(u) := int_Q c_d f(|grad u + g|/a0) dx + int_Q rho u dx,   u in H^1_0(Q).

This is form B's static functional with the external potential absorbed into g; its stationary points solve
div(mu(|grad u + g|/a0)(grad u + g)) = 4 pi G rho, mu(x) = x/(1+x) — AQUAL, i.e. exactly `ELV1.D3.formB_stationary3_iff`
and exactly the functional of `SOB1.Box.aqual_existsUnique` (`Saq`), read in the classical H^1_0(Q) representation.
The identification of SOB1's sine-series V with H^1_0(Q) is SOB1's own reading (its T4/T5), quoted here, not re-proved.

### 2.2 The lattice energy family, exactly A8's functional

For h in a sequence h -> 0, let T_h be a conforming partition of Q-bar into closed simplices (or boxes), with
mesh size h := max_K diam K, shape-regular and quasi-uniform with constants (sigma, tau) independent of h; V_h :=
{u in C(Q-bar) : u|_K affine for all K, u = 0 on dQ}; I_h : R^{N_h} -> V_h the nodal interpolant; x_K the
barycentre of K; |p|_h := sum_{K contains p} |K|/(d+1) the dual (barycentric) volume of node p. The lattice energy is

  E_h(u) := sum_{K in T_h} |K| c_d f(|grad(I_h u)|_K + g(x_K)|/a0)  +  sum_p |p|_h rho(p) (I_h u)(p).

This is A8's `latE fB` with index set T_h and
  w_K = |K| c_d > 0,   G_K u = grad(I_h u)|_K / a0  (linear R^{N_h} -> R^d),
  g_K = g(x_K)/a0,     c_p = |p|_h rho(p).

`Poinc` (no nonzero u with all lattice gradients zero) holds for every conforming T_h of a connected Q-bar: all cell
gradients zero make I_h u locally constant, hence constant on Q-bar, hence 0 on dQ. So A8's theorems apply as
printed, for every h (Lean: `family_poinc`, `family_existsUnique`, `family_EL`).

One exactness remark that carries the whole Γ-limit: because grad(I_h u) is *constant on each cell*, the first sum is
not merely a quadrature of the continuum gradient term — it is literally the integral of the piecewise-constant
function x |-> c_d f(|grad(I_h u)(x) + g_h(x)|/a0), i.e. the continuum gradient term of the interpolant, evaluated
exactly. Only the source term is a quadrature (the node-lumped sum above, which is A8's <c,u>).

### 2.3 The comparison families (outside the frozen class)

- **F-A10** (`FROZEN_CRITERIA_A10.md` §1, the record's PROVED-DISCRETE evidence): faces of the axisymmetric
  (R, z >= 0) grid, face field g_f = (n_f, t_f) with n_f the normal difference and t_f the transverse component
  interpolated from the adjacent cell gradients (HLZ1 `Grid.face_fields`), weights w_f = (1/2) A_f d_f.
- **F-N** (A8 R1/R2's own lattice, `drv1_a8_regress.py`'s `energy`, HLZ1's `no_transverse` mode): the same faces
  and weights with t_f = 0.

## 3. What "PROVED (scope)" means here, and what it does not

Three certification levels are used and never mixed:

1. **Lean-certified** (`QW4GL_Lattice.lean`, namespace `QW4.GL`, 29 theorems, axioms exactly
   [propext, Classical.choice, Quot.sound], zero sorry): the profile bounds f <= t^2 and f >= t^2/2 - 2; the
   discrete Poincaré inequality with constant L = N h (independent of h); the h-uniform gradient bound; the
   identification of the family with A8's `latE` and A8's three theorems applied unedited to it. Witnesses for
   the two hypothesis sets: `witness_zero_min` (zero field and zero source make the zero configuration a minimiser,
   for every mesh, so the a-priori bound is attained with bound 0) and `witness_family_existsUnique` (the concrete
   4-cell mesh with h = 1/4, c_d = a0 = 1 has exactly one minimiser, so T1's hypotheses are satisfiable). Build:
   `qw4gl_build.out`, `QW4_GAMMA_LIMIT BUILD OK`, 4 record modules compiled from source with the record's own lake
   folder off the search path, 3/3 twins fail on content, 3/3 controls compile, 4/4 record anchors unchanged
   (SHA-256 before = after), peak child RSS 2982.9 MiB.
2. **Paper-grade, complete proofs below with every hypothesis printed**: T4, T5, T6. Each classical lemma used is
   stated with its hypotheses (L1–L7 in §4); no step is left as an exercise and no step is a named unproved
   theorem of the record.
3. **Numerically verified only**: the production face family's consistency (H-CONS, §6.1), and the two twins of
   §6.2–6.3. These are not Lean statements and are not claimed as theorems.

## 4. The lemmas used (hypotheses printed)

Throughout, Q, S, E_h, I_h are as in §2, d ∈ {1,2,3}, g, rho Lipschitz, and T_h shape-regular and quasi-uniform
with constants independent of h.

**L1 (profile bounds).** For t >= 0: f(t) <= t^2 and t^2/2 - 2 <= f(t); and |f(t) - f(s)| <= 2 max(t,s) |t - s| for
t, s >= 0. Proof: f'(t) = 2t^2/(1+t) in [0, 2t] and nondecreasing, so f is nondecreasing and its difference is
bounded by 2 max(t,s)|t-s|; f(t) <= t^2 follows from log(1+t) <= t, and f(t) - t^2/2 + 2 = (t-2)^2/2 + 2 log(1+t) >= 0.
Lean: `fB_le_sq`, `fB_ge_sq_half` (the two inequalities; the Lipschitz line is the paper form).

**L2 (local Lipschitz continuity of the integral functional).** With F(v) := int_Q c_d f(|v|/a0) dx for
v in L^2(Q; R^d):  |F(v) - F(w)| <= (2 c_d/a0^2) (||v|| + ||w||) ||v - w||,  where ||.|| is the L^2 norm.
Proof: by L1 applied to |v|/a0, |w|/a0, pointwise |f(|v|/a0) - f(|w|/a0)| <= (2/a0^2)(|v|+|w|)|v-w|; then Cauchy-
Schwarz and ||(|v|+|w|)|v-w|| <= (||v||+||w||)||v-w|| (Cauchy-Schwarz in the other factor). Consequently S is
continuous on H^1_0(Q) and Lipschitz on every H^1-bounded set.

**L3 (P1 interpolation error).** For u in C^2(Q-bar) with u = 0 on dQ:
||grad(I_h u) - grad u||_{L^2} <= C_I h ||D^2 u||_{L^2},  C_I depending only on (sigma, tau).
Proof: on each K, grad(I_h u) is the L^2-projection of grad u onto the constants of K (the affine interpolant
reproduces affine functions, so its gradient is the best constant approximation of grad u on K in the L^2 sense);
the Bramble-Hilbert estimate on a shape-regular element gives ||grad u - P_0 grad u||_{L^2(K)} <= C h_K ||D^2u||_{L^2(K)};
sum and use h_K <= h. Also ||I_h u - u||_{L^2} <= C_I' h^2 ||D^2 u||_{L^2} (same argument at order 0).

**L4 (nodal quadrature).** For v in V_h (piecewise affine, zero on dQ) and Lipschitz rho:
| sum_p |p|_h rho(p) v(p) - int_Q rho v dx | <= C_4 h ||grad rho||_inf |Q|^{1/2} ||v||_{L^2},  C_4 depending only
on (sigma, tau). Proof: sum_p |p|_h rho(p)v(p) = sum_K |K| (1/(d+1)) sum_{p in K} rho(p) v(p). Since the barycentric
coordinates of K integrate to |K|/(d+1) and v is affine on K, this equals sum_K int_K I_h(rho v) = int_Q I_h(rho v).
Writing rho_K := rho(x_K), I_h reproduces affine functions, so I_h(rho v) - rho v = I_h((rho - rho_K)v) - (rho - rho_K)v.
The second term is bounded pointwise by h||grad rho||_inf |v(x)|; the first by h||grad rho||_inf max_{p in K}|v(p)|,
and for affine v the element-wise equivalence max_{p in K}|v(p)| <= C |K|^{-1} int_K |v| holds with C from shape
regularity. Hence ||I_h(rho v) - rho v||_{L^1} <= C h ||grad rho||_inf ||v||_{L^1} <= C h ||grad rho||_inf |Q|^{1/2}
||v||_{L^2}. (The point is only that the constant is independent of h; the h-rate is what the Gamma-limit needs.)

**L5 (convex integrand is weakly lower semicontinuous).** phi(v) := int_Q c_d f(|v + g|/a0) dx is convex and
strongly continuous on L^2(Q; R^d); hence for v_n ⇀ v, phi(v) <= liminf phi(v_n).
Proof: strict midpoint convexity of v |-> f(|v|/a0) is A8's `mid_lt`, and midpoint convexity plus continuity gives
convexity (classical); the Nemytskii map v |-> f(|v+g|/a0) is continuous from L^2 to L^1 by L1 (Lipschitz on bounded
sets), so phi is strongly continuous (L2). Convex + strongly continuous implies weakly sequentially lower
semicontinuous: Mazur's lemma gives, for each n, convex combinations of {v_m}_{m>=n} converging strongly to v; convexity
bounds phi(v) by the corresponding convex combination of values, and continuity passes to the limit, giving
phi(v) <= liminf phi(v_n).

**L6 (Poincaré, h-uniform, and the a-priori bound).** For u in H^1_0(Q): ||u||_{L^2} <= C_P ||grad u||_{L^2} with
C_P := min_i L_i (slice argument: u(x) = int_0^{x_i} d_i u(s, x-hat) ds since u vanishes on the face x_i = 0, then
Cauchy-Schwarz). For the lattice: if E_h(u) <= C then ||grad(I_h u)||_{L^2} <= R with R = R(Q, a0, G, ||g||_inf,
||rho||_inf, C) independent of h. Proof: by L1's lower bound,
E_h(u) >= (c_d/(2a0^2)) ||grad(I_h u) + g_h||^2_{L^2} - 2 c_d |Q| - ||rho||_inf |Q|^{1/2} ||I_h u||_{L^2},
where g_h is the piecewise-constant cell-barycentre sample of g with ||g_h|| <= ||g||_inf |Q|^{1/2};
||grad(I_h u) + g_h|| >= ||grad(I_h u)|| - ||g_h|| and ||I_h u|| <= C_P ||grad(I_h u)|| by L6's first line applied to
I_h u in H^1_0(Q). Hence E_h(u) >= alpha X^2 - beta X - gamma with X := ||grad(I_h u)|| and alpha, beta, gamma
independent of h, and E_h(u) <= C bounds X. This is exactly the Lean statement `grad_bound_uniform` in 1-D (where
the discrete L^2 norms are used instead of the continuum ones, which is the sharpest form).

**L7 (uniqueness of the continuum minimiser).** S is strictly convex on H^1_0(Q): for u != v and w = (u+v)/2,
S(w) < (S(u)+S(v))/2. Proof: v |-> f(|v|/a0) is strictly convex (A8's `mid_lt`: strict because the norm is strictly
convex and f is strictly convex and strictly increasing), so the pointwise inequality is strict on the set where
grad u != grad v; integrating gives strict inequality unless grad u = grad v a.e., which forces u = v by L6's
Poincaré inequality. The source term is linear and does not affect strictness.

**L8 (strict convexity upgrades energy convergence to strong gradient convergence; classical).** Let v_n in
L^2(Q;R^d) with v_n ⇀ v, sup_n ||v_n||_{L^2} < infinity, phi(v_n) -> phi(v) with phi as in L5. Then v_n -> v strongly
in L^2. (Standard: strict convexity plus convergence of the integrals forces convergence in measure; boundedness of
||v_n||^2 plus convergence of the integrals then gives strong L^1 convergence of |v_n|^2 by Scheffe's lemma, hence
||v_n|| -> ||v||, which with weak convergence gives strong L^2 convergence.) Used only for T6b; T6 does not need it.

**L9 (Kolmogorov-Riesz compactness criterion, classical, with proof).** A family {w_h} of measurable functions on
R^d with (i) sup_h ||w_h||_{L^2} <= M, (ii) sup_h ||w_h(. + tau) - w_h||_{L^2} <= M |tau| for all tau, and (iii)
supp w_h ⊂ Q-bar, is relatively compact in L^2(Q). Proof of (ii) for the P1 interpolants: for u in H^1_0, extending u
by 0 outside Q, ||u(. + tau) - u||_{L^2(R^d)} <= |tau| ||grad u||_{L^2} (write the difference as an integral of the
directional derivative along tau/|tau| and use Cauchy-Schwarz; the identity holds on C^inf_c and passes to H^1 by
density in the H^1 norm). Combined with (i) this is the Kolmogorov-Riesz(-Frechet) criterion. (Rellich-Kondrachov on
the Lipschitz domain Q is an equivalent route; both are classical and neither is in Mathlib.)

## 5. The Gamma-convergence theorem (paper-grade)

**Theorem A (T4, liminf).** Let h_n -> 0, u_n in R^{N_{h_n}}, sup_n E_{h_n}(u_n) < infinity, I_{h_n} u_n -> u in
L^2(Q). Then S(u) <= liminf_n E_{h_n}(u_n). In particular u in H^1_0(Q).

Proof.
(1) By L6, X_n := ||grad(I_{h_n} u_n)||_{L^2} <= R. Passing to a subsequence, grad(I_{h_n} u_n) ⇀ w in L^2(Q;R^d)
and I_{h_n} u_n -> u in L^2 (the latter is the hypothesis, the former a subsequence of a bounded sequence; L^2 is a
Hilbert space and L^2(Q;R^d) is weakly sequentially compact on bounded sets).
(2) w = grad u and u in H^1_0 (Lemma F of §4 is the argument, written here): for psi in C^1_c(Q;R^d),
int psi . grad(I_h u_h) = - int (div psi) (I_h u_h) -> - int (div psi) u, so w = grad u weakly; and each I_h u_h
vanishes on dQ, so its zero extension is in H^1_0(Q), and the L^2 limit u of a sequence of H^1_0 functions with
bounded H^1 norm is in H^1_0(Q).
(3) The gradient term of E_h is exactly int_Q c_d f(|grad(I_h u_n) + g_{h_n}|/a0) dx with g_{h_n} the
cell-barycentre sample of g, and ||g_{h_n} - g||_{L^2} <= h_n ||grad g||_inf -> 0. Hence
grad(I_h u_n) + g_{h_n} ⇀ grad u + g in L^2, and by L5, liminf of the gradient terms >= int_Q c_d f(|grad u + g|/a0).
(4) The source term: |sum_p |p|_h rho(p) (I_h u_n)(p) - int_Q rho u| <= C_4 h_n ||grad rho||_inf |Q|^{1/2} ||I_h u_n||_{L^2}
+ |int_Q rho (I_h u_n - u)|, by L4; the first term is O(h_n R) and the second tends to 0 by strong L^2 convergence.
(5) Adding (3) and (4): liminf E_{h_n}(u_n) >= S(u). QED.

**Theorem B (T5, recovery / limsup).** For every u in H^1_0(Q) and every sequence h -> 0 there are u_h with
I_h u_h -> u in L^2(Q) and E_h(u_h) -> S(u).

Proof.
(a) Suppose first u in C^inf_c(Q) (which is contained in C^2(Q-bar) with u = 0 near dQ, and is dense in H^1_0(Q)).
Take u_h := the nodal values of u, so I_h u_h = I_h u. Then
E_h(u_h) - S(u) = [E_h(u_h) - S(I_h u)] + [S(I_h u) - S(u)].
The first bracket is the quadrature error of L4 with v = I_h u, bounded by C_4 h||grad rho||_inf |Q|^{1/2}||I_h u||_{L^2}
-> 0 (||I_h u|| is bounded since u is smooth). The second bracket is bounded by L2 applied to the gradient part plus
||rho||_inf |Q|^{1/2}||I_h u - u||_{L^2}, i.e. by (2c_d/a0^2)(||grad I_h u + g|| + ||grad u + g||)||grad(I_h u - u)||
+ ||rho||_inf |Q|^{1/2}||I_h u - u|| -> 0 by L3. So E_h(u_h) -> S(u).
(b) For general u in H^1_0(Q), take u^j in C^inf_c(Q) with ||u^j - u||_{H^1} <= 1/j (density of C^inf_c in H^1_0,
classical). For each j choose h_j so small that the recovery sequence of (a) at scale h_j satisfies
|E_{h_j}(u^j_{h_j}) - S(u^j)| <= 1/j and ||I_{h_j} u^j - u^j||_{L^2} <= 1/j. The diagonal sequence u_{h_j} := u^j_{h_j}
converges to u in L^2 and E_{h_j}(u_{h_j}) -> S(u), using L2 to compare S(u^j) with S(u). QED.
(Note the diagonal argument uses that the h_j are chosen after the u^j, i.e. the recovery sequence may depend on the
whole sequence h -> 0; the frozen statement quantifies "there are u_h", which is what is proved.)

**Theorem C (T6, compactness and minimiser convergence).** (a) Every sequence with sup_h E_h(u_h) < infinity has a
subsequence with I_h u_h convergent in L^2(Q). (b) If u_h minimises E_h and u* is the minimiser of S (which exists
and is unique by L7 plus the direct method), then I_h u_h -> u* in L^2(Q), E_h(u_h) -> S(u*) = min S, and u* is the
unique minimiser. (c) (T6b) grad(I_h u_h) -> grad u* in L^2(Q;R^d) strongly.

Proof. (a) is L6 + L9. (b) Let v_h := I_h u_h. Since u_h minimises E_h, E_h(u_h) <= E_h(recovery_h(u*)) -> S(u*) by
Theorem B, so limsup E_h(u_h) <= S(u*). By (a) every subsequence has a further subsequence converging in L^2 to some
u; Theorem A gives S(u) <= liminf E_h(u_h) <= limsup <= S(u*), so u minimises S, and by L7 u = u*. Since every
cluster point is u*, the full sequence converges to u*. The energy converges because S(u*) <= liminf <= limsup
<= S(u*). (c) The gradient term of E_h converges to int f(|grad u* + g|) (quadrature as in Theorem A step 3 plus
energy convergence and the source term's convergence), grad v_h ⇀ grad u*, and L8 upgrades this to strong
convergence. QED.

**Existence of u*** (needed in Theorem C and used above): S is coercive on H^1_0 (L6 + L1: S(u) >=
(c_d/2a0^2)||grad u||^2 - beta||grad u|| - gamma), convex and strongly continuous (L2, L5), so a minimising sequence
is H^1-bounded, has a weakly convergent subsequence, and S is weakly lower semicontinuous (L5), giving a minimiser;
uniqueness is L7. On a box Q this is exactly `SOB1.Box.aqual_existsUnique`; the direct-method proof is quoted here
because SOB1's statement is in the sine-series representation.

**Consequence (the row's residual).** Theorems A + B + C are precisely Gamma-convergence of E_h to S together with
the variational convergence of minimisers: the Gamma-limit of the lattice family is AQUAL, and the minimisers
converge with their energies. S10c-disc's named residual is discharged for the frozen class.

## 6. The record's actual discretisations (numeric, not theorem)

The numbers below are readings, printed by the rerunnable scripts `qw4gl_face.py` (part 2) and `qw4gl_1d.py`
(part 1); each line of the `.out` files carries its grid and its hypothesis set.

### 6.1 T8 — the production face lattice of A10 has Gamma-limit constant exactly 1

Family F-A10 on a uniform axisymmetric (R,z) box [0,1]^2, phi = sin(pi R) sin(pi z) (Dirichlet on all four sides),
lattice units a0 = 1, c_d = 1, weights w_f = (1/2) A_f d_f, face field (n_f, t_f) with HLZ1's linear transverse
interpolation. Continuum S = 9.140543976113e+00. Measured ratio R_h = E_h/S:

| n | 16 | 32 | 64 | 128 | 256 |
|---|---|---|---|---|---|
| R_h | 0.982519830 | 0.995880671 | 0.999005398 | 0.999755938 | 0.999939567 |
| \|R_h - 1\| | 1.748e-02 | 4.119e-03 | 9.946e-04 | 2.441e-04 | 6.043e-05 |

The ratio tends to 1 (order ~2 in h). So (i) HLZ1's transverse interpolation is a *consistent* approximation of the
tangential derivative, and (ii) the factor 1/2 per orientation in A10's weights is exactly right: dropping it gives
2, not 1 (below).

Hypothesis **H-CONS** (printed; needed to carry Theorem A/B/C from the P1 family to F-A10, and NOT proved here):
let (u_h) be a sequence of A10 configurations with sup_h E^{A10}_h(u_h) < infinity and I_h u_h -> u in L^2. Then
(i) the face field g_f(u_h) = (n_f, t_f)(u_h) has a weakly convergent subsequence, in the L^2 space weighted by the
face measure A_f d_f, with limit grad u; (ii) the weighted face sum sum_f w_f |g_f|^2 is two-sidedly equivalent to
||grad u_h||^2_{L^2} with h-independent constants; (iii) the transverse interpolation is exact on affine fields and
Lipschitz in u in the face-weighted norm. Under H-CONS the argument of Theorem A goes through with face fields in
place of cell gradients, and the source term is the cell-mass sum (not a nodal quadrature, so L4 is replaced by the
matching cell-mass estimate). H-CONS is verified numerically at order 2 by the table above, not proved.

### 6.2 T9 — the normal-only family does NOT converge to AQUAL (statement false for it)

Same grid, same weights, t_f = 0 — this is A8's R1/R2 regression energy (`drv1_a8_regress.py`'s `energy`, HLZ1's
`no_transverse`). Measured ratio 0.476464091, 0.477842245, 0.478187787, 0.478274237, 0.478295853 for
n = 16,32,64,128,256, against the anisotropic prediction
R_aniso = (1/2) int [f(|d_R phi|) + f(|d_z phi|)] / int f(|grad phi|) = 0.478303059 (the last difference is 7.2e-6).
So this family's Gamma-limit is (1/2) int [f(|d_R u|) + f(|d_z u|)], not int f(|grad u|): the identification
"this lattice -> AQUAL" is **FALSE** for it, by an O(1) margin (|R_h - 1| = 0.522).

Consequence for the record, stated plainly: A8's `formB_lattice_existsUnique`/`formB_lattice_EL` hold for *any* linear
G_K, so they hold for both families; but A8's R1/R2 *regression energy* is the normal-only one, and its continuum
limit is not AQUAL. The row's PROVED-DISCRETE evidence is A10's variational solver, which minimises the full face
field (F-A10), and that is the family whose Gamma-limit is AQUAL (6.1). The two must not be conflated; this is
DEPARTURES D4.

### 6.3 W3 — the doubled face weight is caught by the recovery half

Family F-A10 with w_f = A_f d_f instead of (1/2) A_f d_f: measured ratio 1.965039660, 1.991761342, 1.998010795,
1.999511875, 1.999879135 (n = 16..256). The Gamma-limit constant is 2, so E_h(any recovery sequence) -> 2 S and the
limsup inequality E_h(u_h) <= S(u) fails by S > 0. Caught as required.

## 7. The 1-D readings and the one frozen threshold that failed

Setting: Q = (0,1), a0 = 1, c_d = 1, g = 1, rho = 1 + x^2, Dirichlet u(1) = 0; reference at N_ref = 16384.
Lattice minimisers by damped Newton with the exact tridiagonal Hessian (script `qw4gl_1d.py`).

| N | E_h | E_h - S(u_ref) | nodal L2 err | gradient L2 err |
|---|---|---|---|---|
| 8 | 2.906604543945e-01 | +1.95e-02 | 3.05e-02 | 5.78e-02 |
| 64 | 2.736545259304e-01 | +2.55e-03 | 3.52e-03 | 8.38e-03 |
| 512 | 2.714255968543e-01 | +3.20e-04 | 4.24e-04 | 1.13e-03 |
| 2048 | 2.711852907687e-01 | +8.02e-05 | 9.55e-05 | 2.69e-04 |

S(u_ref) = 2.711051238596e-01. Measured orders (log-log fit, N = 8..2048): energy 0.993, nodal L2 1.032, gradient
0.964. The energies converge monotonically from above and the minimisers converge; T5/T6's statements hold.

**The frozen rate thresholds (criterion 4: energy and nodal L2 orders >= 1.6) are FAILED** (0.993 and 1.032). This is
a miscalibrated prediction, not a failure of any statement: the frozen family's source term is the node-lumped sum
(A8's <c,u>), and mass lumping costs one order of accuracy in both the solution and the energy. The post-hoc
diagnostic B2 (`qw4gl_1d.py` §B2, added after B1 was run — flagged as post-hoc) repeats the whole computation with a
consistent source (the exact integral of rho u_h instead of the lumped sum): the measured orders become energy 1.995,
nodal L2 1.954, gradient 1.007, i.e. exactly the textbook P1 rates and exactly the frozen thresholds. The cause is
therefore identified, the theorem is unaffected (Gamma-convergence is rate-free), and the failure is recorded in
DEPARTURES D2 rather than repaired after the fact.

Affine data (T7, criterion 3.T7): with u(x) = p(x-1), p = 1, g = 1, rho = 0, E_h equals c_d f(|p+g|/a0) =
2.197224577336220e+00 to relative 0 at N <= 64 and to 2.0e-16 at N >= 128, for every h — the recovery sequence is
exact on the affine subclass, as A8's offset bookkeeping suggests (the Dirichlet data live in the offsets).

T4 stress: over 30 admissible sequences (affine minimiser plus the perturbation a_h (-1)^j, a_h from 0 up to h^{1/4},
N = 16..512), min(E_h - S(u_ref)) = +3.209089e-04 >= -1e-10; every admissible sequence satisfies the liminf inequality,
with equality approached only as a_h -> 0.

## 8. The twins (predictions written in the scripts before the run)

| twin | prediction | reading |
|---|---|---|
| W1 sign-flipped lattice energy E^- = -E | liminf FAILS: E^-_h - S -> -infinity along an admissible sequence | E^-_h - S = -2.19e+02 ... -4.59e+04 for N = 16..512 while the L2 distance to u_ref decreases; divergence ratio 2.892, 2.865, 2.850 per doubling against the predicted 2^1.5 = 2.828. Caught. Control (unflipped) satisfies the liminf at every h. |
| W2a oscillatory candidate converging to the minimiser (amplitude h^{1/4}) | not a recovery sequence: E_h - S >= 1 and -> +infinity | E_h - S = +2.19e+02 ... +4.59e+04. Caught. |
| W2b candidate converging to the non-minimiser u_dag = u_ref + 0.05 sin(pi x) | E_h - S -> Delta = S(u_dag) - S(u_ref) = 7.242724e-03 > 0 | E_h - S = 1.76e-02 ... 7.56e-03, with \|deficit - Delta\| = 3.21e-04 at N = 512 (the O(h) lattice bias, which vanishes). Caught. |
| W3 doubled face weight (2-D) | recovery FAILS, constant 2 | ratio -> 1.999879135. Caught. |
| W4 normal-only face field (2-D) | ratio -> R_aniso != 1 | ratio -> 0.478295853 vs 0.478303059; \|R-1\| = 0.522. Caught. |
| Lean M1 Poincaré without the Dirichlet node | FALSE (constant vector) | twin fails to compile at the missing bound u_N^2 <= 0; control compiles |
| Lean M2 gradient bound with the growth deleted | FALSE (E(u) = E(0) for all u when rho = 0) | twin fails; control compiles |
| Lean M3 gradient bound with f -> -f | FALSE (energy unbounded below along a sawtooth) | twin fails; control compiles |

Controls: every Python control line PASSes on the same data (printed inline in the `.out` files); every Lean control
compiles with exit 0 (3/3, `qw4gl_twins.out`).

## 9. Exact open steps, named (not attempted or not closed)

- **O1 (R^3, non-box domains).** The Gamma-limit proof uses exactly two domain facts: C_P < infinity (Poincaré on
  H^1_0(Q)) and L9's compactness. On R^3 neither holds; the correct statement needs a renormalised functional and a
  weighted/Orlicz-space compactness argument. Nothing here touches it.
- **O2 (non-conforming lattices).** For a finite-volume face lattice the discrete functions are not in H^1_0(Q), so
  L6's h-uniform Poincaré and L9's compactness must be proved on the lattice itself, and the identification of the
  weak limit needs the face-to-cell reconstruction to be consistent. For F-A10 this is exactly hypothesis H-CONS,
  verified numerically at order 2 (§6.1) but not proved.
- **O3 (data beyond Lipschitz).** For g, rho in L^2 the lattice must use cell averages instead of point values, and
  L4 must be replaced by an L^2 quadrature estimate; the Gamma-limit is then stable by L2's uniform perturbation
  estimate, but this is not written out here.
- **O4 (strong-form regularity).** Nothing here makes the minimiser C^1 or C^2; that is S2b's residual
  (`SOB1.Box.formB_C1_of_lieberman` modulo Lieberman 1991 Thm 1.7), untouched.
- **O5 (mu_K != 0).** A13's scope statement covers the static sector: every statement above is the mu_K = 0 sector of
  (A)'s weak limit. The Helmholtz sector's Gamma-limit is not addressed.
- **O6 (Lean stretch target T7).** The affine-exactness theorem (`affine_exact`) was frozen as a Lean stretch target
  and was not built: with homogeneous Dirichlet data at node N, affine data must be written as p(x - L) (so that the
  last node vanishes), and the statement is then a finite-sum identity `sum_j h c_d f(|p+g|/a0) = L c_d f(|p+g|/a0)`.
  The identity is verified numerically to 2e-16 (§7) and is elementary, but the Lean proof is not in this build:
  reported as NOT BUILT, not as proved.
- **O7 (the rate thresholds).** The frozen prediction of second-order energy and L2 convergence is wrong for the
  node-lumped family (measured 0.993, 1.032); the diagnostic recovers 1.995, 1.954 with a consistent source. A rate
  theorem (with the lumping constant) is not proved here.

## 10. Files

- `FROZEN_CRITERIA.md` (committed alone first, `31c937044c`).
- `REPORT.md` (this file).
- `QW4GL_Lattice.lean` — 29 theorems, namespace `QW4.GL`.
- `twins/GL_M1_drop_dirichlet.lean`, `twins/GL_M2_no_growth.lean`, `twins/GL_M3_sign_flip.lean` and
  `twins/controls/*_control.lean`.
- `qw4gl_1d.py` + `qw4gl_1d.out`, `qw4gl_face.py` + `qw4gl_face.out`.
- `build_qw4gl.py` + `qw4gl_build.out`, `qw4gl_axioms.out`, `qw4gl_twins.out`, `qw4gl_anchors.out`.
- `QW4_GAMMA_LIMIT_results.json`, `DEPARTURES.md`, `SOURCES.md`.

Rerun: `python3 qw4gl_1d.py` (11 s), `python3 qw4gl_face.py` (0.2 s),
`python3 build_qw4gl.py <empty folder outside the repo>` (42 s).

## 11. What the next wave can pick up

1. Prove H-CONS for HLZ1's transverse interpolation (a face-to-cell consistency estimate) to move T8 from PROVED
   MODULO H-CONS to PROVED.
2. Carry the same theorem to F-A10's actual stretched axisymmetric grids (the geometry enters only through L4's
   quadrature constant and L6's Poincaré constant).
3. Prove the rate theorem for the node-lumped family and the second-order theorem for the consistent source, with the
   lumping constant identified.
4. The R^3 renormalised version (O1), which is where SOB1's remaining residual (its A7/A8) also lives.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
