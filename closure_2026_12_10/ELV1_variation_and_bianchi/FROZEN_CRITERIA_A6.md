# ELV1 addendum A6 — FROZEN CRITERIA: what "healthy" can mean for the galaxy medium on R^3

Carl's decision (2026-12-11): keep pushing; Lean certifies. Information only: this adopts nothing and changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED. Committed alone, before any A6 Lean, script or build.

## Why

A4 proved in Lean (`galaxy_hardy_fails`) that no inequality int_{r<=1} psi^2 <= C int G grad psi . grad psi holds on
R^3 for the galaxy medium. The far field falls like G <= 2k/(a0 r), so the unit ball has zero capacity. A global
weighted Hardy inequality, and with it a global Morawetz estimate of A3's form, is therefore not the right statement
of S14b for the galaxy on R^3. A6 states and tests what can hold instead.

Facts read before freezing (not results of A6):
- Energy conservation on a window (`energy_conservedW`, A5) asks for C^1 coefficients K, G. The record's galaxy
  medium `galG` (A4) is built from form B's flux `Jv`, which the record proves C^1 (`Jv_contDiff`), so `galG` is
  continuous (`continuous_galG`) but not proved C^1. At the centre, where grad Phi_0 = 0, the linearised medium
  behaves like |x| and is not differentiable. The classical wave equation there needs the weak form.
- A5's witness solves the Minkowski equation for every t < 1, not only on (-1, 1).

## Item 1: the strongest health statement, and (d) no growing mode

Candidates (a)-(d) from the request. The statement A6 aims for is (a) + (d) + (b) on the exterior, with (c) reported
per medium. (d) is the meaning of "healthy" used for S14b.

Let m(t) = int psi(t, y)^2 dy and E(t) the record's energy (`energy K G psi t`).

| id | statement |
|---|---|
| D-a | **Growth bound from conservation and coercivity.** For K continuous with K >= k0 > 0, G continuous and positive semidefinite, psi C^2 with a compact Ks holding its support for t in (-1, T+1), and E(t) = E(0) on (-1, T+1) (the conservation premise), for every eps > 0 and t in [0, T]: m(t) <= (m(0) + 2 E(0)/(k0 eps^2)) exp(eps t). No differentiability of G is used. |
| D-b | The same with the conservation premise replaced by: K, G C^1, time-independent, G symmetric, and K psi_tt = div(G grad psi) on (-1, T+1) (through `energy_conservedW`). |
| D-c | **No exponential growth.** Under D-b, for lambda > 0 and c > 0: if c exp(lambda t) <= m(t) for every t in [0, T], then T <= 2 M/(c lambda), with M = m(0) + 8 E(0)/(k0 lambda^2). Growth at any exponential rate can last only a time fixed by the initial data. |
| D-w | **Witness for every T.** For A, B > 0 and every T >= 0, A5's wave shifted in time, psi_T(t, x) = psiW(t - T, x), is in D-b's class on (-1, T+1) for the Minkowski medium K = A, G = B I (k0 = A), and psi_T is not 0. Needs: A5's support lemma for t in (-T-1, 1) and the time-translation rule for `pdi`. |

Word for item 1: **NO GROWING MODE PROVED (scope)** if D-a to D-w compile. The scope names the media: every C^1
medium with K >= k0 > 0 and G >= 0 through D-b; the galaxy medium through D-a only, given conservation, which for the
record's `galG` is OPEN at the centre (step: the energy identity for a medium that is only Lipschitz at r = 0, i.e.
the weak form). **OPEN (step)** if D-a or D-b does not compile; **FAILS (Lean no-go)** only with a Lean
counterexample.

## Item 2: (b) exterior logarithmic Hardy, and (c)

Let s = |x|^2, r = sqrt s, rho > 0, and ext(rho) = {x : rho^2 < |x|^2} (open). For the galaxy medium (a0, k, R0 > 0),
let g1 = k/((1 + R0^2/rho^2)(a0 + k/(2 R0))).

| id | statement |
|---|---|
| X-a | On ext(rho), w_gal >= g1/r (from g = k r/(R0^2 + r^2) >= k/((1 + R0^2/rho^2) r) and g <= k/(2 R0)). |
| X-b | The field F(x) = -g1 x/(log(s/rho^2) s r) is C^1 on ext(rho), with div F = 2 g1/(log(s/rho^2)^2 s r) and \|F\|^2 = (g1/r) * Q, Q = g1/(log(s/rho^2)^2 s r). |
| X-c | **H-ext (galaxy, exterior).** For psi C^1 with compact support inside ext(rho): int g1 psi^2/(4 r^3 log(r/rho)^2) <= int G_gal grad psi . grad psi. This is the critical two-dimensional Hardy inequality the 1/r medium allows (A4's `hardy_field_medium` with X-a, X-b). |
| X-w | Witness: a non-zero C^1 psi with compact support inside ext(rho) (a radial bump in 2 rho^2 < s < 3 rho^2). |

(c), local energy decay on bounded regions with no global decay claimed:
- uniform host: follows from item 3 (the Morawetz bulk controls the local energy integrated in time) if item 3 is
  proved;
- galaxy: expected **OPEN (step: a variable-medium Morawetz multiplier whose bulk is >= 0 for G_gal, the anisotropic
  medium with different radial and tangential stiffness; and energy conservation at the centre)**. A4's no-go rules
  out only a global estimate with A3's Hardy term, not local decay.

Words for item 2: **EXTERIOR LOG-HARDY PROVED (galaxy, support in r > rho)** if X-a to X-w compile, else OPEN (step);
for (c): **LOCAL ENERGY DECAY PROVED (scope)** or **OPEN (step)** per medium.

## Item 3: integrated Morawetz for the uniform host

Uniform host: constant K > 0 and constant symmetric positive definite G. Take M invertible with G = M M^T and the
change of variables x = M y: phi(t, y) = psi(t, M y).

| id | statement |
|---|---|
| U-a | Chain rule for a linear map L of R^4: d_mu(psi o L)(z) = sum_nu (L e_mu)_nu (d_nu psi)(L z), and the same twice for C^2 psi. |
| U-b | If psi solves K psi_tt = div(G grad psi) with constant G = M M^T on (-1, T+1), then phi solves K phi_tt = Laplacian phi there (Minkowski, A = K, B = 1). Conversely, phi Minkowski gives psi = phi o (t, M^{-1} x) a host solution. |
| U-c | The window class carries over: Ks for psi gives the compact M^{-1} Ks for phi. |
| U-d | Energy: the Minkowski energy density of phi at (t, y) equals the host energy density of psi at (t, M y), and E_Mink(phi)(t) = \|det M\|^{-1} E_host(psi)(t) (linear change of variables in the integral). |
| U-e | **MORAWETZ FOR THE HOST.** For K, R > 0, M invertible, G = M M^T, and psi in the host window class: int_0^T int bulk(K, 1, aN R, bN R)(phi)(t, y) dy dt <= 2 max(2, 5K) \|det M\|^{-1} E_host(psi)(0). The bulk is in the adapted coordinates y = M^{-1} x. |
| U-f | Every symmetric positive definite G has such an M (Mathlib's square root / star factorisation). |
| U-w | Witness: for every invertible M and K > 0, psi(t, x) = psiW(t, M^{-1} x) (A5's wave with c = sqrt(1/K)) is a non-zero member of the host window class at T = 0 for G = M M^T. |

Word for item 3: **MORAWETZ PROVED (uniform host, window class, WITNESSED)** if U-a to U-w compile; **MORAWETZ
PROVED (uniform host given G = M M^T; U-f OPEN)** if only U-f fails; else **OPEN (step)**, naming the first step.

## Checks

- Standard axioms only ([propext, Classical.choice, Quot.sound] or fewer) and zero sorry in every A6 module
  (`elv1_a6_axioms.lean/.out`).
- `lake build ELV1` exit 0, peak RSS at most 6 GB (`elv1_a6_build.out`). `lakefile.toml` re-read before any edit;
  no edit expected (the ELV1 library globs its modules through the root file).
- Every `ContDiff` in A6 at a finite level or `∞`, never `⊤` (analytic in the pinned Mathlib).
- Twins (case-distinct names, each with a control that must compile):

  | tag | files | mutation |
  |---|---|---|
  | M-G1 | `elv1_mg1_*` | D-a with the conservation premise removed, proof kept |
  | M-G2 | `elv1_mg2_*` | D-a with 2 E(0)/(k0 eps^2) replaced by 2 E(0)/(k0 eps), proof kept |
  | M-X1 | `elv1_mx1_*` | X-c with 4 r^3 replaced by 2 r^3 in the weight, proof kept |
  | M-X2 | `elv1_mx2_*` | X-c with the support asked only inside R^3 (not ext(rho)), proof kept |
  | M-U1 | `elv1_mu1_*` | U-b with G = M^T M in place of M M^T, proof kept |
  | M-U2 | `elv1_mu2_*` | U-d without the factor \|det M\|^{-1}, proof kept |

## Deliverables

`RESULT_A6.md`; `ELV1_SPINE_PATCH_7.md` (written, not applied); DEPARTURES D33+; handover note and memory.

## Limits

All statements are classical (C^2 solutions, compact support on a window). Existence of solutions for the galaxy
medium is not proved in Lean, so no galaxy-medium wave is exhibited; the witnesses are in the Minkowski and uniform
host media. The galaxy medium is the record's `galG` (form B linearised about SOB1 A7's monopole), not re-derived. A
proof in Lean is not evidence about nature.
