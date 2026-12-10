# DRV1 addendum A6 — the QUMOND assembly (frozen criteria, 2026-12-10)

Committed ALONE, before any A6 Lean module, script or number. Base: A3 (`DRV1/Newton.lean`), A4 (`DRV1/Split.lean`),
A5 (`DRV1/Solve2.lean`, 9de487b8cf). Departures go in `DEPARTURES.md` under "A6". Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED.

## 1. Corrections recorded before any proof

- C1. The vector field V(g_N) = nu(|g_N|/a0) g_N is continuous everywhere, nulls included (A3 `phantomV_continuous`,
  once g_N is continuous). The |x - x0|^(-1/2) behaviour at a null belongs to its divergence, which the weak form
  never evaluates. So no isolated or non-degenerate null hypothesis is needed.
- C2. A4's W = V(g_N) - V(g_pm) is singular only at x = 0, through the point-mass monopole (V(g_pm) ~ G M/|x|^2,
  whose divergence carries a point charge), not at the nulls of g_N. Replacing g_pm by the uniform-ball monopole
  g_s(x) = -G M x / max(R, |x|)^3 (continuous, equal to g_pm for |x| >= R) makes W' = V(g_N) - V(g_s) continuous
  with A4's tail, so A5's weak lemma applies as it stands; the requested L^1_loc generalization is not needed.
- C3. The action's own 3-D field equation (S2b, ELV1) is AQUAL's div(mu(|grad phi|/a0) grad phi) = 4 pi G rho.
  QUMOND's two-step solve is a different field equation; the two agree only under symmetry (slab, cylinder, sphere;
  S10c-disc (a)(b)). Closing QUMOND therefore cannot close S10c-disc's existence for the action's equation.

## 2. Targets (rho continuous, support in the closed R-ball, R > 0, centre of mass 0, G M > 0, a0 > 0)

- Y1 g_N is continuous on R^3, hence the QUMOND source field V(g_N) is continuous (the regularity the card uses).
- Y2 W' is continuous and |W'(y)| <= C/(1 + |y|)^3 for every y (some C).
- Y3 Phi_s(x) = integral_0^|x| |V(g_s(s e))| ds is differentiable everywhere with fderiv Phi_s x v = -<V(g_s x), v>
  (x = 0 included), and C^1.
- Y4 integral Phi_s lap psi = integral grad psi . V(g_s) for psi C^3 with compact support.
- Y5 P = Phi_W' - Phi_s satisfies integral P lap psi = -integral grad psi . V(g_N) for every such psi: QUMOND's
  second solve lap P = div V(g_N) holds weakly (Phi_QUMOND = -P).

## 3. Words

QUMOND's second solve is CLOSED (weak; compactly supported continuous rho, centre of mass at 0) if Y1-Y5 close.
By C3, S10c-disc stays PROVED (PARTIAL) in any case, its residual restated as 3-D existence for the action's
(AQUAL) equation and densities without compact support; the spine is then not COMPLETE.

## 4. MUTATE and hygiene

M1: the point-mass monopole g_pm in place of g_s in Y2's continuity (a W with an |x|^-2 singularity at 0).
Predicted: the Y2 continuity theorem and its users fail. M2: drop the centre-of-mass hypothesis in Y2's decay.
Predicted: Y2's bound and its users fail. Full predicted sets in the script before the first run. As before:
LEAN_NUM_THREADS=2, peak RSS under 6 GB, `#print axioms` only Lean's three, no `sorry`.
