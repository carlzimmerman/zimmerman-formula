# DRV1 addendum A5 — finishing QUMOND's second solve (frozen criteria, 2026-12-10)

Committed ALONE, before any A5 Lean module, script or number. Base: A3 (`DRV1/Newton.lean`, 391549363c) and A4
(`DRV1/Split.lean`, 66862d6e37). Departures go in `DEPARTURES.md` under "A5". Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED.

## 1. Corrections recorded before any proof

- C1. Decay is not what blocks the solve. A4's W = V(g_N) - V(g_pm) is a vector field with |W| = O(|x|^-3); the
  scalar source is div W = O(|x|^-4) (the requested route 1 is A4's residual R1). Neither order is borderline for
  existence: the vector-form potential Phi_W(x) = (1/(4 pi)) integral W(y).(x - y)/|x - y|^3 dy converges absolutely
  when |W| = O(|y|^-3) (integrand O(|y|^-5) far out), and a scalar source O(|y|^-3) already has an absolutely
  convergent Newton potential (integral r^-3 r^-1 r^2 dr < infinity). What diverges logarithmically at r^-3 is the
  total charge integral |s|, which governs the potential's decay rate, not its existence. Route 2 (conditional
  convergence via the zero monopole) is therefore not needed for existence; the zero monopole matters for decay (Z2).
- C2. The point-mass split is singular at x = 0 (g_pm and Phi0 ~ 1/|x|); W carries the opposite singularity. A
  global statement must use the split only outside a ball, or a smooth monopole.
- C3. A classical (C^2 everywhere) second solve does not exist. For rho >= 0 with M > 0 the Newtonian potential u
  attains its minimum, so g_N has a null; near a nondegenerate null V = nu(|g_N|/a0) g_N grows like
  sqrt(a0 |x - x0|), so the phantom potential's gradient is not Lipschitz there and div V ~ |x - x0|^(-1/2).
  The second solve must be read weakly (or classically off the null set).

## 2. Targets (E3 = EuclideanSpace R (Fin 3))

- Z1 NO-GO (C3, Lean): no Phi with ContDiffAt R 2 Phi 0 has gradient
  V(-c x) (c > 0, the isotropic linear null of the spherical spine) at every x != 0.
- Z2 zero-monopole decay: rho continuous, compact support, integral rho = 0 implies |x| u(x) -> 0 (with nonzero
  mass |x| u(x) -> -G M, A3's regression R4).
- Z3 potential exists: for W continuous with |W(y)| <= C (1 + |y|)^-3 the integrand of Phi_W is integrable at every x.
- Z4 weak equation: integral Phi_W lap psi = -(integral W . grad psi) for psi C^3 with compact support.
- Z5 nulls are bounded: with A4's hypotheses, g_N(x) != 0 for |x| >= 2R and |x|^2 > 603 |G| (int |rho|) R^2/(G M).

## 3. Words

The second solve is CLOSED in the weak sense if Z3 and Z4 close (Z1 shows the classical sense is impossible).
S10c-disc keeps its other residuals (AQUAL existence; densities without compact support), so it stays PROVED
(PARTIAL) in any case, with the residual restated.

## 4. MUTATE and hygiene

MUTATE M1: drop the zero-monopole hypothesis in Z2 (a source with nonzero monopole). Predicted: Z2's theorem fails.
M2: in Z1 replace the null field V(-c x) by the linear field -c x (which is a C^2 gradient). Predicted: Z1 fails.
Full predicted sets in the script before the first run. As A3/A4: LEAN_NUM_THREADS=2, peak RSS under 6 GB,
`#print axioms` only Lean's three, no `sorry`; error or sorryAx dependence counts as fail.
