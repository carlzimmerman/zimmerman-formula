# DRV1 addendum A4 — QUMOND's second solve by a monopole split (frozen criteria, 2026-12-10)

Committed ALONE, before any A4 Lean module, script or number. Base: `FROZEN_CRITERIA_A3.md` (562d0d9347) and the A3
RESULT (391549363c: Newtonian potential, Poisson, decaying uniqueness, `phantomV` bounds in `DRV1/Newton.lean`).
Departures go in `DEPARTURES.md` under "A4". Carl's decision (2026-12-10). Information only; adopts nothing; changes
no gate word. kappa = 1/2 and 5.41 FITTED.

## 1. The route, and two corrections recorded before any proof

Route (as requested): V = nu(|g_N|/a0) g_N; split V = V_0 + W with V_0 = nu(|g_0|/a0) g_0 built from the monopole
Newtonian field g_0 (same mass, centred at the centre of mass); V_0 is radial, hence exactly a gradient, with a
closed-form log-growing potential; W decays fast enough for a Newtonian-potential solve; Phi = Phi_0 + Phi_W.

Corrections, written before any proof:
- C1. s_rest = div W/(4 pi G) is not the zero-monopole (angle-averaged-out) part of s: nu is nonlinear, so the angle
  average of s differs from div V_0/(4 pi G). What the route needs is the decay of W, which is what A4 scores.
- C2. A3's Newton-potential theorem does not apply to s_rest directly: A3 needs a C^2 compactly supported density;
  s_rest is not compactly supported, and V is only Holder-1/2 at interior field nulls of g_N (e.g. a disc's centre),
  where s_rest ~ |x - x_null|^(-1/2) (integrable, not continuous). ELV1's null results concern AQUAL's variational
  equation, not this regularity.

## 2. Targets (E3 = EuclideanSpace R (Fin 3))

- Q1 monopole: (a) a radial field f(|x|) x/|x| is the gradient of F(|x|) when F' = f (x != 0), so V_0 needs no
  projection; (b) closed form outside the support: Phi_0(r) = -GM/(2r) - sqrt(A + B r^2)/r + sqrt(B) arsinh(r
  sqrt(B/A)), A = (GM)^2/4, B = a0 G M, has Phi_0'(r) = nu(GM/(a0 r^2)) GM/r^2; (c) log growth:
  Phi_0(r) - sqrt(a0 G M) log r tends to a finite limit.
- Q2 the nonlinear map: for g != 0, |V(g) - V(h)| <= (1 + 2 sqrt(a0/|g|)) |g - h| (all h).
- Q3 multipole: for rho continuous with support in the closed ball of radius R, mass M and centre of mass 0, the field
  g_N(x) = -G integral rho(y) (x - y)/|x - y|^3 dy satisfies |g_N(x) + G M x/|x|^3| <= C G (integral |rho|) R^2/|x|^4
  for |x| >= 2R (explicit C).
- Q4 remainder decay: |V(g_N(x)) - V(g_pm(x))| = O(|x|^-3), g_pm the point-mass field, with explicit constants.
- Q5 uniqueness in the growth class: two C^2 potentials with equal lap3 whose difference tends to 0 at infinity are
  equal (A3's maximum principle).

Residuals named in advance (expected to stay open): R1 div W = O(|x|^-4) (second-order multipole plus the
derivative of V); R2 a Newton-potential theorem for C^1 / Holder, non-compactly supported sources (A3 needs C^2
compact support); R3 interior field nulls (C2); R4 the identity g_N = -grad u (A3's potential) outside the support.

## 3. Words

S10c-disc moves to PROVED only if Q1-Q5 and R1-R4 all close; otherwise PROVED (PARTIAL) with the residual restated.

## 4. MUTATE and hygiene

MUTATE M1: drop the monopole split in Q4 (bound |V(g_N)| alone by the same O(|x|^-3)). Predicted: Q4's theorem
fails. M2: drop the centre-of-mass hypothesis in Q3. Predicted: Q3's theorem and its users fail. Full predicted sets
in the script before the first run. As A3: LEAN_NUM_THREADS=2, peak RSS under 6 GB, `#print axioms` only Lean's
three, no `sorry`; error or sorryAx dependence counts as fail.
