"""TKB1 B1: mode count. A planar screen of side L0 = c^2/a0 holds exactly N 2-D modes with k^2 <= alpha Lambda
(alpha = 1: sqrt(Lambda); alpha = 1/3: H/c). Weyl term, boundary term, exact Dirichlet / Neumann / periodic staircases,
and the threshold variant. FROZEN_CRITERIA.md section 3, B1.

Run: python3 verify_b1_mode_count.py   (--mutate plants an error and must exit non-zero)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import math
import sympy as sp
from tkb1_common import pi, MUTATE, check, finish, pi_weight, kappa_from_X, known_answers, KAPPA_RANGE, DECOYS

known_answers()

X, N, alpha = sp.symbols("X N alpha", positive=True)
# Weyl area term on a square of side L0 = 1/sqrt(X Lambda), Lambda = 1:  N = alpha / (4 pi X)
Xw = sp.solve(sp.Eq(alpha / (4 * pi * X), N), X)[0]
kap = sp.simplify(kappa_from_X(Xw))
print("\nB1 Weyl area term: X =", Xw, " kappa =", kap, " weight", pi_weight(Xw)[0])
check("B1 Weyl: kappa = sqrt(2 alpha / N)", sp.simplify(kap - sp.sqrt(2 * alpha / N)) == 0)
Nneed = {a: sp.solve(sp.Eq(kap.subs(alpha, a), sp.Rational(1, 2)), N)[0] for a in (sp.Integer(1), sp.Rational(1, 3))}
print("  N needed for kappa = 1/2:", {str(a): str(v) for a, v in Nneed.items()})
check("B1 Weyl: alpha = 1 needs N = 8; alpha = 1/3 needs N = 8/3 (not an integer)",
      Nneed[1] == 8 and Nneed[sp.Rational(1, 3)] == sp.Rational(8, 3))

print("\n  Weyl menu kappa = sqrt(2 alpha / N), integers N with kappa in [0.32, 0.68]:")
menu = {}
for a in (1.0, 1.0 / 3):
    vals = [(Nn, math.sqrt(2 * a / Nn)) for Nn in range(1, 40)]
    inr = [(Nn, round(k, 4)) for Nn, k in vals if KAPPA_RANGE[0] <= k <= KAPPA_RANGE[1]]
    menu[a] = inr
    print(f"    alpha = {a:.4f}: {len(inr)} values in range: {inr}")
check("B1 Weyl menu: alpha = 1 has 15 integer N in range (N = 5..19)", [n for n, _ in menu[1.0]] == list(range(5, 20)))
check("B1 Weyl menu: alpha = 1/3 has N = 2..6 in range and none equal to 1/2", [n for n, _ in menu[1.0 / 3]] == [2, 3, 4, 5, 6])

# boundary (perimeter) term: N = S k^2/(4 pi) -+ P k/(4 pi), P = 4 L0, k = sqrt(alpha):  at X = 1/(32 pi)
Xh = 1 / (32 * math.pi)
for a in (1.0, 1.0 / 3):
    area = a / (4 * math.pi * Xh)
    perim = 4 * math.sqrt(a / Xh) / (4 * math.pi)
    print(f"  alpha={a:.4f}: at kappa = 1/2 Weyl area term {area:.4f}; with Dirichlet boundary {area - perim:.4f}; Neumann {area + perim:.4f}")
check("B1 boundary term: at kappa = 1/2, alpha = 1 Dirichlet two-term count is 8 - sqrt(32/pi) (not an integer)",
      abs((8 - math.sqrt(32 / math.pi)) - (1 / (4 * math.pi * Xh) - 4 * math.sqrt(1 / Xh) / (4 * math.pi))) < 1e-12)

# exact staircases. Square side L0 (Lambda = 1): Dirichlet/Neumann k^2 = pi^2 X (m^2+n^2); periodic 4 pi^2 X (m^2+n^2)
def count(bc, rmax):
    if bc == "Dirichlet":
        rng = range(1, int(math.isqrt(int(rmax))) + 2)
        return sum(1 for m in rng for n in rng if m * m + n * n <= rmax)
    if bc == "Neumann":
        rng = range(0, int(math.isqrt(int(rmax))) + 2)
        return sum(1 for m in rng for n in rng if m * m + n * n <= rmax)
    M = int(math.isqrt(int(rmax))) + 1
    return sum(1 for m in range(-M, M + 1) for n in range(-M, M + 1) if m * m + n * n <= rmax)


print("\n  exact staircases at kappa = 1/2 (X = 1/(32 pi)), and the kappa plateau of that count:")
plateaus = {}
for bc, scale in (("Dirichlet", math.pi**2), ("Neumann", math.pi**2), ("periodic", 4 * math.pi**2)):
    for a in (1.0, 1.0 / 3):
        rmax = a / (scale * Xh)  # bound on m^2+n^2
        if MUTATE and bc == "Dirichlet" and a == 1.0:
            rmax *= 1.5   # planted error: wrong eigenvalue scale
        Nc = count(bc, rmax)
        # thresholds r where the count changes: kappa^2 = 8 pi X = 8 pi a / (scale r)
        rs = sorted({m * m + n * n for m in range(-12, 13) for n in range(-12, 13)})
        lo_r = max(rr for rr in rs if rr <= rmax)
        hi_r = min(rr for rr in rs if rr > rmax)
        k_hi = math.sqrt(8 * math.pi * a / (scale * lo_r)) if lo_r > 0 else float("inf")
        k_lo = math.sqrt(8 * math.pi * a / (scale * hi_r))
        plateaus[(bc, a)] = (Nc, k_lo, k_hi)
        print(f"    {bc:9s} alpha={a:.4f}: N = {Nc:3d} modes; this N holds for kappa in ({k_lo:.4f}, {k_hi:.4f}]")
check("B1 exact Dirichlet, alpha = 1: 6 modes at kappa = 1/2, plateau (0.4426, 0.5046]",
      plateaus[("Dirichlet", 1.0)][0] == 6 and abs(plateaus[("Dirichlet", 1.0)][1] - 0.4426) < 1e-4)
# threshold variant: a0 where the r-th level enters: X = alpha/(scale r) -> weight -2
Xt = sp.Symbol("a") / (pi**2 * sp.Symbol("r"))
check("B1 threshold variant: X = alpha/(pi^2 r), weight -2 (PARITY)", pi_weight(Xt)[0] == -2)
kt = [(rr, math.sqrt(8 / (math.pi * rr))) for rr in (1, 2, 4, 5, 8, 9, 10, 13, 16, 17, 18, 20, 25)]
print("  threshold kappas (Dirichlet/Neumann, alpha=1) sqrt(8/(pi r)):", [(rr, round(k, 4)) for rr, k in kt])
check("B1 threshold: no integer r gives kappa = 1/2 (needs r = 32/pi)", all(abs(k - 0.5) > 1e-3 for _, k in kt) and abs(32 / math.pi - round(32 / math.pi)) > 0.1)
near = [(nm, v) for nm, v in DECOYS.items() if any(abs(k - v) / v < 0.005 for _, k in kt)]
print("  decoys reached by threshold kappas:", near)
finish()
