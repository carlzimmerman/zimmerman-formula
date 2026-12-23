#!/usr/bin/env python3
"""FEXN: checks, outside Lean, of formulas printed in one_field_every_body_2026.tex. Units G = a0 = 1. No data. FEXN_MUTATE=1 plants 1 in place of 2/3 and must fail."""
import math, os, random, sys
MUT = os.environ.get("FEXN_MUTATE") == "1"; bad = 0
def say(ok, t):
    global bad; bad += not ok; print(("ok    " if ok else "FAILS ") + t)
def e(t):  # int_0^t s^3/(1+s)^2 ds
    if t < 0.05: return sum((-1) ** k * (k + 1) * t ** (k + 4) / (k + 4) for k in range(14))
    u = 1 + t; return u * u / 2 - 3 * u + 3 * math.log(u) + 1 / u + 1.5
E = lambda t: t * t / 2 - t + math.log1p(t)  # int_0^t s^2/(1+s) ds
for t in (0.3, 2.0, 40.0): say(abs(3 * E(t) - t ** 3 / (1 + t) - e(t)) < 1e-9 * max(1, e(t)), f"extra term: 3E - t^3/(1+t) equals the integral printed, t = {t}")
field = lambda y: (y + math.sqrt(y * y + 4 * y)) / 2
def simpson(f, a, b, n=20000):
    h = (b - a) / n; return h / 3 * (f(a) + f(b) + 4 * sum(f(a + (2 * i + 1) * h) for i in range(n // 2)) + 2 * sum(f(a + 2 * i * h) for i in range(1, n // 2)))
for M in (1e-4, 1e-2, 1.0, 1e2, 1e4):  # uniform ball of radius 1: g^2/(1+g) = M r inside, M/r^2 outside
    rho = 3 * M / (4 * math.pi)
    left = simpson(lambda r: rho * field(M * r) * r * 4 * math.pi * r * r, 0, 1)
    inside = simpson(lambda r: e(field(M * r)) * r * r, 0, 1)
    outside = simpson(lambda s: e(field(M * s * s)) / s ** 4 if s > 0 else M * M / 4, 0, 1)  # r = 1/s; e(g) -> g^4/4 = M^2 s^4/4
    floor = (1 if MUT else 2 / 3) * M * math.sqrt(M); right = floor + inside + outside
    say(abs(left / right - 1) < 1e-6 and left > floor, f"virial, ball of mass {M:g}: left {left:.8g}, right {right:.8g}, left over floor {left / floor:.4f}")
random.seed(3); worst = 0
for _ in range(20000):
    A = [[random.gauss(0, 1) for _ in range(3)] for _ in range(3)]; S = [[(A[i][j] + A[j][i]) / 2 for j in range(3)] for i in range(3)]
    n = [random.gauss(0, 1) for _ in range(3)]; L = math.sqrt(sum(c * c for c in n)); n = [c / L for c in n]; tau = random.random()
    b = [sum(S[i][k] * n[k] for k in range(3)) for i in range(3)]; P = [[S[i][j] + tau * b[i] * n[j] for j in range(3)] for i in range(3)]
    worst = max(worst, sum((P[i][j] - P[j][i]) ** 2 for i in range(3) for j in range(3)) / 2 / sum(P[i][j] ** 2 for i in range(3) for j in range(3)))
say(worst <= 0.2, f"curl part over whole derivative, 20,000 random cases: at most {worst:.4f} (limit 0.2)")
S = [[0, 1, 0], [1, 0, 0], [0, 0, 0]]; P = [[0, 1, 0], [2, 0, 0], [0, 0, 0]]
say(abs(sum((P[i][j] - P[j][i]) ** 2 for i in range(3) for j in range(3)) / 2 / 5 - 0.2) < 1e-15, "the limit 1/5 is reached at stiffness ratio 2")
say(all(1 <= (2 + g) / (1 + g) <= 2 for g in [10 ** (k / 10) for k in range(-90, 91)]), "stiffness ratio (2 a0 + g)/(a0 + g) stays between 1 and 2")
p = math.sqrt(6) / math.pi; say(p * (p + 1) > 400 / 289 and 17 / 20 * 9 / 8 < 1, f"constants of step 3: {p * (p + 1):.4f} > {400 / 289:.4f}, {17 / 20 * 9 / 8:.4f} < 1")
d = 1e-3; g = 0.7; f = lambda t: t * t / (1 + t)
say(abs((f(g + d) - f(g - d)) / (2 * d) / (g / (1 + g)) - (2 + g) / (1 + g)) < 1e-5, "ratio formula against a numerical derivative")
print("all checks pass" if not bad else f"{bad} checks fail"); sys.exit(1 if bad else 0)
