"""TRN1 part 3: friction of a clump that moves through settled calm charge, two ways that share no formula, against 4 pi G^2 M^2 rho ln(v/(omega r))/v^2.
python3 -B trn1_drag.py -> trn1_drag.out     Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os; import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); OUT = []; trap = lambda y, x: float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(x)))
def say(s): print(s, flush=True); OUT.append(s)
def waves(v, om, r, nk=600, nmu=4001, turns=400):
    """G = rho = M = 1. Every wave of the charge rings at omega; the clump, exp(-x^2/2r^2), drives it for `turns` turns; the wake's pull on the clump, summed over waves"""
    K = np.exp(np.linspace(np.log(om / v), np.log(6 / r), nk)); o = []
    for k in K: mu = np.unique(np.r_[np.linspace(1e-4, 1, nmu), np.clip(om / (k * v) * (1 + np.linspace(-1, 1, nmu) ** 3), 1e-4, 1)]); X = 1 / (om ** 2 - (k * v * mu) ** 2 - 2j * om / turns * k * v * mu); o.append(k * trap(mu * X.imag, mu) * np.exp(-(k * r) ** 2))
    return 4 * np.pi * 4 * np.pi * 4 * np.pi / (2 * np.pi) ** 3 * trap(np.array(o), K)
def bits(v, om, r):
    """bits at rest, each tied to its place by a spring omega (that is what a ripple of one frequency is); the clump (pull b/(b^2+r^2)^1.5) runs by at distance b; the motion left in them is what it lost"""
    b = np.geomspace(r / 30, 12 * v / om, 400); T = 14 * np.maximum(b, r) / v + 4 / om; n = 6000; s = np.zeros((2, len(b))); u = np.zeros((2, len(b))); dt = 2 * T / n; t = -T
    def a(s, t): X = v * t; q = (X * X + b * b + r * r) ** 1.5; return np.array([X / q, b / q]) - om ** 2 * s
    for i in range(n): u = u + .5 * dt * a(s, t); s = s + dt * u; t = t + dt; u = u + .5 * dt * a(s, t)
    e = .5 * (u * u).sum(0) + .5 * om ** 2 * (s * s).sum(0); return trap(2 * np.pi * b * e, b)
say("FRICTION OF A CLUMP in calm charge, times v^2/(4 pi G^2 M^2 rho); size r in both ways differs in shape, so a constant near zero may differ")
bad = 0
for v, om, r in ((3, 1, .1), (3, 1, .03), (6, 1, .03), (1, 1, .01), (3, 3, .01)):
    w, b_, l = waves(v, om, r) * v * v / 4 / np.pi, bits(v, om, r) * v * v / 4 / np.pi, np.log(v / om / r); say("  v %g omega %g size %-5g  waves %.2f   bits on springs %.2f   ln(v/(omega r)) = %.2f" % (v, om, r, w, b_, l)); bad += abs(w / l - 1) > .1 or abs(b_ / l - 1) > .1
say("  within 10 per cent of the formula, both ways: %s" % ("PASS" if not bad else "%d MISS" % bad))
open(H + "/trn1_drag.out", "w").write("\n".join(OUT) + "\nTRN1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n")
