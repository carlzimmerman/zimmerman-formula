"""CLF6 control 3, the exact answer: Bertschinger's (1985) similarity solution for pressureless radial infall with streams crossing, solved from its own equation, no use of clf6_core.c.
lam = r/r_ta(t), xi = ln(t/t_ta): lam'' + 7/9 lam' - 8/81 lam = -(2/9) M(lam)/lam^2, lam(0) = 1, lam'(0) = -8/9, M = (9 pi^2/16) times the share of the turned-round mass inside lam. Fixed point of M.  python3 -B clf6_bertschinger.py"""
import os, math, numpy as np
A = 9 * np.pi ** 2 / 16; g = np.geomspace(1e-5, 1, 3000); lg = np.log(g); HERE = os.path.dirname(os.path.abspath(__file__)); L = []
def P(s): L.append(s); print(s, flush=True)
def share(lam, xi): w = A * np.exp(-2 / 3 * xi); c = 0.5 * (lam[1:] + lam[:-1]); return np.cumsum(np.histogram(np.log(np.maximum(c, 1e-5)), np.r_[-99, lg], weights=-np.diff(w))[0])
def path(M, xmax, eps):
    x, l, v = 0.0, 1.0, -8 / 9; X, Y = [0.0], [1.0]; m = M.tolist(); a0 = lg[0]; dl = lg[1] - lg[0]
    def acc(l, v): p = min(max((math.log(max(l, 1e-5)) - a0) / dl, 0), 2998.999); i = int(p); return -7 / 9 * v + 8 / 81 * l - 2 / 9 * (m[i] + (p - i) * (m[i + 1] - m[i])) * l / (l * l + eps * eps) ** 1.5
    while x < xmax:
        h = min(2e-3, 0.03 * math.sqrt(l * l + eps * eps) / (abs(v) + 1e-3)); w = v + 0.5 * h * acc(l, v); l += h * w
        if l < 0: l, w = -l, -w
        v = w + 0.5 * h * acc(l, w); x += h; X.append(x); Y.append(l)
    return np.array(X), np.array(Y)
out = {}
for eps, xmax in ((1e-3, 12.0), (3e-4, 14.0)):
    M = np.minimum(A, 11.2 * g ** 0.75)
    for it in range(12): X, Y = path(M, xmax, eps); xs = np.linspace(0, X[-1], 400001); N = share(np.interp(xs, X, Y), xs); d = np.max(np.abs(N - M)[g > 0.01]) / A; M = 0.5 * (M + N)
    f = lambda x: float(np.interp(math.log(x), lg, M)); out[eps] = [f(x) / A for x in (0.03, 0.1, 0.2)]; e = np.geomspace(0.01, 0.2, 14); s = np.polyfit(np.log(np.sqrt(e[1:] * e[:-1])), np.log(np.diff([f(x) for x in e]) / np.diff(e ** 3)), 1)[0]
    P(f"softening {eps:g}: settled to {d:.1e}; share of the turned-round mass inside 0.03, 0.1, 0.2 of the turnaround radius {out[eps][0]:.4f} {out[eps][1]:.4f} {out[eps][2]:.4f}; density slope between 0.01 and 0.2: {s:.3f}")
P("The -2.25 of the paper is the limit deep inside. Between 0.01 and 0.2 the exact solution itself is steeper."); open(os.path.join(HERE, "clf6_bertschinger.out"), "w").write("\n".join(L) + "\n"); np.savetxt(os.path.join(HERE, "..", "..", "_external_data", "clf6", "bert.txt"), out[3e-4] + [s])
