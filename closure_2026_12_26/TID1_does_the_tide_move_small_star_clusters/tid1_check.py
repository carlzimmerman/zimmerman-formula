"""TID1: known answers for the program that moves the stars. No real data."""
from tid1_lib import *
OUT = []
def say(s): print(s, flush=True); OUT.append(s)
G = NB.G; kap2 = (2 * OM) ** 2 - TX; kap = np.sqrt(kap2)
# 1. two weightless stars far apart: free motion in the tide has an exact solution
x0, y0, u0, w0, z0 = 1., 2., .05, -.03, 1.; X = np.array([[x0, y0, z0], [500., 900., 0.]]); V = np.array([[u0, w0, .02], [0, 0, 0.]]); o = NB.run(X, V, np.array([1e-12, 1e-12]), .01, 20000, 5000); say("1. a single star in the tide alone, place after t against the exact answer (pc)")
for k, t in enumerate((50., 100., 150., 200.)):
    C = w0 + 2 * OM * x0; Xc = 2 * OM * C / kap2; a, b = x0 - Xc, u0 / kap; ex = Xc + a * np.cos(kap * t) + b * np.sin(kap * t); ey = y0 + C * t - 2 * OM * (Xc * t + a * np.sin(kap * t) / kap + b * (1 - np.cos(kap * t)) / kap); nu = np.sqrt(NB.nu2()); ez = z0 * np.cos(nu * t) + .02 / nu * np.sin(nu * t); say(f"   t {t:5.0f}: x {o[k, 0, 0]:+.4f} / {ex:+.4f}  y {o[k, 0, 1]:+.4f} / {ey:+.4f}  z {o[k, 0, 2]:+.4f} / {ez:+.4f}")
# 2. a star at rest at the tidal radius of one heavy point stays there for a while; a tenth inside it is not at rest
M = 300.; rj = (G * M / TX) ** (1 / 3); o = NB.run(np.array([[0, 0, 0.], [rj, 0, 0]]), np.zeros((2, 3)), np.array([M, 1e-9]), .002, 5000, 5000, eps=1e-4); say(f"2. at rest at the tidal radius {rj:.3f} pc of 300 suns, 10 million years later: {o[0, 1, 0]:.4f} pc")
# 3. the same clusters with the tide switched off: the width must come back to Newton's plain formula
R = {True: [], False: []}
for tide_on in (True, False):
    for seed in range(4):
        for n, fr in ((400, .15), (400, .3), (400, .45), (700, .3)):
            g = np.random.default_rng(50 + seed); x, v, m = NB.birth(n, fr, 1., g)
            if not tide_on: v[:, 0] -= OM * x[:, 1]; v[:, 1] += OM * x[:, 0]
            o = NB.run(x, v, m, .01, 20000, 4000, om=OM if tide_on else 0., tx=TX if tide_on else 0., n2=None if tide_on else 0.)
            for k in o:
                X, V = k[:, :3].copy(), k[:, 3:].copy()
                if tide_on: V[:, 0] -= OM * X[:, 1]; V[:, 1] += OM * X[:, 0]
                c = np.zeros(3)
                for r in (25., 12., 6., 4., 3.): i = np.linalg.norm(X - c, axis=1) < r; c = (m[i, None] * X[i]).sum(0) / m[i].sum()
                for a in (0., 60., 120.):
                    S = side(a, 0., 500.); q = seen(X - c, V, m, *S, mlist=0.); i = q["k"]; y = V[i] @ S[2]; y -= np.median(y); R[tide_on].append((fr, q["R"] / q["RJ"], np.std(y[abs(y) < WIN]) / spread(q["M"], q["R"])[0]))
say("3. width of the motion out of the disc, all stars, over Newton's plain formula, 40 to 195 million years after birth")
for t in (False, True):
    r = np.array(R[t]); say("   tide " + ("on: " if t else "off:") + "".join(f"  size at birth {f:.2f} of the tidal radius: {np.median(r[r[:, 0] == f, 2]):.2f} (now {np.median(r[r[:, 0] == f, 1]):.2f})" for f in (.15, .3, .45)))
open(os.path.join(HERE, "tid1_check.out"), "w").write("\n".join(OUT) + "\n")
