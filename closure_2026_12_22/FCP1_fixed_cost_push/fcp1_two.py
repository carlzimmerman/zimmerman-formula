"""FCP1 step 1: the push between two bodies when it costs a fixed energy per volume (BLQ1 B2). No data.
Weak pull (D = E). phi = Q1/|x-x1| + Q2/|x-x2| - sum a_l r^l P_l; on the zone's surface phi = 0 and |grad phi| = 1 (unit: the end pull). One body alone: R = sqrt(Q).
J = Vol/(8 pi) - sum Q_i phi_reg(x_i)/2 is what the field minimises. left = push / (Q1 Q2/d^2). Joined zone against two separate ones: the lower J.
python3 -B fcp1_two.py -> fcp1_two.npz, .out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); LG = []
def P(s): print(s, flush=True); LG.append(s)
NL = 26; NT = 60; ct, wt = np.polynomial.legendre.leggauss(NT); st = np.sqrt(1 - ct ** 2)
def leg(x, n):
    p = np.zeros((n, len(x))); p[0] = 1; p[1] = x
    for l in range(1, n - 1): p[l + 1] = ((2 * l + 1) * x * p[l] - l * p[l - 1]) / (l + 1)
    d = np.zeros_like(p)
    for l in range(1, n): d[l] = l * (x * p[l] - p[l - 1]) / (x * x - 1)
    return p, d                                                                                    # P_l and dP_l/dx
PL, DP = leg(ct, NL); LL = np.arange(NL)[:, None]
def fields(R, a, z, Q, s):
    """phi, d/dr, (1/r) d/dtheta on the surface r = R(theta); s = length scale of the powers"""
    f = np.zeros(NT); fr = np.zeros(NT); ft = np.zeros(NT)
    for zi, Qi in zip(z, Q): D = np.sqrt(R * R - 2 * R * zi * ct + zi * zi); f += Qi / D; fr -= Qi * (R - zi * ct) / D ** 3; ft -= Qi * zi * st / D ** 3
    x = (R / s)[None] ** LL; f -= a @ (x * PL); fr -= a @ (LL * x * PL) / R; ft += a @ (x * DP) * st / R
    return f, fr, ft
def solve(d, q, R=None, a=None):
    """joined zone, Q1 = q, Q2 = 1 - q at distance d, centre of the powers at the centre of charge; returns left, J, R, a, worst misfit"""
    Q = (q, 1 - q); z = (d * (1 - q), -d * q); s = 1.6; n = NT
    if R is None: R = np.ones(NT); a = np.zeros(NL); a[0] = 1.
    # R as a Legendre series too, so that Newton stays smooth
    NR = 24; c = np.array([(2 * l + 1) / 2 * (wt * np.log(R) * PL[l]).sum() for l in range(NR)]); W = np.sqrt(wt)
    def res(c, a): R = np.exp(c @ PL[:NR]); f, fr, ft = fields(R, a, z, Q, s); return np.r_[W * f, W * (np.sqrt(fr ** 2 + ft ** 2) - 1)]
    r = res(c, a); lam = 1e-6
    for it in range(60):
        A = np.zeros((2 * n, NR + NL)); h = 1e-6
        for j in range(NR): e = c.copy(); e[j] += h; A[:, j] = (res(e, a) - r) / h
        for j in range(NL): e = a.copy(); e[j] += h; A[:, NR + j] = (res(c, e) - r) / h
        for _ in range(12):
            x = np.linalg.solve(A.T @ A + lam * np.eye(NR + NL), -A.T @ r); r2 = res(c + x[:NR], a + x[NR:])
            if np.isfinite(r2).all() and (r2 ** 2).sum() < (r ** 2).sum(): c, a, r, lam = c + x[:NR], a + x[NR:], r2, max(lam / 10, 1e-13); break
            lam *= 10
        else: break
        if np.abs(x).max() < 1e-11: break
    R = np.exp(c @ PL[:NR]); vol = 2 * np.pi / 3 * (wt * R ** 3).sum(); A_ = lambda t: (a * (abs(t) / s) ** np.arange(NL) * np.sign(t) ** np.arange(NL)).sum(); dA = lambda t: sum(a[l] * l * t ** (l - 1) / s ** l for l in range(1, NL)); J = vol / 8 / np.pi - Q[0] * Q[1] / d + .5 * (Q[0] * A_(z[0]) + Q[1] * A_(z[1])); F1 = Q[0] * (Q[1] / d ** 2 + dA(z[0])); F2 = Q[1] * (Q[0] / d ** 2 - dA(z[1])); return F1 * d * d / Q[0] / Q[1], F2 * d * d / Q[0] / Q[1], J, R, a, np.abs(r / np.r_[W, W]).max()
Jone = lambda Q: Q ** 1.5 / 6 + .5 * Q ** 1.5                                                      # one body: Vol/8pi + Q a0/2, a0 = Q/R
if __name__ == "__main__":
    QS = np.array([.5, .6, .7, .8, .9, .95]); SG = np.r_[np.arange(.05, 1.0, .05), np.arange(.98, 1.4, .02)]; L = np.full((len(QS), len(SG)), np.nan); Jj = L.copy(); Js = L.copy(); er = L.copy()
    for i, q in enumerate(QS):
        R = a = None; s1 = np.sqrt(q) + np.sqrt(1 - q)
        for k, s in enumerate(SG):
            o = solve(s * s1, q, R, a)
            if o[5] > .02: P(f"q {q:g}: joined zone lost at d = {s:.2f} (R1 + R2), misfit {o[5]:.3f}"); break
            L[i, k], Jj[i, k], R, a, er[i, k] = .5 * (o[0] + o[1]), o[2], o[3], o[4], max(o[5], abs(o[0] - o[1])); Js[i, k] = Jone(q) + Jone(1 - q) if s >= 1 else np.inf
        j = np.flatnonzero(np.isfinite(Jj[i])); lo = j[Jj[i, j] < Js[i, j]]; P(f"q {q:g}: left at d/(R1+R2) = .1 .25 .5 .75 .95: " + " ".join(f"{np.interp(x, SG[j], L[i, j]):.3f}" for x in (.1, .25, .5, .75, .95)) + f"; joined zone exists to {SG[j[-1]]:.2f}, is the lower one to {SG[lo[-1]]:.2f}, left there {L[i, lo[-1]]:.3f}; push from J by differences against direct at .5: " + "%.4f %.4f" % ((lambda k: (((Jj[i, k + 1] - Jj[i, k - 1]) / ((SG[k + 1] - SG[k - 1]) * s1)) * (SG[k] * s1) ** 2 / q / (1 - q), L[i, k]))(9)) + f"; worst misfit {np.nanmax(er[i, j]):.1e}")
    np.savez(HERE + "/fcp1_two.npz", q=QS, s=SG, left=L, Jj=Jj, Js=Js); P("Termination line: FCP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/fcp1_two.out", "w").write("\n".join(LG) + "\n")
