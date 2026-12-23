"""OPR6 step 1: the round halo at each mu_K, by integrating INWARD from far outside. python3 -B opr6_halo.py  (no data)
Rules FROZEN_CRITERIA.md section 2, controls 1, 3, 4. Writes opr6_halo.out and opr6_halo.npz.
Outside, the solution that dies away is a one-number family Xi = -C exp(-k r)/r; inward it is the stable one. C is found so that F(0) = G M_b."""
import os, sys, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); G = 6.6743e-11; MSUN = 1.98892e30; KPC = 3.0856776e19
GRID = (0, 1, 1.5, 1.89, 1.98, 2.28, 2.5, 2.58, 3, 3.5, 4.2, 5, 6.3, 8, 10)
XG = np.concatenate([np.geomspace(1e-3, 0.05, 40)[:-1], np.linspace(0.05, 1, 120)])      # r/R_3
LM = np.round(np.arange(10.0, 12.001, 0.1), 3)                                           # log10 M_b of the table
law = lambda n: n / 2 + np.sqrt(n * n / 4 + n)
R3 = lambda M: 52.7 * (M / 1e10) ** (1 / 3)
GM_of = lambda M, a0: G * M * MSUN / a0 / KPC ** 2                                        # a0 kpc^2


def halo(M, a0, mu, x=XG):
    """F(r)/(G M_b) at r = x R_3 with F = r^2 mu(g) g, so the pull is law(F/r^2). mu in per Mpc."""
    GM, R = GM_of(M, a0), R3(M)
    if mu == 0: return np.ones_like(x)
    k = mu / 1e3; far = R + 14 / k; xs = np.sort(x)[::-1]

    def shoot(lC, dense=False):
        C = math.exp(lC); X = -C * math.exp(-k * (far - R)) / far; h = -X * (k + 1 / far)
        f = lambda r, u: [k * k * u[1] * r * r, (lambda y: y / (1 - y))(min(u[0] / r ** 2, 0.999999))]
        s = solve_ivp(f, (far, R), [far ** 2 * h / (1 + h), X], rtol=1e-9, atol=[1e-12 * GM, 1e-14], method="LSODA"); H, XR = s.y[:, -1]; y = H / R ** 2
        if y >= 0.9999: return 1e9 if not dense else None
        g = y / (1 - y); FR = R * R * g * g / (1 + g)
        t = solve_ivp(lambda q, u: [-k * k * u[1] * math.exp(3 * q), law(max(u[0], 1e-12) * math.exp(-2 * q)) * math.exp(q)], (math.log(R), math.log(R * 1e-3)), [FR, XR], rtol=1e-9, atol=[1e-11 * GM, 1e-11],
                      method="LSODA", t_eval=np.log(np.clip(xs, 1e-3, 1) * R) if dense else None)
        if dense: return t.y[0] / GM
        r0 = R * 1e-3; return (t.y[0, -1] + k * k * t.y[1, -1] * r0 ** 3 / 3) / GM - 1               # inside r0 Xi is taken constant: a 1e-9 term
    lo = math.log(0.05 * math.sqrt(GM) * R); hi = lo
    while shoot(hi) < 0: hi += 0.5
    lo = hi - 0.5
    while shoot(lo) > 0: lo -= 0.5
    return shoot(brentq(shoot, lo, hi, xtol=1e-10), True)[::-1]


def pull_edge(M, a0, mu): GM, R = GM_of(M, a0), R3(M); return law(halo(M, a0, mu, np.array([1e-3, 1.0]))[-1] * GM / R ** 2) / law(GM / R ** 2) - 1


if __name__ == "__main__":
    T0 = time.time(); L = []; BAD = 0
    def P(s): print(s, flush=True); L.append(s)
    def ck(ok, s):
        global BAD; P(("PASS " if ok else "FAIL ") + s); BAD += not ok
    REF = dict(canonical={1e9: (4.39, 6.24, 8.85), 1e10: (2.47, 3.52, 5.00), 1e11: (1.39, 1.98, 2.82)}, alt={1e9: (4.19, 5.95, 8.43), 1e10: (2.35, 3.35, 4.77), 1e11: (1.32, 1.89, 2.69)})
    for f, a0 in A0.items():
        for M, ref in REF[f].items():
            v = [brentq(lambda m: pull_edge(M, a0, m) - t, 0.4 * r, 2 * r, xtol=1e-4) for t, r in zip((.05, .1, .2), ref)]
            ck(max(abs(a - b) for a, b in zip(v, ref)) <= 0.02, f"{f} M_b {M:.0e}: 5, 10, 20 per cent at mu_K " + ", ".join(f"{a:.3f}" for a in v) + f"; CLF2 {ref}")
        d = pull_edge(1e11, a0, 1e-3); ck(abs(d) < 1e-4, f"{f}: mu_K = 1e-3 returns the law at R_3 ({d:+.1e})")
        P(f"  {f}: extra pull at R_3, per cent, M_b 10^10.775 and 10^10.953: " + "; ".join(f"{m:g}: {100*pull_edge(10**10.775, a0, m):.0f}, {100*pull_edge(10**10.953, a0, m):.0f}" for m in GRID[1:]))
    TB = np.array([[[halo(10 ** m, a0, mu) for m in LM] for mu in GRID] for a0 in A0.values()])
    np.savez(HERE + "/opr6_halo.npz", TB=TB, LM=LM, XG=XG, GRID=np.array(GRID, float), foots=list(A0))
    for i, (f, a0) in enumerate(A0.items()):
        w = 0
        for mu in (2.5, 6.3, 10): j = GRID.index(mu); d = halo(10 ** 10.953, a0, mu); q = np.array([np.exp(np.interp(10.953, LM, np.log(TB[i, j, :, n]))) for n in range(len(XG))]); GM = GM_of(10 ** 10.953, a0); r = XG * R3(10 ** 10.953); w = max(w, np.max(np.abs(law(q * GM / r ** 2) / law(d * GM / r ** 2) - 1)))
        ck(w < 3e-3, f"{f}: table read between its masses against a direct solution, largest difference in pull {w:.1e}")
    P(("ALL PASS" if not BAD else f"{BAD} FAIL") + f" [{time.time()-T0:.0f} s]"); open(HERE + "/opr6_halo.out", "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
