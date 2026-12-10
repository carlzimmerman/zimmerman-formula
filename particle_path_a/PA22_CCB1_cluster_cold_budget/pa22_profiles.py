# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA22 (CCB1) stage P (FROZEN_CRITERIA.md E2): self-similar secondary infall profiles m(lambda) of the dark medium.
  eps = 1 primary: PA14's cache (read-only, sha256 printed).  Other eps: my own generalisation of PA14's solver
  (M_ta ~ t^(2/(3 eps)), r_ta ~ t^p, p = 2/3 + 2/(9 eps)); checked at eps = 1 against PA14's cache (K1 iii).
  lambda > 1 (not yet turned around): analytic, (theta - sin theta)/pi = mu^(-3 eps/2), lambda = mu^(eps+1/3)(1-cos theta)/2.
    nice -n 15 python3 -I -B pa22_profiles.py EPS   -> cache/ss_eps<EPS>.json      (one eps per call)
kappa = 1/2 and 5.41 FITTED.  Adopts nothing.  No network.  One thread."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import argrelextrema
HERE = os.path.dirname(os.path.abspath(__file__)); CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)
BAN = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
A_EDS = math.pi ** 2 / 8
DTA = 9 * math.pi ** 2 / 16
LG = np.geomspace(1e-5, 1.0, 301)                       # PA14's grid

def exps(eps):
    q = 2.0 / (3.0 * eps); p = 2.0 / 3.0 + 2.0 / (9.0 * eps)
    inner = 3.0 / (1.0 + 3.0 * eps) if eps >= 2.0 / 3.0 else 1.0
    return q, p, inner

def make_M(lg, M, slope):
    ll = np.log(lg); lv = np.log(M)
    def Mof(lam):
        x = math.log(lam)
        if x <= ll[0]: return math.exp(lv[0] + slope * (x - ll[0]))
        if x >= ll[-1]: return 1.0
        return math.exp(np.interp(x, ll, lv))
    return Mof

def orbit(Mof, tau_max, q, p, rtol=1e-10, reflect=1e-5):
    def f(u, y):
        tau = math.exp(u); s = y[0]; lam = s / tau ** p
        return [tau * y[1], -tau * A_EDS * tau ** q * Mof(lam) / s ** 2]
    segs = []; u0 = 0.0; y0 = [1.0, 0.0]; umax = math.log(tau_max); sapo = 1.0
    while u0 < umax:
        def hit(u, y): return y[0] - reflect * sapo
        hit.terminal = True; hit.direction = -1
        def apo(u, y): return y[1]
        apo.direction = -1
        sol = solve_ivp(f, (u0, umax), y0, rtol=rtol, atol=1e-14, dense_output=True, method="DOP853", events=(hit, apo))
        assert sol.status >= 0, sol.message
        segs.append(sol)
        if len(sol.t_events[1]): sapo = float(sol.y_events[1][-1][0])
        if sol.status == 1:
            u0 = float(sol.t_events[0][0]); yy = sol.y_events[0][0]; y0 = [yy[0], -yy[1]]
        else: break
    return segs

def sample(segs, n):
    umax = segs[-1].t[-1]; uu = np.linspace(0, umax, n); s = np.empty(n)
    for sg in segs:
        m = (uu >= sg.t[0]) & (uu <= sg.t[-1])
        if m.any(): s[m] = sg.sol(uu[m])[0]          # D5: a segment can hold no sample point
    return uu, s

def mass_profile(uu, s, lg, q, p, inner):
    tau = np.exp(uu); lam = s / tau ** p
    du = uu[1] - uu[0]; wt = q * tau ** (-q) * du; wt[0] *= 0.5; wt[-1] *= 0.5
    o = np.argsort(lam); cl = np.cumsum(wt[o]); ls = lam[o]
    tail = tau[-1] ** (-q); lend = lam[uu > uu[-1] - 1.0].max(); la = 3 * lend
    Mn = np.interp(lg, ls, cl) + tail
    Ma = float(np.interp(np.log(la), np.log(lg), np.log(Mn)))
    Mn = np.where(lg < la, np.exp(Ma) * (lg / la) ** inner, Mn)
    return Mn / Mn[-1], la

def solve_ss(eps, tau_max, n, tol=2e-3, maxit=40):
    q, p, inner = exps(eps)
    M = np.minimum(LG ** inner, 1.0); hist = []
    for it in range(maxit):
        uu, s = sample(orbit(make_M(LG, M, inner), tau_max, q, p), n)
        Mn, la = mass_profile(uu, s, LG, q, p, inner)
        d = float(np.max(np.abs(np.log(Mn) - np.log(M)))); hist.append(d)
        a = 0.5 if it < 4 else 0.9
        M = np.exp(a * np.log(Mn) + (1 - a) * np.log(M))
        print(f"  eps {eps:.4f} it {it} change {d:.2e} lambda_a {la:.2e}", flush=True)
        if d < tol: break
    tau = np.exp(uu); lam = s / tau ** p
    i = argrelextrema(lam, np.greater)[0]; i = i[tau[i] > 1.0 + 1e-6]
    return dict(eps=eps, q=q, p=p, inner=inner, lg=LG.tolist(), M=M.tolist(), la=la, iters=it + 1, last_change=d, hist=hist,
                caustic1=float(lam[i[0]]) if len(i) else float("nan"), tau_max=tau_max, n=n)

# ---------------------------------------------------------------- lambda > 1 (analytic, single stream)
def outer_branch(eps, lam_max=1000.0, n=4000):
    """returns (lambda, mu) for lambda in [1, lam_max]: (theta - sin theta)/pi = mu^(-3 eps/2), lambda = mu^(eps+1/3)(1 - cos theta)/2."""
    from scipy.optimize import brentq
    mus = np.geomspace(1.0, 1e12, 20000); lams = np.empty_like(mus)
    for k, mu in enumerate(mus):
        rhs = math.pi * mu ** (-1.5 * eps)
        th = math.pi if k == 0 else brentq(lambda t: t - math.sin(t) - rhs, 1e-12, math.pi)
        lams[k] = mu ** (eps + 1.0 / 3.0) * (1 - math.cos(th)) / 2
    assert np.all(np.diff(lams) > 0)
    lg = np.geomspace(1.0, lam_max, n)
    mu = np.exp(np.interp(np.log(lg), np.log(lams), np.log(mus)))
    return lg, mu

if __name__ == "__main__":
    eps = float(sys.argv[1]); tau_max = float(sys.argv[2]) if len(sys.argv) > 2 else 1e4; n = int(sys.argv[3]) if len(sys.argv) > 3 else 300000
    maxit = int(sys.argv[4]) if len(sys.argv) > 4 else 40
    t0 = time.time(); r = solve_ss(eps, tau_max, n, maxit=maxit); r["_sec"] = round(time.time() - t0, 1); r = {"banner": BAN, **r}
    tag = f"{eps:.4f}"
    json.dump(r, open(os.path.join(CACHE, f"ss_eps{tag}.json"), "w"), indent=1)
    print(f"eps {eps} done in {r['_sec']} s; caustic1 {r['caustic1']:.4f}; iters {r['iters']}", flush=True)
