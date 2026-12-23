"""Checks of the halo solver and the projection on known answers."""
from b_halo import *
from scipy.integrate import solve_ivp, quad
H = Halos(); a0 = A0["canonical"]; ok = []
def P(n, v, lim): ok.append(v < lim); print(f"{n}: {v:.2e}  {'PASS' if v < lim else 'FAIL'}")
# 1 projection: point mass; NFW against the closed form (Wright and Brainerd), cut far out; law halo against direct integration
R = ED; r = np.exp(np.linspace(np.log(1), np.log(300), 500)); area = lambda f: np.array([quad(lambda t: f(t) * 2 * t, a, b)[0] / (b * b - a * a) for a, b in zip(R[:-1], R[1:])])
P("point mass", np.abs(rings(np.array([.01, .02]), np.array([1., 1.]), 1e12, ED) / area(lambda t: 1e12 / np.pi / t ** 2 / 1e6) - 1).max(), 1e-3)
M, Rv, c = 1e12, 210., 9.; rs = Rv / c; rr = np.exp(np.linspace(np.log(.02), np.log(4e6), 6000)); g = lambda x: np.log1p(x) - x / (1 + x); d0 = M / (4 * np.pi * rs ** 3 * g(c))
def wb(t):
    x = t / rs
    if x < 1: a = np.arctanh(np.sqrt((1 - x) / (1 + x))) / np.sqrt(1 - x * x); s = (1 - 2 * a) / (x * x - 1); m = 4 * (2 * a + np.log(x / 2)) / x ** 2
    else: a = np.arctan(np.sqrt((x - 1) / (1 + x))) / np.sqrt(x * x - 1); s = (1 - 2 * a) / (x * x - 1); m = 4 * (2 * a + np.log(x / 2)) / x ** 2
    return rs * d0 * (m - 2 * s) / 1e6
P("NFW, no edge", np.abs(rings(rr, g(rr / rs) / g(c), M, ED) / area(wb) - 1).max(), 2e-3)
# 2 the law at mu = 0: flat curve far out, and the family tends to it as mu falls
Mb = 5e10; r = np.exp(np.linspace(np.log(.05), np.log(600), 900)); m = law_mass(r, Mb, a0); P("law: v^4 / (G M a0) at 600 kpc less its next term", abs(G * Mb * m[-1] / .6) ** 2 / (G * Mb * a0) - 1 - G * Mb * m[-1] / .6 / a0 / .6, .01)
for mu in (.02, .1):
    kb = mu ** 2 * G * Mb / a0; o = H.family(kb, np.geomspace(1e-5, .3, 400)); o = o[np.argsort(o[:, 2])]; C, l = np.interp(20, o[:, 2], o[:, 0]), np.interp(20, o[:, 2], o[:, 1]); x, mm = H.profile(kb, C, l); L = law_mass(x / mu * 1e3, Mb, a0); print(f"   mu {mu}: X 20 ends at {np.exp(l) / mu * 1e3:.0f} kpc; the law's own radius for it {np.interp(21, law_mass(r, Mb, a0), r):.0f}; largest departure from the law inside {np.abs(mm / L - 1).max():.3f}")
# 3 an independent solution of one halo with another integrator, inside and outside
for mu, X in ((2.3, 40.), (3.5, 60.), (6.3, 15.)):
    kb = mu ** 2 * G * Mb / a0; o = H.family(kb, np.geomspace(1e-3, 3, 400)); o = o[np.argsort(o[:, 2])]; C, l = np.interp(X, o[:, 2], o[:, 0]), np.interp(X, o[:, 2], o[:, 1]); xc = np.exp(l)
    a = solve_ivp(lambda x, y: [-u_of(y[1] / x ** 2), y[0] * x * x], [1e-4, xc], [kb / 1e-4 + C, kb], rtol=1e-10, atol=1e-14, method="LSODA").y[:, -1]; u = u_of(a[1] / xc ** 2); K = xc ** 2 * u / (1 + u)
    b = solve_ivp(lambda x, y: [-(y[1] / x ** 2) / (1 - y[1] / x ** 2), -y[0] * x * x], [xc, xc + 6], [a[0], K], rtol=1e-11, atol=1e-16, method="LSODA").y[:, -1]
    s2 = solve_ivp(lambda x, y: [-(y[1] / x ** 2) / (1 - y[1] / x ** 2), -y[0] * x * x], [xc, xc + 6], [a[0] * 1.01, K], rtol=1e-11, atol=1e-16, method="LSODA").y[:, -1]
    x6 = xc + 6; miss = lambda y: y[0] - y[1] * 1 / (x6 * (1 + x6)); P(f"mu {mu}, X {X}: X from the other integrator", abs(u * xc ** 2 / kb - 1 - X) / X, .01); P("   growing part far outside, as a share of S at the edge", abs(miss(b) / (miss(s2) - miss(b))) * .01, .01)
# 4 CLF3's term
for th in (.8,):
    T = Term(th); S = np.array([1e-4, 1e-2, .3, 3.]); u1 = T.u1(S); w = []
    s = lambda u, v: th * min(u / (1 + u), Jp(v) - Jp(u)); eta = lambda u, S_: quad(s, u, T.u1(S_), args=(T.u1(S_),), points=[Jp(T.u1(S_))] if u < Jp(T.u1(S_)) else None, epsabs=0, epsrel=1e-10)[0]
    P("eta(0,S) = S^2/2", max(abs(eta(0, a) / (a * a / 2) - 1) for a in S), 1e-3)
    e = []
    for a in (.01, .3):
        v = float(T.u1(a)); us = Jp(v)
        for u in (us * .5, .5 * (us + v), v * .95):
            F = u / (1 + u) - s(u, v); uu, eS = T.outside(np.array([F]), np.array([a])); h = 1e-4 * a; num = (eta(u, a + h) - eta(u, a - h)) / 2 / h; e.append(max(abs(uu[0] / u - 1), abs(eS[0] / num - 1)))
    P("term: u and eta_S against differences of eta itself", max(e), 5e-3)
print("ALL PASS" if all(ok) else "SOME FAIL")
