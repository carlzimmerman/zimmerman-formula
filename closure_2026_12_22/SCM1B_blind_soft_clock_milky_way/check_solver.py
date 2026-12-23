"""Second path for the solver: scipy with root finding on the raw equations (no tables), for halos from scm1b's own list; and the best halo of each asked setting."""
import pickle, os, numpy as np, solver as sv, scm1b as b
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
def u1(S, th): return np.exp(brentq(lambda l: np.log(sv.GG(np.exp(l))) - np.log(S * S / (2 * th)), -25, 12, xtol=1e-13))
def parts(u, S, th):
    a = u1(S, th); c = a * a / (1 + a); s = th * min(u / (1 + u), c - u * u / (1 + u)) if u < a else 0.
    return u * u / (1 + u) + s, (1. if u < c else (a - u) / (a - c) if u < a else 0.)
def run(m, th, rc, rsh, rout, Sc):
    """raw equations in units of r_M: returns ln S at the shell's end + stretch, for charge as listed"""
    law = lambda r: (r**-2 + np.sqrt(r**-4 + 4 * r**-2)) / 2; Mc = rc**2 * law(rc)
    def gap(r, y):
        S = m * max(y[0], 1e-10); u = brentq(lambda v: v - parts(v, S, th)[0] - max(y[1], 0) / r**2, 0, 50, xtol=1e-14); return [-u, -r * r * m * S * parts(u, S, th)[1]]
    def rest(r, y):
        S = m * y[0]; u = brentq(lambda v: parts(v, S, th)[0] - y[1] / r**2, 0, 50, xtol=1e-14); return [-u, r * r * m * S * parts(u, S, th)[1]]
    kw = dict(rtol=1e-8, atol=1e-11, method="RK45"); q = solve_ivp(gap, (rc, rsh), [Sc / m, Mc - 1], **kw); W, Z = q.y[:, -1]; ush = -gap(rsh, [W, Z])[0]
    q = solve_ivp(rest, (rsh, rout), [W, rsh**2 * ush - Z], **kw); W, Q = q.y[:, -1]; u = -rest(rout, [W, Q])[0]; M = rout**2 * u
    ends = []
    for e in (-1e-2, 1e-2):              # a little less or more flux at the end: the clock must miss zero on opposite sides
        ev1 = lambda r, y: y[0] - 1e-9; ev2 = lambda r, y: y[1] - 1e-9; ev1.terminal = ev2.terminal = True
        q = solve_ivp(gap, (rout, rout * 60), [W, (M - Q) * (1 + e)], events=(ev1, ev2), **kw); ends.append("W runs out" if len(q.t_events[0]) else "flux runs out" if len(q.t_events[1]) else "neither")
    return ush * rsh**2 / Mc, M - 1, ends
H = pickle.load(open(os.path.join(sv.W, "halos.pkl"), "rb"))
for foot, th, mu, X in (("canonical", .5, 6.3, 20), ("canonical", .95, 7, 7), ("alt", .5, 10, 40), ("alt", .25, 8, 15)):
    rM = np.sqrt(b.G * b.bary("census", foot)[1] * b.MS / b.A0[foot]) / b.K; m = mu * rM / 1000; sv.use(th)
    o = sv.halos(m, np.ones(1), b.RS, fr=np.array([1.]), h=.002); o = o[o[:, 0] == 1]; p = o[np.abs(o[:, 4] - X).argmin()]
    a = (p[1]**-2 + np.sqrt(p[1]**-4 + 4 * p[1]**-2)) / 2; Sc = np.sqrt(2 * th * float(sv.GG(np.array(a))))
    x = run(m, th, p[1], p[2], p[3], Sc)
    print("%s theta %g mu %g: core %.2f shell %.2f-%.2f X %.3f | scipy: u r^2/M at the shell's start %.5f, X %.3f, outside with 1%% less / more flux: %s" % (foot, th, mu, *(p[1:4] * rM), p[4], x[0], x[1], x[2]))
for th in (.95, .5):
    sv.use(th); print("tail, theta %g: -d ln(x S)/dx of the outside solution where S is small:" % th, end=" ")
    for S in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5): print("S=%g: %.3f" % (S, sv.L.udec(20., S) / S - 1 / 20.), end="; ")
    print("(1/sqrt(1-theta) = %.2f)" % (1 / np.sqrt(1 - th)))
ix, D, s = b.data(); C = b.Count(ix, D, s)
for foot in b.A0:
    chi, arg = b.grade(C, H, foot); print("\n%s: best halo of each asked setting: theta mu | core fraction, core end, shell from, to, X, y, c, t | pull dip" % foot)
    for th in b.TH:
        for mu in b.ASK: p = arg[th, mu]; c, t = C.ct(p[6:20]); print("  %4g %4g | %4g %6.1f %6.1f %6.1f %6.1f  %+.2f %+.3f %+.3f | %.2f" % (th, mu, *p[:5], p[20], c, t, p[5]))
print("\nno vote: least S over the asked settings if the halo must hold at least X times the ordinary matter")
for foot in b.A0:
    ref = min(b.score(C, H, foot)[5], 1e9); print(" ", foot, end=": ")
    for X in (0, 10, 15, 20, 30, 50, 100):
        h2 = {k: v[v[:, 4] >= X] for k, v in H.items() if k[:2] == ("census", foot)}; S = np.sqrt(np.maximum(b.grade(C, h2, foot)[0] - ref, 0))[:, [2, 3, 4, 5]]; i, j = np.unravel_index(S.argmin(), S.shape)
        print("X>=%g: %.2f (theta %g, mu %g)" % (X, S.min(), b.TH[i], b.ASK[j]), end="; ")
    print()
