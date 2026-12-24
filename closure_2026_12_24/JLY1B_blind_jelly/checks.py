"""JLY1B checks: calm fluid back at small alpha, no movement, grid and order halving, force balance by finite differences, squeeze convergence."""
from jelly import *
from field import Grid, rho_model
import time
def pr(*a): print(*a, flush=True)
def sun(J, k): o = np.argsort(RK); return np.interp(R0, RK[o], k[o])
if __name__ == "__main__":
    P0 = [("prior centres", (2.6, 33.1, 1.3e10, 1.)), ("short light disc", (1.83, 24., 1.8e10, .7))]
    gr = Grid(); B = Jelly(); FI = {"twice the shells": Jelly(60, (120, 800, 120)), "twice the orders": Jelly(120), "twice both": Jelly(120, (120, 800, 120)), "half the orders": Jelly(30)}
    for nm, p in P0:
        mc = gr.mass(rho_model(*p)); M = 2 * mc.sum()
        for f in A0:
            pr("\n==", nm, f); v2, kz = gr.read(gr.solve(mc, A0[f])); v, k = np.sqrt(v2), kz / KU
            for a in (.0001, .001):
                x, y = predict(("jelly", a), p, f, J=B); pr("alpha", a, "V", x.round(2), "exact fluid", v.round(2), "ratio-1", (x / v - 1).round(4), "pull minus exact: min %.2f max %.2f rms %.2f; at Sun %.2f / %.2f" % ((y - k).min(), (y - k).max(), np.sqrt(((y - k) ** 2).mean()), sun(B, y), sun(B, k)))
            x, y = predict(("jelly", None), p, f, J=B); u, w = predict("round", p, f); pr("no movement V", x.round(2), "round reading", u.round(2), "pull diff max %.2f" % np.abs(y - w).max(), "at Sun %.2f / %.2f" % (sun(B, y), sun(B, w)))
            x, y = predict(("jelly", 1e6), p, f, J=B); u, w = predict(("jelly", None), p, f, J=B); pr("alpha 1e6 against no movement: V %.4f pull %.4f" % (np.abs(x - u).max(), np.abs(y - w).max()))
            t = time.time(); x, y = predict(("jelly", 1.), p, f, J=B); pr("alpha 1 V", x.round(2), "pull at Sun %.2f" % sun(B, y), "%.2f s" % (time.time() - t))
            for a in (1., .0001):
                x, y = predict(("jelly", a), p, f, J=B)
                for n, J in FI.items(): u, w = predict(("jelly", a), p, f, J=J); pr("  alpha", a, n, "largest change: V %.3f km/s pull %.3f" % (np.abs(u - x).max(), np.abs(w - y).max()))
    # force balance across r, written out in the plane (r, theta), strains by differences from the displacement itself
    J = FI["twice both"]; f = "canonical"; J.solve(P0[0][1], A0[f]); r = np.geomspace(4, 20, 1201); th = np.linspace(.6, 1.5, 1201); mu = np.cos(th); pl, q, e = leg(J.lmax, mu); sn = np.sin(th); k = J.ls <= 40
    v, dv = J.at(J.y[:, :, 0], r); psi, dps = J.at(J.y[:, :, 2] - J.y[:, :, 1], r); L = J.ls * (J.ls + 1.)
    lr = np.log(r); Rr = np.interp(lr, J.tq.ravel(), J.bg[4].ravel()); W = np.interp(lr, J.tq.ravel(), J.bg[5].ravel())
    U = -r * r * dv + Rr * r * r * dps / (W * L[:, None]); Pl, Pt = pl[J.ls][k], -(q[J.ls] * sn)[k]
    ur = U[k].T @ Pl; ut = (r * v[k]).T @ Pt; ps = psi[k].T @ Pl; dr = lambda a: np.gradient(a, lr, axis=0) / r[:, None]; dt = lambda a: np.gradient(a, th, axis=1); rr = r[:, None]; Wc = W[:, None]
    ert = .5 * (dr(ut) - ut / rr + dt(ur) / rr); sq = (dt(ut) - ut / np.tan(th)) / rr; srt, st = 2 * Wc * ert, Wc * sq
    e1 = Rr[:, None] * dr(ps) + dt(srt * sn) / sn / rr; a1 = Rr[:, None] * dr(ps)
    e2 = Rr[:, None] * dt(ps) / rr + dr(srt * rr ** 3) / rr ** 3 + (dt(st * sn) / sn + st / np.tan(th)) / rr; a2 = Rr[:, None] * dt(ps) / rr
    c = (slice(20, -20), slice(20, -20)); pr("\nforce balance (orders to 40), rms residual over rms term: radial %.2g, sideways %.2g" % (np.sqrt((e1[c] ** 2).mean() / (a1[c] ** 2).mean()), np.sqrt((e2[c] ** 2).mean() / (a2[c] ** 2).mean())))
    pr("\nsmall alpha against the exact fluid with only a share d of the not-round matter switched on (does first order against exact explain the pull difference?)")
    g2 = Grid(320, 300); p = P0[0][1]; full = rho_model(*p); J = FI["twice the orders"]
    for f in A0:
        J.solve(p, A0[f], EPS, 1e-4); lr, rb = J.tq.ravel(), J.Sl[0].ravel() / FPG; cv, ck = J.cold(RV, 0.)[0], J.cold(RK, ZK)[1]; y = J.y; J.y = None
        bar = lambda R, z: np.exp(np.interp(np.log(np.hypot(R, z)), lr, np.log(rb))); vn = F.newt(p)
        fl = lambda d: g2.read(g2.solve(g2.mass(lambda R, z: bar(R, z) + d * (np.nan_to_num(full(R, z)) - bar(R, z))), A0[f])); z = fl(0.)
        from scipy.interpolate import CubicSpline
        gb = lambda r: CubicSpline(J.te, J.m_e)(np.log(r)) / r ** 2
        nv = vn[:3] - gb(RV) * RV + (cv - J.cold(RV, 0.)[0]) * RV; rs = np.hypot(RK, ZK); nk = vn[3:46] - gb(rs) * ZK / rs + ck - J.cold(RK, ZK)[1]; J.y = y
        for d in (.05, .2, 1.):
            a = fl(d); dv, dk = (a[0] - z[0]) / d, (a[1] - z[1]) / d; pr(f, "d", d, "exact/first order: speed squared, not-round part", (dv / nv).round(3), "pull, not-round part, first order minus exact: rms %.2f max %.2f" % (np.sqrt((((nk - dk) / KU) ** 2).mean()), np.abs((nk - dk) / KU).max()))
