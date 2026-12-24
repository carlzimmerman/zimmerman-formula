#!/usr/bin/env python3
"""MWF1, after the fact, no vote: the stiff limit. If the push's lines cannot bend or shear, the cold part is a ball whose mass inside r follows from the law for the ordinary mass inside r
(D = law(G Mb(<r)/r^2) - G Mb(<r)/r^2, M_cold(<r) = D r^2/G). Same data, priors and word rule as the lane.   python3 -B mwf1_stiff.py -> mwf1_stiff.out"""
import os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mwf1.py")).read().split('if __name__ == "__main__":')[0])
RS = np.r_[RIN, np.hypot(ROFF, ZK)]                                       # where the ball's mass is needed
xc, wc = np.polynomial.legendre.leggauss(48)
def inside(rho, rmax=RS):
    """mass inside each r: shells in r, angle split so that the thin layer is resolved"""
    e = np.unique(np.r_[0, np.geomspace(.02, 60, 260), rmax]); s, ds = .5 * (e[1:] + e[:-1]), np.diff(e); xg, wg = np.polynomial.legendre.leggauss(3); m = np.zeros(len(s))
    for a, b in zip(xg, wg):
        q = s + .5 * ds * a; cut = np.array([0, .01, .03, .08, .2, .5, 1.]); av = 0
        for lo, hi in zip(cut[:-1], cut[1:]): c = .5 * (hi + lo) + .5 * (hi - lo) * xc; av = av + (rho(q[:, None] * np.sqrt(1 - c ** 2), q[:, None] * c) * (.5 * (hi - lo) * wc)).sum(1)
        m += .5 * b * ds * 4 * np.pi * q ** 2 * av
    c = np.r_[0, np.cumsum(m)]; return np.interp(rmax, e, c), c[-1]
gr = grid(); RD = np.linspace(1.6, 3.6, 21); k = gr.cell_mass(SH.make_comp("E", 1.0, 0.0, 2.6)).sum() / inside(SH.make_comp("E", 1.0, 0.0, 2.6))[1]      # the unit of the grid's masses, both halves
DS = CubicSpline(RD, np.array([inside(SH.make_comp("E", 1.0, 0.0, x))[0] for x in RD])); BU = inside(lambda R, z: 1e10 * SH.M.bulge_unit(R, z))[0] / 1e10; GA = inside(FB.rho_gas)[0]
def mb(p): return p[1] * DS(p[0]) + p[2] * BU + p[3] * GA
_old = pred
def pred(kind, foot, p, q=None, eps=.003):
    if kind != "stiff": return _old(kind, foot, p, q, eps)
    M = U * mb(p); g = G * M / RS ** 2; m = (law(g, A0[foot], eps) - g) * RS ** 2 / G; return ball(newton(p), m[:3], m[3:])
if __name__ == "__main__":
    # unit check: the pull of the ordinary matter far out must be G M / r^2 with the same unit
    p = PRI[0]; n = newton(p); tot = [inside(f)[1] for f in (SH.make_comp("E", 1.0, 0.0, 2.6), lambda R, z: 1e10 * SH.M.bulge_unit(R, z), FB.rho_gas)]; far = G * (p[1] * tot[0] + p[2] * tot[1] / 1e10 + p[3] * tot[2]) / RIN[2] ** 2
    U = 1e9 if abs(n[2] / far / 1e9 - 1) < .1 else 1.; P("After the fact, no vote. Unit factor %g; pull at 50 kpc from the field %.4g, from the mass inside %.4g (a disc pulls a little more than a ball: %.3f)" % (U, n[2], far * U, n[2] / far / U)); P("ratio of the grid's mass unit to this one %.4g" % k)
    for f in FT:
        o = fit("stiff", f); P("  stiff limit, %-10s %s" % (f, line(o)))
        for nm, kw in (("one error of 5 per cent common to the pulls", .05),):
            b = min((dict(fit("stiff", f, dK=(K * (1 + kw * a), EK * (1 + kw * a))), a=a) for a in np.linspace(-3, 3, 25)), key=lambda o: o["chi2"] + o["a"] ** 2); P("     %s: %.1f, pulls x%.2f" % (nm, b["chi2"] + b["a"] ** 2, 1 + kw * b["a"]))
        o = fit("round", f); P("  round reading, %-8s %s" % (f, line(o)))
    open(os.path.join(HERE, "mwf1_stiff.out"), "w").write("\n".join(LOG) + "\n")
else: U = 1.
