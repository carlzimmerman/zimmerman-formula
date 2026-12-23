"""CXC4, after the fact: why known answer (a) is missed at the outermost rings. The hold equation solved in one dimension, on shells of 0.5 kpc, for the halo's own charge as the round solution gives it, and for the same charge spread over half a cell in and out (as every run starts).
  python3 -W ignore -B cxc4_layer.py          writes cxc4_layer.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
import numpy as np
from scipy.linalg import solve_banded
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import cxc4 as Q
LG = []
def out(x): print(x, flush=True); LG.append(x)
def solve(h, mu, th, a0, half, dr=.0005, rmax=2.5):
    """div(nu grad Xi) - mu^2 w Xi = 4 pi G N in shells; the coefficients taken from the last round, half new, half old"""
    n = int(rmax / dr); e = np.arange(n + 1) * dr; m = .5 * (e[1:] + e[:-1]); r0 = np.r_[0, np.cumsum(np.full(6000, h["r"][1] - h["r"][0]))]; M0 = np.r_[0, np.cumsum(h["rho"] * h["vol"])]
    if half: q = r0[1:] * .5 + r0[:-1] * .5; up, dn = q + half, np.maximum(q - half, 0); rho = (np.interp(up, r0, M0) - np.interp(dn, r0, M0)) / (4 * np.pi / 3 * (up ** 3 - dn ** 3)); M0 = np.r_[0, np.cumsum(rho * h["vol"])]; M0 *= h["Mc"] / M0[-1]
    src = Q.G * np.diff(np.interp(e, r0, M0)); vol = (e[1:] ** 3 - e[:-1] ** 3) / 3; psi = np.interp(m, h["redge"], np.where(h["redge"] <= h["R"], h["psi"], 0.)); lim = h["R"]; tail = m > lim; psi[tail] = psi[~tail][-1] * np.exp(-mu * (m[tail] - lim)); nu_, w_ = None, None
    for k in range(4000):
        u = np.zeros(n + 1); u[1:-1] = np.abs(np.diff(psi)) / dr / a0; Sf = np.zeros(n + 1); Sf[1:-1] = mu * .5 * (psi[1:] + psi[:-1]) / a0; Sc = mu * psi / a0; uc_ = .5 * (u[1:] + u[:-1]); f = lambda S, x: Q.np.interp(S * S / (2 * th), Q._q, Q._u)
        u1 = f(Sf, u); uc = u1 ** 2 / (1 + u1); A = u / (1 + u); s = np.where(u < uc, th * A, np.where(u < u1, th * (uc - (u - A)), 0.)); nu = 1 / (1 + u) - s / np.maximum(u, 1e-9); nu[0] = 1 - th; u1 = f(Sc, uc_); uc = u1 ** 2 / (1 + u1); w = np.where(uc_ < uc, 1., np.where(uc_ < u1, (u1 - uc_) / np.maximum(u1 - uc, 1e-12), 0.)); nu_ = nu if nu_ is None else .8 * nu_ + .2 * nu; w_ = w if w_ is None else .8 * w_ + .2 * w
        c = nu_ * e ** 2 / dr; ab = np.zeros((3, n)); ab[1] = c[:-1] + c[1:] + mu * mu * w_ * vol; ab[1, -1] += c[-1]; ab[0, 1:] = -c[1:-1]; ab[2, :-1] = -c[1:-1]; new = solve_banded((1, 1), ab, src); d = np.abs(new - psi).max() / psi.max(); psi = .5 * psi + .5 * new
        if d < 1e-6 and k > 40: break
    return e, np.r_[0, np.abs(np.diff(psi)) / dr, 0], k, d
if __name__ == "__main__":
    out("push in one dimension against the round solution, per cent, at the outermost rings that the check reads (and 100, 200 kpc)")
    for mu, foot, i, cell in ((3.5, "alt", 0, .03), (5., "canonical", 0, .03), (6.3, "canonical", 0, .026), (6.3, "canonical", 0, .0173), (8., "canonical", 1, .026), (10., "canonical", 0, .026)):
        h = Q.halo(mu, .5, foot, i); at = np.arange(.1, h["R"] - cell, .025); rows = []
        for half in (0., cell / 2):
            e, p, k, d = solve(h, mu, .5, Q.A0[foot], half); v = [100 * (np.interp(a, e, p) / np.interp(a, h["redge"], h["push"]) - 1) for a in at]; rows.append((v, k, d))
        out(f"  {mu:g} per Mpc, {foot}, half {i + 1}, edge {1000 * h['R']:.0f} kpc: charge as it is: " + " ".join("%+.1f" % x for x in [rows[0][0][0]] + rows[0][0][-3:]) + f" ({rows[0][1]} rounds, {rows[0][2]:.0e}) | spread over {1000 * cell / 2:.1f} kpc in and out: " + " ".join("%+.1f" % x for x in [rows[1][0][0]] + rows[1][0][-3:]) + f" ({rows[1][1]} rounds, {rows[1][2]:.0e})")
    import functools, cxc4_finer as F
    Q.inner, Q.outer = functools.partial(Q.inner, dr=.0001), functools.partial(Q.outer, dr=.001); keep = {}
    def fine(mu, th, foot, i, fgas=.17, ml=1.):
        k = (mu, th, foot, i)
        if k not in keep: keep[k] = Q.rest(mu, th, Q.A0[foot], Q.ML[i], (.15, .10)[i], fgas)
        return keep[k]
    old = Q.halo; out("\nthe round solution in steps of 0.1 kpc instead of 0.4 (in the thin outer layer the coarse steps miss about a per cent of the charge, and the law's function makes five per cent of push out of one per cent of charge)")
    for mu, foot, i in ((3.5, "alt", 0), (3.5, "alt", 1), (5., "canonical", 0), (5., "canonical", 1), (6.3, "canonical", 0), (6.3, "canonical", 1), (6.3, "alt", 0), (8., "canonical", 0), (8., "canonical", 1), (8., "alt", 0), (8., "alt", 1), (10., "canonical", 0), (10., "canonical", 1)):
        c, h = old(mu, .5, foot, i), fine(mu, .5, foot, i); cell = .03 if h["R"] >= .42 else .026; at = np.arange(.1, h["R"] - cell, .025); e, p, k, d = solve(h, mu, .5, Q.A0[foot], 0.); one = max(abs(100 * (np.interp(a, e, p) / np.interp(a, h["redge"], h["push"]) - 1)) for a in at); Q.halo = fine; R, m, v, res = F.check(mu, foot, i, cell); Q.halo = old
        out(f"  {mu:g} per Mpc, {foot}, half {i + 1}: edge {1000 * c['R']:.1f} -> {1000 * h['R']:.1f} kpc, cold mass {c['Mc']:.3f} -> {h['Mc']:.3f}; one dimension: worst {one:.1f} per cent; **the grid of the runs ({1000 * cell:.0f} kpc): worst {100 * m:.1f} per cent, {'PASS' if m < .05 else 'FAIL'}**, at the outermost ring {100 * v[-1]:+.1f}")
    out("CXC4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/cxc4_layer.out", "w").write("\n".join(LG) + "\n")
