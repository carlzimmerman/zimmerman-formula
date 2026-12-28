"""By hand, before any graded run of galaxies inside clusters: where does the push of the closed surface take hold? python3 -W ignore neck_by_hand.py [<gal_ folder>]
The surface round a galaxy in a cluster ends at a neck: the place where it opens towards the cluster. The level of the WHOLE surface is the potential at that one point. So matter near the neck moves the whole edge.
dE = 1/(4 pi G) x sum over the edge of e x (rise of the potential at the neck - rise at the edge)/(slope of the potential there). The part with the neck is the pull of a point of mass  M_neck = sum over the edge of e/(4 pi G slope); the edge pushes away with the same mass spread out.
e = A g_c - a0 A + a0^2 ln(1 + A/a0), law fully on inside. Two ways to count A and g_c: 'whole pull' = with the cluster's even pull on the galaxy; 'free fall' = less the mean pull on the matter inside, as the potential is weighed. Pulls inside by the law's formula, no field solved."""
import math, os, pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; K = H.parents[1]; sys.path[:0] = [str(K / 'zones'), str(K / 'clusters')]; sys.argv = ['x', 'none']
import second_zones as Z
G, A0 = Z.G, Z.A0; W = H.parents[6] / '_external_data' / 'one_pull_settled_weigh'
class Pair:
    """galaxy at 0, cluster at +D; potential, pull and density of all matter"""
    def __init__(s, f, x, D, cl=14.25):
        s.g, s.c, s.D = Z.Light(f, x, 1), Z.Heavy(cl), D; r = np.geomspace(.02, 20000, 6000); s.lr = np.log(r); s.t = []
        for m in (lambda r: s.g.m(r, None), lambda r: s.c.m(np.maximum(r, 1.))): a, b = m(r); f_ = G * (a + b) / r; p = np.concatenate([[0], np.cumsum((f_[1:] + f_[:-1]) / 2 * np.diff(s.lr))]); rho = np.maximum(np.gradient(a + b, s.lr), 0) / (4 * math.pi * r**3); s.t.append((p - p[-1], a, b, rho))
    def at(s, X, Y):
        o = []
        for k, (dx, R) in enumerate(((X, np.hypot(X, Y)), (X - s.D, np.hypot(X - s.D, Y)))): R = np.maximum(R, .03); l = np.log(R); p, a, b, rho = (np.interp(l, s.lr, q) for q in s.t[k]); o.append((p, -G * a * dx / R**3, -G * a * Y / R**3, -G * b * dx / R**3, -G * b * Y / R**3, rho))
        return [u + v for u, v in zip(*o)]       # potential, ordinary pull x y, cold pull x y, density
def surface(P, top, nr=700, nm=160):
    """the closed surface: mean pull on what is inside, level of the lower neck, edge along each ray"""
    r = np.geomspace(.5, top, nr); u, w = np.polynomial.legendre.leggauss(nm); X, Y = r[:, None] * u, r[:, None] * np.sqrt(1 - u * u); N, bx, by, cx, cy, rho = P.at(X, Y); ax = np.linspace(.02, 1, 4000) * top; f, b = P.at(ax, 0 * ax)[0], P.at(-ax, 0 * ax)[0]; F = G * sum(P.c.m(P.D)) / P.D**2; dm = 2 * math.pi * rho * r[:, None]**3 * math.log(r[1] / r[0]) * w
    for it in range(40):
        i, j = np.argmax(f + F * ax), np.argmax(b - F * ax); lv = [(f + F * ax)[i], (b - F * ax)[j]]; k = int(np.argmin(lv)); Nc = lv[k]; neck = ax[i] if k == 0 else -ax[j]; ins = np.minimum.accumulate((N + F * X < Nc), 0); new = float((dm * ins * (bx + cx)).sum() / (dm * ins).sum()); done = abs(new - F) < 1e-5 * abs(F); F = .5 * F + .5 * new
        if done: break
    q = N + F * X; n = ins.sum(0).clip(1, nr - 1); a, c = q[n - 1, range(nm)], q[n, range(nm)]; re = np.exp(np.log(r[n - 1]) + np.clip((Nc - a) / (c - a), 0, 1) * math.log(r[1] / r[0])); return dict(F=F, Nc=Nc, neck=neck, other=max(lv) - Nc, r=r, u=u, w=w, re=re, M=float((dm * ins).sum()), dm=dm * ins, X=X, Y=Y)
law = lambda g, a: g / 2 + np.sqrt(g * g / 4 + a * g)
def price(P, s, a0, free, X, Y):
    N, bx, by, cx, cy, _ = P.at(X, Y)
    if free: B, C = [(s['dm'] * P.at(s['X'], s['Y'])[k]).sum() / s['dm'].sum() for k in (1, 3)]; bx, cx = bx - B, cx - C
    g = np.hypot(bx, by) + 1e-9; A = law(g, a0); return A * (bx * cx + by * cy) / g - a0 * A + a0**2 * np.log1p(A / a0)
def push(P, s, e, places, soft):
    """potential of the push at places (x, y) for a lump of width soft"""
    u, w, re = s['u'], s['w'], s['re']; xe, ye = re * u, re * np.sqrt(1 - u * u); _, bx, by, cx, cy, _ = P.at(xe, ye); sl = -((bx + cx - s['F']) * u + (by + cy) * np.sqrt(1 - u * u)); sl = np.maximum(sl, 1e-3 * np.median(sl)); wt = 2 * math.pi * re**2 * w * e / sl / (4 * math.pi * G); ph = (np.arange(24) + .5) / 24 * math.pi; o = []; m = s['dm'].ravel(); k = m > 1e-9 * m.sum(); mx, my, m = s['X'].ravel()[k], s['Y'].ravel()[k], m[k]; k = np.random.default_rng(0).choice(len(m), 6000, p=m / m.sum()); mx, my = mx[k], my[k]
    for x, y in places:
        nk = -G / math.sqrt((x - s['neck'])**2 + y * y + soft**2); ed = (-G / np.sqrt((x - xe[:, None])**2 + (y - ye[:, None] * np.cos(ph))**2 + (ye[:, None] * np.sin(ph))**2 + soft**2)).mean(1); dF = np.mean([G * (x - mx) / ((x - mx)**2 + (y - my * np.cos(t))**2 + (my * np.sin(t))**2 + soft**2)**1.5 for t in ph[::4]]); o.append(float((wt * (nk + dF * s['neck'] - ed - dF * xe)).sum()))
    return np.array(o), float(wt.sum())
def heat(c, D): r = np.geomspace(D, 6000, 500); m = c.m(r); rho = np.gradient(m[0], r) / r**2; return float(np.trapz(rho * G * (m[0] + m[1]) / r**2, r) / rho[0])
if __name__ == '__main__':
    if mine: Z.KZ = W / mine[0]
    for f in A0:
        for x in (10., 11., 11.5):
            for D in (2000., 1000.):
                P = Pair(f, x, D); s = surface(P, .6 * D); up, dn = surface(Pair(f, x, 1.02 * D), .6 * D), surface(Pair(f, x, .98 * D), .6 * D); hot = heat(P.c, D); xe, ye = s['re'] * s['u'], s['re'] * np.sqrt(1 - s['u']**2); R = abs(s['neck']); side = float(s['re'][len(s['re']) // 2]); own = float(sum(P.g.m(side, None)))
                print(f'[{f}] 10^{x:g} Msun at {D:.0f} kpc: neck at {s["neck"]:+.0f} kpc, edge at the side {side:.0f} kpc, all mass inside 10^{math.log10(s["M"]):.2f}; ' + 'even pull {:.2f} a0'.format(s['F'] / A0[f]))
                for free in (False, True):
                    e = price(P, s, A0[f], free, xe, ye); q, Mn = push(P, s, e, [(s['neck'], 0.), (s['neck'] * 1.25, 0.), (0., 0.), (0., side), (-s['neck'], 0.)], R / 10); whole = -float((2 * math.pi * s['re']**2 * s['w'] * e * (up['re'] - dn['re'])).sum()) / (4 * math.pi * G) / (.04 * D) / s['M']; print(f'     {"free fall " if free else "whole pull"}: neck pulls like 10^{math.log10(abs(Mn) + 1):.2f} Msun{" (away)" if Mn < 0 else ""}; push over the heat of the gas, smoothed over a tenth of that way: at the neck {q[0] / hot:+.2f}, a quarter further out {q[1] / hot:+.2f}, middle {q[2] / hot:+.2f}, side of the edge {q[3] / hot:+.2f}, opposite neck {q[4] / hot:+.2f}; on the galaxy as a whole {whole / s["F"]:+.3f} of the cluster\'s pull (+ is outward)', flush=True)
