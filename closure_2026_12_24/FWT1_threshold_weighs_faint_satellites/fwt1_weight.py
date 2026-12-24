"""FWT1, question 1 (FROZEN_CRITERIA.md section 2): the star speeds that the theory's own resting charge gives SDR1's 26 satellites, threshold and all. Nothing is fitted.
  python3 -B fwt1_weight.py -> fwt1_weight.out / .json.   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); SDR = os.path.join(HERE, "..", "SDR1_satellites_under_the_drag"); sys.path.insert(0, SDR)
import numpy as np, sdr1_orbits as o
G, A0, D0, EPS = o.G, o.A0, o.D0, .003; T = lambda y, x: float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(x))); LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))
def rest(gb, a0, d0=D0, eps=EPS):
    """whole pull at rest: g = g_stars + a0 D, D = max(d0, E/(1+E)) + eps E, E = g/a0; solved on each branch in closed form"""
    b = gb / a0; lo = (b + d0) / (1 - eps); A = 1 - eps; q = b + eps; hi = (q + np.sqrt(q * q + 4 * A * b)) / (2 * A)   # hi: E^2/(1+E) - eps E = b
    return a0 * np.where(hi / (1 + hi) >= d0, hi, lo)
def plummer(M, a, r): return G * M * r / (r * r + a * a) ** 1.5
def spread(pull, a):
    """spread along the line of sight of a Plummer ball's stars inside its projected half-light radius a: nu s^2 = Int nu g dr, each shell weighted by its part inside the cylinder"""
    r = np.geomspace(1e-4 * a, 1e3 * a, 6000); nu = (1 + (r / a) ** 2) ** -2.5; g = pull(r); f = nu * g; seg = .5 * (f[1:] + f[:-1]) * np.diff(r); ns = np.r_[np.cumsum(seg[::-1])[::-1], 0]
    w = np.where(r <= a, 1., 1 - np.sqrt(np.maximum(1 - (a / r) ** 2, 0))); return math.sqrt(T(ns * w * r * r, r) / T(nu * w * r * r, r))
def model(z, foot, d0=D0, light=1., edge=None):
    a, M = z["Rh"], z["Ms"] * light; a0 = A0[foot]
    def pull(r):
        g = rest(plummer(M, a, r), a0, d0)
        if edge: re = edge * 1.3048 * a; ge = float(rest(plummer(M, a, np.array([re])), a0, d0)[0] - plummer(M, a, re)); g = np.where(r > re, plummer(M, a, r) + ge * (re / r) ** 2, g)
        return g
    return spread(pull, a)
def nfw(z, M=1e9, c=21.):
    r2 = (3 * M / (4 * math.pi * 200 * 126.1)) ** (1 / 3); rs = r2 / c; m = lambda x: np.log1p(x) - x / (1 + x); return spread(lambda r: plummer(z["Ms"], z["Rh"], r) + G * M * m(r / rs) / m(c) / r ** 2, z["Rh"])
def Ez(t):
    """H(z)/H0 a time t Gyr ago, flat, Omega_m 0.315, H0 67.4"""
    a = np.linspace(1, .05, 40000); H = np.sqrt(.315 / a ** 3 + .685); tb = np.r_[0, np.cumsum(.5 * (1 / (a * H)[1:] + 1 / (a * H)[:-1]) * -np.diff(a))] * 977.8 / 67.4; return float(np.interp(t, tb, H))
def grade(Z, s, low=False):
    ob = np.array([z["sig"] - (z["esig"] if low else 0) for z in Z]); e = np.array([z["esig"] for z in Z]); s = np.array(s); off = (ob - s) / np.sqrt(e ** 2 + (.1 * s) ** 2); return float(np.median(np.log10(ob / s))), int((np.abs(off) >= 3).sum()), off, np.log10(ob / s)
def word(g, n, gl): return "THE THRESHOLD GIVES THE WEIGHT" if abs(g) <= .10 and n <= 3 else "PART OF THE WEIGHT" if abs(g) <= .5 * abs(gl) else "NO HELP"
if __name__ == "__main__":
    Z = o.satellites(); OUT = {}; P("FWT1, question 1: %d satellites" % len(Z)); P("known answers")
    # 1: outside integral. sigma^2(r) = GM/(6 sqrt(r^2+a^2)) for a Plummer ball alone; mean over the cylinder by brute force in R and along the line of sight
    R = (np.arange(800) + .5) / 800; u = np.sinh(np.linspace(-9, 9, 6001)); q = R[:, None] ** 2 + u[None] ** 2; nu = (1 + q) ** -2.5; w = np.gradient(u); br = math.sqrt(((nu / (6 * np.sqrt(1 + q)) * w).sum(1) * R).sum() / ((nu * w).sum(1) * R).sum()); me = spread(lambda r: plummer(1 / G, 1., r), 1.)
    check("1 a Plummer ball alone: %.5f by this program, %.5f by brute force" % (me, br), abs(me / br - 1) < .01)
    x = np.geomspace(1e-5, 1e3, 4001); a0 = A0["canonical"]; g = rest(x * a0, a0, 0.) / a0; check("2 no threshold: the law comes back, largest miss %.0e" % np.abs(g * g / (1 + g) - EPS * g - x).max(), np.abs((g * g / (1 + g) - EPS * g - x) / x).max() < 1e-6)
    g = rest(x * a0, a0) / a0; D = g - x; E = np.where(D - EPS * g > D0 * (1 + 1e-12), g, g); bal = np.abs(np.maximum(D0, E / (1 + E)) + EPS * E - D) / D; check("3 push against pull at rest, largest miss %.0e; least cold pull %.4f a0" % (bal.max(), D.min()), bal.max() < 1e-6 and D.min() >= D0)
    import sdr1_body as b; d = []
    for z in Z[:4]: a_ = b.gift(z["Ms"], z["Rh"], z["sig"]); r_, Mc, gg, *_ = b.body(z["Ms"], z["Rh"], a_, 3.); d.append(spread(lambda r: np.interp(r, r_, gg, right=0) * np.where(r > r_[-1], 0, 1), z["Rh"]) / z["sig"])
    check("4 SDR1's measured-weight body gives the measured spread: %s" % " ".join("%.3f" % v for v in d), max(abs(np.array(d) - 1)) < .01)
    P("\n  %-17s %5s %-12s | %-24s | %-24s | %s" % ("name", "pc", "measured", "canonical: law, +threshold, errors off", "alt: the same", "ordinary halo 1e9"))
    S = {f: dict(law=[model(z, f, 0.) for z in Z], thr=[model(z, f) for z in Z]) for f in A0}; N = [nfw(z) for z in Z]; Gd = {f: {k: grade(Z, S[f][k]) for k in S[f]} for f in A0}; gn = grade(Z, N)
    for i in np.argsort([z["Rh"] for z in Z]): z = Z[i]; P("  %-17s %5.0f %5.1f +- %-4.1f | %5.2f %5.2f %+5.1f           | %5.2f %5.2f %+5.1f           | %5.2f %+5.1f%s" % (z["name"], 1e3 * z["Rh"], z["sig"], z["esig"], S["canonical"]["law"][i], S["canonical"]["thr"][i], Gd["canonical"]["thr"][2][i], S["alt"]["law"][i], S["alt"]["thr"][i], Gd["alt"]["thr"][2][i], N[i], gn[2][i], "  classical" if z["classical"] else ""))
    lr = np.log10([z["Rh"] for z in Z]); cl = np.array([bool(z["classical"]) for z in Z])
    for f in A0:
        arr = {json.loads(l)["name"]: json.loads(l).get("gyr", 0.) for l in open(os.path.join(SDR, "sdr1_runs_%s_main.jsonl" % f))}
        gl, nl = Gd[f]["law"][:2]; g, n, off, lo = Gd[f]["thr"]; v = word(g, n, gl); P("\n  %s: law alone G %+.3f, %d of %d off by 3 errors; with the threshold G %+.3f (measured over predicted %.2f), %d off: %s" % (f, gl, nl, len(Z), g, 10 ** g, n, v)); fr = []
        sl = np.polyfit(lr, lo, 1); P("    off by 3 or more: %s; scatter %.3f dex; slope of measured over predicted with size %+.2f; ordinary halo of 1e9: G %+.3f, %d off, scatter %.3f, slope %+.2f" % (", ".join(z["name"] for z, y in zip(Z, off) if abs(y) >= 3) or "none", lo.std(), sl[0], gn[0], gn[1], gn[3].std(), np.polyfit(lr, gn[3], 1)[0]))
        for nm, kw, low in (("stars of 1 per light", dict(light=.5), 0), ("stars of 4 per light", dict(light=2.), 0), ("threshold as at arrival", None, 0), ("edge at 3 half-light radii", dict(edge=3.), 0), ("speeds lower by one error", {}, 1)):
            s = [model(z, f, D0 * Ez(arr.get(z["name"], 0.))) for z in Z] if kw is None else [model(z, f, **kw) for z in Z]; s0 = [model(z, f, 0., **({k: q for k, q in (kw or {}).items()})) for z in Z]; a, a0_ = grade(Z, s, low), grade(Z, s0, low); w = word(a[0], a[1], a0_[0]); fr += [nm] * (w != v); P("    row %-28s law %+.3f, with threshold %+.3f, %2d off: %s%s" % (nm, a0_[0], a[0], a[1], w, "  <- TURNS" if w != v else ""))
        for nm, k in (("the classical nine", cl), ("the faint seventeen", ~cl)): P("    row %-28s law %+.3f, with threshold %+.3f, %2d of %d off" % (nm, np.median(Gd[f]["law"][3][k]), np.median(lo[k]), (np.abs(off[k]) >= 3).sum(), k.sum()))
        sb = grade(Z, [model(z, f, 10 * D0) for z in Z]); w = word(sb[0], sb[1], gl); check("sabotage, threshold ten times larger: G %+.3f, %d off: %s" % (sb[0], sb[1], w), not w.startswith("THE THRESHOLD"))
        P("  WORD Q1 %s: %s%s" % (f, v, ", FRAGILE (%s)" % "; ".join(fr) if fr else "")); OUT[f] = dict(word=v, G=g, N3=n, G_law=gl, N3_law=nl, fragile=fr)
    P("\nchecks: %d of %d pass" % (sum(OK), len(OK))); P("FWT1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/fwt1_weight.out", "w").write("\n".join(LOG) + "\n"); json.dump(OUT, open(HERE + "/fwt1_weight.json", "w"), indent=0); sys.exit(0 if all(OK) else 1)
