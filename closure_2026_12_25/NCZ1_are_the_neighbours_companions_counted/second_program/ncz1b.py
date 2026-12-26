#!/usr/bin/env python3
"""NCZ1, blind second program: do the companions of big neighbours make the trend of companions' speed with the host's gas share?
Main way: all companions stay in; the likelihood gets a third part, the neighbours' own companions, with the places and speeds their halos give.
Check: only companions that are twice as near to the host as to any neighbour, in halo units (sky and speed), stay.
  python3 -B ncz1b.py simba 0..2        reading lines and what the two ways catch, on simulated skies (no real speed)
  python3 -B ncz1b.py power 0..2        made-up speeds on the real places (no real speed)
  python3 -B ncz1b.py seal              sha256 of this file and of RULES_B.md
  python3 -B ncz1b.py read main | rows 0..3 | join     the one reading, refuses without the seal
Stores of the two test stages: _external_data/ncz1b_simba.json, ncz1b_power.json
NCZ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, time, math, hashlib
sys.dont_write_bytecode = True
MYDIR = os.path.dirname(os.path.abspath(__file__)); REPOB = os.path.dirname(os.path.dirname(os.path.dirname(MYDIR))); STORE = os.path.join(REPOB, "_external_data", "ncz1b_")
sys.path.insert(0, os.path.join(REPOB, "closure_2026_12_24", "CGS1B_blind_companions"))
import numpy as np
import cgs1b_lib as L, cgs1b_forecast as F
from scipy.special import erf
from scipy.spatial import cKDTree
LAST = "NCZ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
RHOC = 3 * .07 ** 2 / (8 * math.pi * L.G)                    # Msun / kpc^3, H0 = 70
# ------------------------------------------------------------------ the base numbers of this program
N0 = dict(margin=.5, reach=3200., dvmax=3000., cut=4., rscale=1., sscale=1., conc=4., power=.5, unlisted=None, heavier=False, flip=False, sig0=40.)
NEARER = .5                                                  # the host must be nearer than this times the nearest neighbour
RECORD = -.075; HALF = .0375                                 # the page's gap and half of it
ASIM = .055                                                  # neighbours' companions seen per halo of 1e12 Msun inside its radius, from Simba, where owners are known
LINE = {1: .002, 2: .005}                                    # how well the difference of two reading lines is known, from three sets of cuts in Simba
LAWTRUE = .0057; LAWERR = .013                               # CGS1B's own forecast for the law, both footings
lhalo = lambda lm: np.minimum(np.interp(np.minimum(lm, 12.), *F.TAB["moster"]), 14.8)
r200 = lambda lh: (3 * 10 ** lh / (800 * math.pi * RHOC)) ** (1 / 3)
s200 = lambda lh: 1083. * (.7 * 10 ** (lh - 15)) ** .336     # one-dimensional speed spread of a halo, km/s
def typical(mb):
    """halo usual at this ordinary mass, whatever the gas share"""
    return lhalo(mb - np.log10(1 + 10 ** L.mid(mb)))
def nfw2(x, c):
    """companions per area at x = R / R200 for one companion inside R200 (sphere), in units of 1 / R200^2"""
    y = np.maximum(x * c, 1e-3); o = np.full(y.shape, 1 / 3.); a = y < .9999; b = y > 1.0001
    o[a] = (1 - np.arccosh(1 / y[a]) / np.sqrt(1 - y[a] ** 2)) / (y[a] ** 2 - 1); o[b] = (1 - np.arccos(1 / y[b]) / np.sqrt(y[b] ** 2 - 1)) / (y[b] ** 2 - 1); return c * c * o / (2 * math.pi * L.mn(c))
# ------------------------------------------------------------------ tables: hosts h, companions c (with px, py), neighbours nb
def plane(U, u):
    e = np.stack([-U[:, 1], U[:, 0], 0 * U[:, 0]], 1); e /= np.linalg.norm(e, axis=1)[:, None]; n = np.cross(U, e); return (u * e).sum(1), (u * n).sum(1)
def real(q=N0, **kw):
    h, c = L.hosts(**kw); H, Z, t = L.tables(); a, b = plane(h["U"][c["h"]], Z["u"][c["j"]]); k = h["kpc"][c["h"]]; c["px"], c["py"] = a * k, b * k
    lm = Z["lm"].copy(); un = ~np.isfinite(lm); lm[un] = -9. if q["unlisted"] is None else q["unlisted"]; big = np.flatnonzero(lm > h["mb"].min() - q["margin"]); tb = cKDTree(Z["u"][big]); v = tb.query_ball_point(h["U"], q["reach"] / h["kpc"])
    I = np.repeat(np.arange(len(v)), [len(w) for w in v]); J = big[np.concatenate([np.array(w, int) for w in v])]; dv = Z["cz"][J] - h["v"][I]; k = (np.abs(dv) < q["dvmax"]) & (lm[J] > h["mb"][I] - q["margin"]) & (np.abs(dv) > 0)
    I, J, dv = I[k], J[k], dv[k]; a, b = plane(h["U"][I], Z["u"][J]); x, y = a * h["kpc"][I], b * h["kpc"][I]; k = np.hypot(a, b) / L.AS > np.maximum(12., 1.2 * .5 * np.nan_to_num(h["a_d26"][I]) * 60)
    return h, c, dict(h=I[k], x=x[k], y=y[k], dv=dv[k], lm=lm[J][k], j=J[k])
def pairs(h, c, nb, q):
    """companion with every neighbour of its host inside the cut: indices, distance in halo radii, radius, spread, speed of the neighbour"""
    lm = nb["lm"]; k = lm > h["mb"][nb["h"]] - (0. if q["heavier"] else q["margin"]); s = -1. if q["flip"] else 1.; I, x, y, dv, lm = nb["h"][k], s * nb["x"][k], s * nb["y"][k], s * nb["dv"][k], lm[k]
    o = np.argsort(I, kind="stable"); I, x, y, dv, lm = I[o], x[o], y[o], dv[o], lm[o]; n = np.bincount(I, minlength=len(h["mb"])); st = np.r_[0, np.cumsum(n)]; m = n[c["h"]]; a = np.repeat(np.arange(len(m)), m); b = np.arange(len(a)) - np.repeat(np.cumsum(m) - m, m) + np.repeat(st[c["h"]], m)
    lh = lhalo(lm); R2 = r200(lh) * q["rscale"]; sg = np.sqrt((s200(lh) * q["sscale"]) ** 2 + q["sig0"] ** 2); X = np.hypot(c["px"][a] - x[b], c["py"][a] - y[b]) / R2[b]; k = X < q["cut"]; a, b = a[k], b[k]; return dict(i=a, X=X[k], R2=R2[b], sg=sg[b], dv=dv[b], lh=lh[b], n=len(m))
def crowd(h, c, rin=30., rout=300., sep=3., usex=True):
    """expected companions per kpc^2 at each companion's place, from the counts alone: ln T = a + b ln R + c mb + d ln D + e x"""
    ed = np.geomspace(rin, rout, 9); n = len(h["mb"]); lo, hi = np.tile(ed[:-1], (n, 1)), np.tile(ed[1:], (n, 1))
    if "kpc" in h: lo = np.maximum(lo, (sep * 60 * L.AS * h["kpc"])[:, None])
    A = np.pi * np.maximum(hi ** 2 - lo ** 2, 0.); N = np.histogram2d(c["h"], c["R"], [np.arange(n + 1) - .5, ed])[0]; lr = np.log(np.sqrt(ed[1:] * ed[:-1]) / 100.); D = np.log(h["D"] / 100.) if "D" in h else np.zeros(n); g = h["x"] if usex else 0 * h["x"]
    X = np.stack([np.ones((n, 8)), np.tile(lr, (n, 1)), np.tile((h["mb"] - 10.5)[:, None], (1, 8)), np.tile(D[:, None], (1, 8)), np.tile(g[:, None], (1, 8))], -1).reshape(-1, 5); y, A = N.ravel(), A.ravel(); k = A > 0; X, y, A = X[k], y[k], A[k]; b = np.array([math.log(y.sum() / A.sum()), 0, 0, 0, 0.])
    for _ in range(30): m = A * np.exp(np.clip(X @ b, -40, 5)); st = np.linalg.solve((X.T * m) @ X + 1e-6 * np.eye(5), X.T @ (y - m)); b = b + np.clip(st, -1, 1)
    i = c["h"]; return np.exp(b[0] + b[1] * np.log(c["R"] / 100.) + b[2] * (h["mb"][i] - 10.5) + b[4] * g[i]), b
# ------------------------------------------------------------------ the fit with a third part
class Fit3(L.Fit):
    """p(v) = [ (1 - F) own + F flat + A M ] / (1 + A Q); A = e^p, one per gas third of the hosts (or one for all); weak pull (spread 1.5 in ln A) to A0"""
    def third(s, M, Q, A0, grp=None, fixed=False):
        s.M, s.Q, s.la0, s.fixed = M, Q, np.log(A0), fixed; s.g = np.zeros(len(M), int) if grp is None else grp; s.ng = 0 if fixed else 1 if grp is None else 3; return s
    def f(s, p, w):
        q = s.X.shape[1]; n = q + s.nc; lg = np.clip(s.X @ p[:q], -1.5, 1.5); S2 = s.s02 * 10 ** (2 * lg); V = S2 + s.e2; sg = np.sqrt(V); t = s.win / (math.sqrt(2) * sg); Zn = erf(t); N = np.exp(-.5 * s.dv2 / V) / (math.sqrt(2 * math.pi) * sg) / Zn; fl = 1 / (1 + np.exp(-p[q:n])); Fl = fl[s.c]; U = 1 / (2 * s.win)
        A = np.exp((np.zeros(len(w)) + (s.la0 if np.ndim(s.la0) == 0 else s.la0[s.g])) if s.fixed else np.clip(p[n:], -9, 6)[s.g]); B = 1 + A * s.Q; Lk = (1 - Fl) * N + Fl * U + A * s.M
        dlnN = .5 * s.dv2 / V ** 2 - .5 / V + (2 / math.sqrt(math.pi)) * np.exp(-t * t) * t * .5 / V / Zn; dl = (1 - Fl) * N / Lk * dlnN * S2 * 2 * L.LN * w; gc = (U - N) / Lk * Fl * (1 - Fl) * w; pr = .02 * (p[q:n] + 1.); o = -(w * np.log(Lk / B)).sum() + .5 * (pr * (p[q:n] + 1.)).sum(); G = [-(dl @ s.X), -np.bincount(s.c, gc, s.nc) + pr]
        if not s.fixed: ga = A * (s.M / Lk - s.Q / B) * w; pa = (p[n:] - s.la0) / 1.5 ** 2; o += .5 * (pa * (p[n:] - s.la0)).sum(); G.append(-np.bincount(s.g, ga, s.ng) + pa)
        return o, np.concatenate(G)
    def run(s, w=None, tol=1e-3):
        if s.p is None: s.p = np.r_[np.zeros(s.X.shape[1]), np.full(s.nc, -1.), np.zeros(0) if s.fixed else np.full(s.ng, s.la0)]
        return super().run(w, tol)
    def share(s, p):
        """expected share of neighbours' companions, companion by companion, from the places alone"""
        A = np.exp(s.la0 if np.ndim(s.la0) == 0 else s.la0[s.g]) if s.fixed else np.exp(p[-s.ng:])[s.g]; return A * s.Q / (1 + A * s.Q)
class Case:
    """one sample with one set of neighbours: everything that does not hang on the companions' speeds is worked out once"""
    def __init__(s, h, c, nb, foot, q=N0, win=1000., A0=ASIM, onegas=False, fixed=False, sel=None, rout=300., sep=3., lonebox=300., **fkw):
        if sel is not None: c = {k: v[sel] for k, v in c.items()}
        k = ~((np.hypot(nb["x"], nb["y"]) < lonebox) & (np.abs(nb["dv"]) < win)); nb = {a: b[k] for a, b in nb.items()}      # what sits there is a companion, not a neighbour
        s.h, s.c, s.q, s.win, s.A0, s.grp, s.fixed, s.fkw, s.foot = h, c, q, win, A0, None if onegas else np.digitize(h["x"][c["h"]], (-.15, .15)), fixed, fkw, foot; s.T, s.crowd = crowd(h, c, rout=rout, sep=sep); P = s.P = pairs(h, c, nb, dict(q, cut=max(6., q["cut"])))
        s.inn = P["X"] < q["cut"]; s.r = 10 ** (q["power"] * (P["lh"] - 12)) * nfw2(P["X"], q["conc"]) / P["R2"] ** 2 / s.T[P["i"]] * s.inn; s.sg = np.sqrt(P["sg"] ** 2 + 25. ** 2); g = s.sg * 2 ** .5
        s.Q = np.bincount(P["i"], s.r * .5 * (erf((win - P["dv"]) / g) + erf((win + P["dv"]) / g)), P["n"]); i, R = c["h"], c["R"]; s.s0 = L.law_s(h["mb"][i], R, foot); s.ls = np.log10(s.s0); lh = typical(h["mb"])[i]; s.dR = R / r200(lh) / q["rscale"]; s.dS = 3 * np.hypot(s200(lh) * q["sscale"], q["sig0"]); s.base = None
    def M(s, dv): u = (dv[s.P["i"]] - s.P["dv"]) / s.sg; return np.bincount(s.P["i"], s.r * np.exp(-.5 * u * u) / s.sg / math.sqrt(2 * math.pi), s.P["n"])
    def nearest(s, dv):
        d = np.sqrt(s.P["X"] ** 2 + ((dv[s.P["i"]] - s.P["dv"]) / (3 * s.P["sg"])) ** 2); m = np.full(s.P["n"], np.inf); np.minimum.at(m, s.P["i"], d); return np.sqrt(s.dR ** 2 + (dv / s.dS) ** 2) <= m * NEARER
    def fits(s, dv=None, tol=1e-3, check=True):
        """[as before, with the third part, only those nearest to the host]: the fits, their numbers, and b to compare"""
        dv = s.c["dv"] if dv is None else dv; mk = lambda sel, s0: L.setup(s.h, s.c, s.foot, dv=dv, win=s.win, s0=s0, sel=sel, **s.fkw); f0 = mk(None, s.s0); g = Fit3.__new__(Fit3); g.__dict__.update(f0.__dict__); fs = [f0, g.third(s.M(dv), s.Q, s.A0, s.grp, s.fixed)]; ks = [slice(None)] * 2
        if check: k = np.flatnonzero(s.nearest(dv)); fs.append(mk(k, s.s0[k])); ks.append(k)
        if s.base is None: ps = [f.run(tol=tol) for f in fs]; s.base = [type("o", (), dict(p=f.p, A=f.A)) for f in fs]
        else: ps = [f.like(o).run(tol=tol) for f, o in zip(fs, s.base)]
        own = [L.inner(s.h, s.c["h"][k], None, s.ls[k]) for k in ks]; return fs, ps, np.array([p[f.nb] + o for f, p, o in zip(fs, ps, own)]), own, ks
# ------------------------------------------------------------------ simulated skies
def simsky(S, ax, lgmin=9.2, comp=8.7, lone=500., margin=1.):
    a = .8389; box = 147058.8 * a; Hz = 68 * 1.09915 / 1000; pos = S["pos"] * a; o = [j for j in range(3) if j != ax]; ms = np.log10(np.maximum(S["ms"], 1)); lg = np.log10(np.maximum(S["hi"], 1)) + np.log10(1.33); mb = np.log10(S["ms"] + 1.33 * S["hi"]); v = pos[:, ax] * Hz + S["vel"][:, ax]; Lv = box * Hz; P = np.mod(pos[:, o], box)
    H = np.flatnonzero((lg > lgmin) & (mb >= 9.7) & (mb < 11.3))
    def near(J0, r):
        t = cKDTree(P[J0], boxsize=box * 1.0000001); w = t.query_ball_point(P[H], r); I = np.repeat(np.arange(len(H)), [len(x) for x in w]); J = J0[np.concatenate([np.array(x, int) for x in w])]; k = H[I] != J; I, J = I[k], J[k]; d = P[J] - P[H[I]]; d -= box * np.round(d / box); e = v[J] - v[H[I]]; return I, J, d, e - Lv * np.round(e / Lv)
    I, J, d, e = near(np.arange(len(ms)), max(lone, 300.)); R = np.hypot(*d.T); w = np.abs(e) < 1000; ok = np.ones(len(H), bool); ok[I[w & (R < lone) & (ms[J] > mb[H[I]] - .5)]] = False; k = ok[I] & w & (R > 30) & (R < 300) & (ms[J] > comp); new = np.cumsum(ok) - 1; hid = S["hid"]; h = dict(msS=ms[H][ok], lgas=lg[H][ok], mb=mb[H][ok], hid=hid[H][ok], cen=S["cen"][H][ok]); c = dict(h=new[I[k]], R=R[k], dv=e[k], px=d[k, 0], py=d[k, 1], hid=hid[J[k]])
    I, J, d, e = near(np.flatnonzero(ms > 9.7 - margin), N0["reach"]); k = ok[I] & (np.abs(e) < N0["dvmax"]) & (ms[J] > mb[H[I]] - margin); return h, c, dict(h=new[I[k]], x=d[k, 0], y=d[k, 1], dv=e[k], lm=ms[J[k]], hid=hid[J[k]])
def simba(lgmin=9.2, comp=8.7, lone=500., xc=1.3):
    import cgs1b_simba as M
    S = M.load(); K = [simsky(S, ax, lgmin, comp, lone) for ax in range(3)]; n0 = np.cumsum([0] + [len(k[0]["mb"]) for k in K]); join = lambda j, q: np.concatenate([k[j][q] + (n0[a] if q == "h" and j else 0) for a, k in enumerate(K)]); h, c, nb = [{q: join(j, q) for q in K[0][j]} for j in range(3)]
    r = h["lgas"] - h["msS"]; p = np.polyfit(h["mb"], r, 2)
    for _ in range(6): d = r - np.polyval(p, h["mb"]); k = np.abs(d - np.median(d)) < 1.; p = np.polyfit(h["mb"][k], r[k], 2)
    h["x"] = r - np.polyval(p, h["mb"]); k = (np.abs(h["x"]) < xc)[c["h"]]; c = {q: v[k] for q, v in c.items()}; c["same"] = c["hid"] == h["hid"][c["h"]]; h["m200"] = np.log10(np.maximum(S["m200"][h["hid"]], 1e10)); return h, c, nb
def owner(h, c, nb, margin=.5):
    """True where the companion sits in the halo of one of the host's big neighbours and not in the host's own"""
    k = nb["lm"] > h["mb"][nb["h"]] - margin; a = np.unique(nb["h"][k].astype(np.int64) * 10 ** 7 + nb["hid"][k]); return np.isin(c["h"].astype(np.int64) * 10 ** 7 + c["hid"], a) & ~c["same"]
# ------------------------------------------------------------------ rows: what is changed in hosts, neighbours, fit
QQ = lambda **k: dict(q=dict(N0, **k))
ROWS = [("neighbours' radii x 0.75", QQ(rscale=.75)), ("neighbours' radii x 1.25", QQ(rscale=1.25)), ("neighbours' speeds x 0.7", QQ(sscale=.7)), ("neighbours' speeds x 1.5", QQ(sscale=1.5)), ("smaller neighbours too, 1 dex below", QQ(margin=1.)), ("only neighbours heavier than the host", QQ(heavier=True)), ("no listed mass counted as 10^10.2", QQ(unlisted=10.2)),
        ("step against the turned neighbours", dict(turned=True)), ("hosts that lie in a zone out", dict(inzone=True)), ("lone to 300 kpc", dict(skw=dict(lone=300.))), ("lone to 700 kpc", dict(skw=dict(lone=700.))), ("beyond 1.5 arcmin", dict(skw=dict(sep=1.5))), ("beyond 4 arcmin", dict(skw=dict(sep=4.))), ("window 700 km/s", dict(skw=dict(win=700.))),
        ("one floor share per ring", dict(fkw=dict(ringonly=True))), ("one weight per host", dict(fkw=dict(perhost=True))), ("FASHI alone", dict(skw=dict(tel=0))), ("amplitude held at Simba's", dict(fixed=True)), ("one amplitude for all hosts", dict(onegas=True)), ("CHECK: only companions twice as near to the host", dict(check=True))]
def case(h, c, nb, foot, row={}, turned=False):
    k = {}; skw = row.get("skw", {}); q = row.get("q", N0); sel = None
    if "win" in skw: k["win"] = skw["win"]
    if "sep" in skw: k["sep"] = skw["sep"]
    if row.get("inzone"):
        lh = lhalo(nb["lm"]); z = (nb["lm"] > h["mb"][nb["h"]] - .5) & (np.hypot(nb["x"], nb["y"]) < 2 * r200(lh)) & (np.abs(nb["dv"]) < np.maximum(500, 3 * s200(lh))); sel = ~np.isin(c["h"], np.unique(nb["h"][z]))
    if row.get("onegas"): k["onegas"] = True
    if row.get("fixed"): k["fixed"] = True
    if turned: q = dict(q, flip=True)          # amplitudes free again: with nobody there they should fall to nothing
    return Case(h, c, nb, foot, q, sel=sel, **k, **row.get("fkw", {}))
def word(step, es, z):
    if step > 2.5 * es and abs(z) <= 2: return "THE NEIGHBOURS MAKE IT"
    if step < HALF - 2 * es and abs(z) > 2: return "THE NEIGHBOURS DO NOT MAKE IT"
    return "CANNOT TELL"
def stage_simba(part, say):
    """part 0: reading lines, three sets of cuts. part 1, 2: the law planted, read with every counted row's settings"""
    J = {}; rng = np.random.default_rng(100 + part); foot = "canonical"; n = lambda k, s=1.: rng.normal(size=k) * s
    def plant(C, y, m):
        c = C.c; B = []
        for _ in range(m): dv = np.where(c["same"], n(len(y)) * 10 ** y, c["dv"]) + n(len(y), 25.); dv = np.where(np.abs(dv) < C.win, dv, 0.); o = C.fits(dv); B.append(np.r_[o[2], np.exp(o[1][1][-3:]) if not C.fixed else np.full(3, C.A0)])
        return np.array(B)
    if part == 0:
        A = []
        for cuts in ((9.2, 8.7), (9.5, 8.7), (9.2, 9.1)):
            h, c, nb = simba(*cuts); C = Case(h, c, nb, foot, A0=ASIM); nei = owner(h, c, nb); i, R = c["h"], c["R"]; dv = c["dv"] + n(len(i), 25.); fs, ps, b, own, ks = C.fits(np.where(np.abs(dv) < 1000, dv, 0.)); e = np.sqrt(fs[0].hess(ps[0])[fs[0].nb, fs[0].nb]); st = np.log10(L.halo_s(h["mb"][i], h["m200"][i], R)); sh = fs[1].share(ps[1]); k = np.isin(np.arange(len(i)), ks[2]); hid = ~c["same"] & ~nei
            say(f"Simba, gas > {cuts[0]}, companions > {cuts[1]}: {len(i)} companions; host's own {c['same'].mean():.3f}, big neighbours' {nei.mean():.4f}, others' {hid.mean():.3f}"); say(f"   its own speeds: b before {b[0]:+.4f}, with the third part {b[1]:+.4f}, nearest only {b[2]:+.4f} (+- {e:.4f}); from its halo masses {L.inner(h, i, R, st):+.4f}; amplitudes by gas third {np.exp(ps[1][-3:]).round(3)} (owners known: {ASIM})")
            say(f"   third part takes, mean share: neighbours' {sh[nei].mean():.3f}, host's own {sh[c['same']].mean():.3f}, others' {sh[hid].mean():.3f}; nearest-only drops: {1 - k[nei].mean():.3f}, {1 - k[c['same']].mean():.3f}, {1 - k[hid].mean():.3f}")
            s0 = C.ls; X = {"law": s0, "law, slope -0.06": s0 - .06 * h["x"][i], "law, slope -0.12": s0 - .12 * h["x"][i], "Moster halos": np.log10(np.sqrt(F.model_s2("moster", h["msS"][i], h["lgas"][i], R, foot)))}
            for m, y in X.items(): B = plant(C, y, 8); t = L.inner(h, i, None, y); A.append(np.r_[t, B.mean(0)]); say(f"   planted {m:18s} true {t:+.4f}: before {B[:, 0].mean():+.4f}, third {B[:, 1].mean():+.4f}, nearest {B[:, 2].mean():+.4f} (+- {B[:, 0].std() / 8 ** .5:.4f}); step scatter {(B[:, 1] - B[:, 0]).std():.4f}, {(B[:, 2] - B[:, 0]).std():.4f}; amplitudes {np.median(B[:, 3:], 0).round(3)}")
        A = np.array(A); J["lines"] = [np.polyfit(A[:, 0], A[:, j], 1).tolist() for j in (1, 2, 3)]; J["law"] = [float(np.polyval(z, LAWTRUE)) for z in J["lines"]]; J["left"] = [float(np.std(A[:, j] - np.polyval(J["lines"][j - 1], A[:, 0]))) for j in (1, 2, 3)]
        for a, z, v, s_ in zip(("before", "with the third part", "nearest only"), J["lines"], J["law"], J["left"]): say(f"reading line, {a:20s}: read = {z[0]:.3f} x true {z[1]:+.4f} (left over {s_:.4f}); the law, true {LAWTRUE:+.4f}, should read {v:+.4f}")
    else:
        D = {}
        for j, (lab, row) in enumerate(ROWS):
            if j % 2 != part - 1 or lab.startswith(("CHECK", "FASHI", "step against", "beyond", "no listed")): continue
            lone = row.get("skw", {}).get("lone", 500.)
            if lone not in D: D[lone] = simba(lone=lone)
            h, c, nb = D[lone]; w = row.get("skw", {}).get("win", 1000.); c = {q: v[np.abs(c["dv"]) < w] for q, v in c.items()}; C = case(h, c, nb, foot, row); B = plant(C, C.ls, 8); J[lab] = (B[:, :3].mean(0) + .8 * (LAWTRUE - L.inner(h, C.c["h"], None, C.ls))).tolist(); say(f"the law planted, {lab:38s}: before {J[lab][0]:+.4f}, third {J[lab][1]:+.4f}, nearest {J[lab][2]:+.4f}; third less before {J[lab][1] - J[lab][0]:+.4f} +- {(B[:, 1] - B[:, 0]).std() / 8 ** .5:.4f}")
    json.dump(J, open(STORE + f"simba_{part}.json", "w"), indent=1)
def redraw(C, fs, ks, rng, n):
    """slopes under n redraws of hosts and n redraws of 40 Mpc cubes, all fits from the same draw"""
    h, i = C.h, C.c["h"]; N = len(h["mb"]); q = np.floor(h["U"] * h["D"][:, None] / 40.).astype(int); q = np.unique(q, axis=0, return_inverse=True)[1].ravel(); o = {}
    for lab, g in (("hosts", np.arange(N)), ("cubes", q)):
        B = []
        for _ in range(n): w = rng.poisson(1, g.max() + 1)[g][i].astype(float); B.append([f.run(w[k])[f.nb] for f, k in zip(fs, ks)])
        o[lab] = np.array(B)
    return o
def errs(o, j=1, line=True):
    """error of the slope of fit j and of its step from the first fit: the larger of hosts and cubes; the step also carries the lines' own error"""
    return max(float(v[:, j].std()) for v in o.values()), math.hypot(max(float((v[:, j] - v[:, 0]).std()) for v in o.values()), LINE[j] if line else 0.)
def lines(): return json.load(open(STORE + "simba_0.json"))["law"]
def rowlines(): return {k: v for p in (1, 2) for k, v in json.load(open(STORE + f"simba_{p}.json")).items()}
class Made:
    """made-up speeds on the real places: only the places of companions and neighbours and the neighbours' speeds are used"""
    def __init__(s, C):
        s.C = C; h, i, R = C.h, C.c["h"], C.c["R"]; s.n = len(i); s.x = h["x"][i]; D = F.density(L.hosts(lo=7.5, hi=12.5)[0]); T = F.truth(h, D, .12); s.mos, s.law = [np.log10(F.width(m, h, i, R, C.foot, T)) for m in ("moster", "law")]; P = C.P; g = C.sg * 2 ** .5
        w = C.r * .5 * (erf((1000 - P["dv"]) / g) + erf((1000 + P["dv"]) / g)); o = np.argsort(P["i"], kind="stable"); I = P["i"][o]; s.dv, s.sg, s.cw = P["dv"][o], C.sg[o], np.cumsum(w[o]); s.st, s.en = np.searchsorted(I, np.arange(s.n)), np.searchsorted(I, np.arange(s.n), side="right"); s.c0 = np.r_[0, s.cw]
        s.near = np.zeros(s.n, bool); s.near[P["i"][(P["X"] < 2) & (np.abs(P["dv"]) < 1500)]] = True
    def share(s, m, tilt=0.):
        """chance that a companion is a neighbour's, m on average, more round gas-poor hosts by 10^(-tilt x)"""
        t = 10 ** (-tilt * s.x) * s.C.Q; a = np.linspace(-6, 6, 400); q = [(np.exp(v) * t / (1 + np.exp(v) * t)).mean() for v in a]; A = np.exp(np.interp(m, q, a)); return A * t / (1 + A * t)
    def worlds(s):
        x = s.x; return {"halos by star mass, no companions of neighbours": (s.mos, 0 * x), "the law, 4 per cent are neighbours', alike for all gas": (s.law, s.share(.04)), "the law, 7.5 per cent, somewhat more round gas-poor": (s.law, s.share(.075, .5)), "the law, 9.4 per cent, much more round gas-poor": (s.law, s.share(.094, 1.5)),
            "the law, all near a neighbour's halo round gas-poor, none round gas-rich": (s.law, s.near * np.where(x < -.15, 1., np.where(x < .15, .5, 0.))), "the law with a slope of -0.055 of another cause, 4 per cent neighbours'": (s.law - .055 * (x - x.mean()), s.share(.04))}
    def sky(s, y, pn, rng):
        n = s.n; nei = (rng.random(n) < pn) & (s.C.Q > 0); t = s.c0[s.st] + rng.random(n) * (s.c0[s.en] - s.c0[s.st]); a = np.clip(np.searchsorted(s.cw, t), 0, len(s.cw) - 1); a = np.minimum(a, np.maximum(s.en - 1, 0)); fl = ~nei & (rng.random(n) < .28)
        def draw(): z = rng.normal(size=n); return np.where(nei, s.dv[a] + s.sg[a] * z, np.where(fl, rng.uniform(-1000, 1000, n), np.hypot(10 ** (y + .03), 25.) * z))
        dv = draw()
        for _ in range(60):
            bad = np.abs(dv) >= 1000
            if not bad.any(): break
            dv = np.where(bad, draw(), dv)
        return np.where(np.abs(dv) < 1000, dv, 0.), nei
def stage_power(part, say, skies=24):
    foot = "canonical"; h, c, nb = real(); C = Case(h, c, nb, foot); S = Made(C); rng = np.random.default_rng(500 + part); law = lines(); Q, x, n, J = C.Q, S.x, S.n, {}; W = S.worlds()
    if part == 0: say(f"places: {n} companions; expected weight of neighbours Q: above zero for {(Q > 0).mean():.3f} of companions; share expected at Simba's amplitude {(ASIM * Q / (1 + ASIM * Q)).mean():.4f}; by gas third {[round(float((ASIM * Q / (1 + ASIM * Q))[k].mean()), 4) for k in (x < -.15, abs(x) <= .15, x > .15)]}")
    for j, (lab, (y, pn)) in enumerate(W.items()):
        if j % 3 != part: continue
        B, Am, E = [], [], []
        for k in range(skies):
            dv, _ = S.sky(y, pn, rng); fs, ps, b, own, ks = C.fits(dv); B.append(b); Am.append(np.exp(ps[1][-3:]))
            if k < 2: r = redraw(C, fs, ks, rng, 40); E.append([errs(r, 1), errs(r, 2)])
        B = np.array(B); E = np.mean(E, 0) * 1.15; ws = {}; 
        for m, name in ((1, "third"), (2, "nearest")):
            T = []
            for b in B: s = (b[m] - law[m]) - (b[0] - law[0]); T.append((word(s, E[m - 1][1], (-.050 + b[m] - b[0] - law[m]) / math.hypot(E[m - 1][0], LAWERR)), word(s, E[m - 1][1], (b[m] - law[m]) / math.hypot(E[m - 1][0], LAWERR))))
            ws[name] = [{q: [t[v] for t in T].count(q) for q in set(t[v] for t in T)} for v in (0, 1)]
        J[lab] = dict(before=float(B[:, 0].mean()), third=float(B[:, 1].mean()), nearest=float(B[:, 2].mean()), errors=E.tolist(), words=ws, share=float(pn.mean()), amp=np.median(Am, 0).tolist())
        say(f"{lab} (share {pn.mean():.3f}): before {B[:, 0].mean():+.4f}, third {B[:, 1].mean():+.4f}, nearest {B[:, 2].mean():+.4f}; scatter of the step {(B[:, 1] - B[:, 0]).std():.4f}, {(B[:, 2] - B[:, 0]).std():.4f}; errors used (slope, step) third {E[0].round(4)}, nearest {E[1].round(4)}; amplitudes by gas third {np.median(Am, 0).round(3)}"); say(f"    words, sky set to the slope on record: third {ws['third'][0]}, nearest {ws['nearest'][0]}; sky as it is: third {ws['third'][1]}, nearest {ws['nearest'][1]}")
    json.dump(J, open(STORE + f"power_{part}.json", "w"), indent=1)
# ------------------------------------------------------------------ the seal and the reading
sha = lambda f: hashlib.sha256(open(os.path.join(MYDIR, f), "rb").read()).hexdigest()
def seal():
    f = os.path.join(MYDIR, "SEAL.json"); assert not os.path.exists(f), "sealed already"
    json.dump(dict(time=time.strftime("%Y-%m-%d %H:%M:%S %z"), sha256={k: sha(k) for k in ("ncz1b.py", "RULES_B.md")}, note="made before any real slope with neighbours taken out was worked out. " + LAST), open(f, "w"), indent=1)
def sealed(): J = json.load(open(os.path.join(MYDIR, "SEAL.json"))); assert all(sha(k) == v for k, v in J["sha256"].items()), "the files differ from the seal"; return J["time"]
def judge(b, e, es, law, j=1): st = float((b[j] - law[j]) - (b[0] - law[0])); z = float((b[j] - law[j]) / math.hypot(e, LAWERR)); return st, z, word(st, es, z)
def read_main(say):
    J = {}
    for foot in ("canonical", "alt"):
        h, c, nb = real(); C = Case(h, c, nb, foot); fs, ps, b, own, ks = C.fits(tol=1e-5); r = redraw(C, fs, ks, np.random.default_rng(2025), 150); law = lines(); e, es = errs(r, 1); st, z, w = judge(b, e, es, law); A = np.exp(ps[1][-3:]); sh = fs[1].share(ps[1]); g = C.grp; e0 = max(float(v[:, 0].std()) for v in r.values())
        q = errs(r, 2); st2, z2, w2 = judge(b, *q, law, 2); T = case(h, c, nb, foot, {}, turned=True); _, tp, tb, _, _ = T.fits(tol=1e-5, check=False)
        J[foot] = dict(n=len(c["h"]), hosts=int(len(np.unique(c["h"]))), before=float(b[0]), before_err=e0, b=float(b[1]), err=e, step=st, step_err=es, z=z, word=w, amp=A.tolist(), share=[float(sh[g == k].mean()) for k in range(3)], share_all=float(sh.mean()), gap=float(law[0] - b[0]), z_before=float((b[0] - law[0]) / math.hypot(e0, LAWERR)), check=dict(b=float(b[2]), err=q[0], step=st2, step_err=q[1], z=z2, word=w2, kept=float(len(ks[2]) / len(sh))), turned=float(tb[1] - tb[0]), spread={k: v.std(0).tolist() for k, v in r.items()}, law=law)
        say(f"[{foot}] {len(sh)} companions of {J[foot]['hosts']} hosts. Slope before {b[0]:+.4f} +- {e0:.4f} (the law should read {law[0]:+.4f}, z {J[foot]['z_before']:+.2f}); with the neighbours' part {b[1]:+.4f} +- {e:.4f} (law {law[1]:+.4f}, z {z:+.2f})")
        say(f"    step {st:+.4f} +- {es:.4f}, {100 * st / .075:.0f} per cent of the page's 0.075, {100 * st / J[foot]['gap']:.0f} per cent of this program's own gap {J[foot]['gap']:.4f}"); say(f"    amplitudes by gas third {A.round(3)} (Simba {ASIM}); share of neighbours' companions, gas-poor / usual / gas-rich {[round(v, 4) for v in J[foot]['share']]}, all {sh.mean():.4f}; on neighbours turned through the host: amplitudes {np.exp(tp[1][-3:]).round(3)}, slope less slope before {tb[1] - tb[0]:+.4f}")
        say(f"    WORD [{foot}]: {w}"); say(f"    check, twice as near ({100 * J[foot]['check']['kept']:.0f} per cent kept): slope {b[2]:+.4f} +- {q[0]:.4f}, step {st2:+.4f} +- {q[1]:.4f}, z {z2:+.2f}: {w2}")
    json.dump(J, open(STORE + "read_main.json", "w"), indent=1)
def read_rows(part, say):
    foot = ("canonical", "alt")[part // 2]; J = {}; RL = rowlines()
    for j, (lab, row) in enumerate(ROWS):
        if j % 2 != part % 2: continue
        h, c, nb = real(row.get("q", N0), **row.get("skw", {})); C = case(h, c, nb, foot, row); chk = bool(row.get("check")); fs, ps, b, own, ks = C.fits(tol=1e-5, check=chk); law = RL.get(lab, lines()); k = 2 if chk else 1
        if row.get("turned"):
            T = case(h, c, nb, foot, {}, turned=True); ft, pt, bt, _, _ = T.fits(tol=1e-5, check=False); fs.append(ft[1]); ks.append(slice(None)); r = redraw(C, fs, ks, np.random.default_rng(700 + j), 60); e = errs(r, 1)[0]; es = math.hypot(max(float((v[:, 1] - v[:, 2]).std()) for v in r.values()), LINE[1]); st = float(b[1] - bt[1] - (law[1] - law[0])); z = float((b[1] - law[1]) / math.hypot(e, LAWERR)); w = word(st, es, z)
        else: r = redraw(C, fs, ks, np.random.default_rng(700 + j), 60); e, es = errs(r, k); st, z, w = judge(b, e, es, law, k)
        J[lab] = dict(n=len(C.c["h"]), before=float(b[0]), b=float(b[k]), err=e, step=st, step_err=es, z=z, word=w, law=list(law), amp=None if C.fixed else np.exp(ps[1][-fs[1].ng:]).tolist(), order=j); say(f"[{foot}] {lab:48s} n {J[lab]['n']:6d} before {b[0]:+.4f} after {b[k]:+.4f} +- {e:.4f} step {st:+.4f} +- {es:.4f} z {z:+.2f} | {w}")
    json.dump(J, open(STORE + f"read_rows_{part}.json", "w"), indent=1)
def judging(m):
    """three ways of judging the same numbers"""
    global HALF
    o = {}; keep = HALF; HALF = m["gap"] / 2; o["half of this program's own gap, not of 0.075"] = word(m["step"], m["step_err"], m["z"]); HALF = keep; law = [.0168, .0198]; st = (m["b"] - law[1]) - (m["before"] - law[0]); o["the page's own reading lines"] = word(st, m["step_err"], (m["b"] - law[1]) / math.hypot(m["err"], LAWERR)); o["slope's error 12 per cent larger (gas shares shuffled)"] = word(m["step"], m["step_err"], (m["b"] - m["law"][1]) / math.hypot(1.12 * m["err"], LAWERR)); return o
def read_join(say):
    M = json.load(open(STORE + "read_main.json")); R = {}
    for p in range(4): R.setdefault(("canonical", "alt")[p // 2], {}).update(json.load(open(STORE + f"read_rows_{p}.json")))
    out = {}; say("NCZ1 second program, the one reading. Sealed", sealed(), "\n")
    [say(l) for l in open(STORE + "read_main.txt").read().splitlines()]
    for foot in M:
        say(""); rows = sorted(R[foot].items(), key=lambda v: v[1]["order"]); ch = [k for k, v in rows if v["word"] != M[foot]["word"]]
        for k, v in rows: say(f"[{foot}] {k:48s} n {v['n']:6d} before {v['before']:+.4f} after {v['b']:+.4f} +- {v['err']:.4f} step {v['step']:+.4f} +- {v['step_err']:.4f} z {v['z']:+.2f} | {v['word']}{'  <- changes' if k in ch else ''}")
        jd = judging(M[foot]); ch += [k for k, v in jd.items() if v != M[foot]["word"]]; [say(f"[{foot}] judged with {k}: {v}") for k, v in jd.items()]; fr = "FRAGILE" if ch else "not fragile"; say(f"[{foot}] WORD: {M[foot]['word']}, {fr}; rows that change it, {len(ch)} of {len(rows) + len(jd)}: {ch}"); out[foot] = dict(main=M[foot], rows=dict(rows), judging=jd, word=M[foot]["word"], fragile=bool(ch), changed_by=ch)
    json.dump(dict(out, note=LAST), open(os.path.join(MYDIR, "ncz1b.json"), "w"), indent=1)
if __name__ == "__main__":
    a = sys.argv[1:]; log = []; say = lambda *v: (print(*v, flush=True), log.append(" ".join(map(str, v))))
    if a[0] in ("simba", "power"): globals()["stage_" + a[0]](int(a[1]), say); open(STORE + f"{a[0]}_{a[1]}.txt", "w").write("\n".join(log) + "\n" + LAST + "\n")
    elif a[0] == "seal": seal()
    elif a[0] == "read":
        sealed()
        if a[1] == "main": assert not os.path.exists(STORE + "read_main.json"), "read already"; read_main(say); open(STORE + "read_main.txt", "w").write("\n".join(log) + "\n")
        elif a[1] == "rows": read_rows(int(a[2]), say)
        else: read_join(say); open(os.path.join(MYDIR, "ncz1b.out"), "w").write("\n".join(log) + "\n" + LAST + "\n")
