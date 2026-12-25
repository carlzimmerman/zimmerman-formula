#!/usr/bin/env python3
"""WBM14 part A: are pairs of the partners' kind slow in pairs that never served as partners?
Pools: strong (wide, pull above 4 a0: the partners' own pool, T); middle (wide, 1 to 4 a0) and close (close lists, 4 arcsec and more apart) (I). Double-looking pairs out everywhere (cut p20).
Sets of weights in each pool: near = the 3 most alike of the pool to each weak pair, WBM5's rule, as in the matched reading; mix = the pool balanced to the properties of all strong pairs (means, squares, colour tails; in the strong pool simply all).
r = ln speed minus ln of the middle speed of that pair over the Newton skies `main`.  Contrast = weighted middle of r in near minus that in mix.
python3 -B wbm14_kind.py power FOOT [CUT]   made-up skies only: errors, sizes, balance   |   real FOOT [CUT]   the reading"""
import json
from wbm14_lib import *
sys.path.insert(0, W10); _c = os.getcwd(); os.chdir(W10)
from wbm10 import tomix, wmeds  # noqa: E402
os.chdir(_c); POOL = ("strong", "middle", "close"); THMIN = 4.; NS = 96


def load():
    """properties of all six lists, and which pairs are kept"""
    P = {}; W.H.models(); D = np.load(os.path.join(O14, "showing_close.npz")); CF = np.load(os.path.join(ROOT, "_external_data/wbm7/pairs7.npz")); F = dict(FILES); F.update(cU=FILES["U"], cR=FILES["R"], cN=CF)
    for z in ZA + ZC: p = M5.props(F[z], z); P[z] = {k: p[k] for k in PCOL}; P[z]["th"] = D[z + "_th"]; P[z]["show"] = D[z + "any"]; P[z]["red"] = D[z + "_red"]; P[z]["rw"] = D[z + "_ruwe"]; P[z]["MGmin"] = D[z + "_MGmin"]
    xb = colours(P); return P, F


def colours(P):
    """colour of the brighter and the fainter star against the middle colour at that brightness, one line for all lists (for the balance of the tails)"""
    M = np.concatenate([P[z][k] for z in P for k in ("MGb", "MGf")]); c = np.concatenate([P[z][k] for z in P for k in ("colb", "colf")]); e = np.arange(1, 11.3, .25); x = (e[1:] + e[:-1]) / 2; y = np.array([np.median(c[(M >= a) & (M < b)]) for a, b in zip(e, e[1:])])
    for z in P: P[z]["xb"], P[z]["xf"] = P[z]["colb"] - np.interp(P[z]["MGb"], x, y), P[z]["colf"] - np.interp(P[z]["MGf"], x, y)


def kept(p, cu): return {"p20": p["show"] < .2, "all": p["show"] < 2, "p50": p["show"] < .5, "red05": p["red"] < .05, "p20ruwe": (p["show"] < .2) & (p["rw"] < 1.05), "p20faint": (p["show"] < .2) & (p["MGmin"] > 4)}[cu]


def sky14(l, case="main", n=NS):
    if l in ZA: return sky(case, l, "N", n)
    f = sorted(x for x in os.listdir(O14) if x.startswith("part_%s_%s_" % (case, l))); return np.concatenate([np.load(os.path.join(O14, x))["N"] for x in f])[:n].astype(float)


def speed(F, l):
    """real speeds; with FAKE=i in the environment: made-up Newton sky i in their place (FAKE=i+: with a kind planted, faster by 0.03 per factor e of the error of motion and by 0.015 per magnitude of the fainter star). For tests of the programs"""
    fk = os.environ.get("FAKE")
    if fk: x = sky14(l)[int(fk.strip("+"))]; p = M5.props(F[l], l) if fk[-1] == "+" else None; return x if p is None else x * np.exp(.03 * (p["lnerr"] - (-3.5)) + .015 * (p["MGf"] - 8))
    return W.arr({k: F[l]["%s_main|%s" % (l, k)] for k in W.COLS})[1]


def pools(P, z, f, cu, th=THMIN):
    """index sets and weights of the three pools of zone z"""
    p = cut(P[z], kept(P[z], cu)); c = cut(P["c" + z], kept(P["c" + z], cu) & (P["c" + z]["th"] >= th)); y = p["gN"] / A0[f]; wk, st = np.flatnonzero(y < 1), np.flatnonzero(y > 4); o = {}; n0 = len(y); J = {k: np.concatenate([p[k], c[k]]) for k in p}; yy = J["gN"] / A0[f]; wide = np.arange(len(yy)) < n0
    for nm, b in (("strong", st), ("middle", np.flatnonzero(wide & (yy >= 1) & (yy <= 4))), ("close", np.flatnonzero(~wide))):
        t, u = np.zeros(len(yy), bool), np.zeros(len(yy), bool); t[wk] = True; u[b] = True; a, j, w, found = M5.match(J, t, u, z); q = np.zeros(len(yy)); np.add.at(q, j.ravel(), w.ravel()); near = q[b] / q.sum(); mix, off = (np.ones(len(b)) / len(b), 0.) if nm == "strong" else tomix(J, st, b)
        T = np.average(np.stack([J[k][b] for k in M5.SCALE]), 1, near); S = np.stack([J[k][st] for k in M5.SCALE]); w3 = o["strong"]["near"] if o else near; ref = np.average(S, 1, w3)
        o[nm] = dict(b=b - (0 if nm != "close" else n0), near=near, mix=mix, found=found, off=off, effn=1 / (near ** 2).sum(), effm=1 / (mix ** 2).sum(), n=len(b), miss=np.round((T - ref) / S.std(1), 2), y=float(np.exp(np.average(np.log(yy[b]), weights=near))), lnerr_over_v=float(np.average(np.exp(J["lnerr"][b]) * J["dist"][b] * np.sqrt(J["sep"][b] / J["M"][b]), weights=near)))
    return o, wk


def contrast(o, r): return {k: wmeds(r["c" if k == "close" else "w"][:, s["b"]], s["near"]) - wmeds(r["c" if k == "close" else "w"][:, s["b"]], s["mix"]) for k, s in o.items()}


def run(f, cu, real_=False, th=THMIN, case="main", quiet=False):
    P, F = load(); O = {}
    for z in ZA:
        o, wk = pools(P, z, f, cu, th); kw, kc = kept(P[z], cu), kept(P["c" + z], cu) & (P["c" + z]["th"] >= th); X = {"w": np.log(np.maximum(sky14(z, case)[:, kw], 1e-4)), "c": np.log(np.maximum(sky14("c" + z, case)[:, kc], 1e-4))}; m = {k: np.median(x, 0) for k, x in X.items()}; c = contrast(o, {k: x - m[k] for k, x in X.items()}); O[z] = dict(mean={k: v.mean() for k, v in c.items()}, sd={k: v.std(ddof=1) for k, v in c.items()}, sky=c, info=o)
        if real_: r = {"w": (np.log(speed(F, z)[kw]) - m["w"])[None], "c": (np.log(speed(F, "c" + z)[kc]) - m["c"])[None]}; q = contrast(o, r); O[z]["real"] = {k: float(q[k][0] - O[z]["mean"][k]) for k in q}; g = np.random.default_rng(4); O[z]["boot"] = {k: float(np.std(contrast_boot(o[k], r["c" if k == "close" else "w"][0], g), ddof=1)) for k in o}
        if not quiet: print(f, cu, z, "weak %d" % len(wk), "; ".join("%s: %d pairs, near worth %.0f, mix worth %.0f, found %.2f, pull %.0f a0, sky error %.4f, sky mean %+.4f" % (k, s["n"], s["effn"], s["effm"], s["found"], s["y"], O[z]["sd"][k], O[z]["mean"][k]) for k, s in o.items())); [print("      %s: miss of the seven properties against the strong partners, in spreads" % k, s["miss"].tolist()) for k, s in o.items() if k != "strong"]
    return O


def contrast_boot(s, r, g, n=200):
    x = r[s["b"]]; o = []
    for _ in range(n): e = g.exponential(size=len(x)); o.append(wmeds(x[None], s["near"] * e)[0] - wmeds(x[None], s["mix"] * e)[0])
    return o


def joint(O, val, zones=ZA):
    """val(z, pool) -> number or row of numbers. Zones weighted by the strong contrast's errors; middle and close by theirs"""
    e = lambda z, k: O[z]["err"][k]; u = {z: e(z, "strong") ** -2 for z in zones}; t = sum(u.values()); u = {z: x / t for z, x in u.items()}; R = {"T": sum(u[z] * val(z, "strong") for z in zones), "middle": sum(u[z] * val(z, "middle") for z in zones), "close": sum(u[z] * val(z, "close") for z in zones)}; w = {z: {k: e(z, k) ** -2 for k in ("middle", "close")} for z in zones}; R["I"] = sum(u[z] * sum(w[z][k] * val(z, k) for k in w[z]) / sum(w[z].values()) for z in zones); return R


if __name__ == "__main__":
    what, f = sys.argv[1:3]; cu = sys.argv[3] if len(sys.argv) > 3 else "p20"; O = run(f, cu, what == "real")
    for z in ZA: O[z]["err"] = {k: max(O[z]["sd"][k], O[z].get("boot", {}).get(k, 0)) for k in POOL}
    for nm, zs in (("all", ZA), ("far and new", ("R", "N")), ("U", ("U",)), ("R", ("R",)), ("N", ("N",))):
        s = joint(O, lambda z, k: O[z]["sky"][k] - O[z]["mean"][k], zs); print(f, cu, "%-12s errors from skies: " % nm + "  ".join("%s %.4f" % (k, v.std(ddof=1)) for k, v in s.items()), " scatter T - I %.4f" % (s["T"] - s["I"]).std(ddof=1))
