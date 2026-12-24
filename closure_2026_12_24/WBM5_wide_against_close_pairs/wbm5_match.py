#!/usr/bin/env python3
"""WBM5, the matching (rules: FROZEN_CRITERIA.md). Uses magnitudes, colours, distances, errors, image quality, separations and masses.
No motion of any pair is read: v_perp_kms and q are never loaded here.
  python3 -B wbm5_match.py SHARED OUT     -> OUT/match.npz, wbm5_match.json, wbm5_match.out (by redirect)
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "WBJ1_two_samples_ordinary_causes"))
import wbj1 as W  # noqa: E402
A0 = {"canonical": 9.3603e-11, "alt": 1.1303e-10}
ALL = ("U", "R", "cU", "cR"); K = 3
SCALE = dict(MGb=.3, MGf=.3, colb=.1, colf=.1, dist=None, lnerr=.15, ruwe=.1)      # one unit of difference in each property
DUNIT = {"U": 30.0, "R": 50.0}; CAL = 3.0                                           # partner allowed if the summed distance is below CAL units


def props(Z, s, mass="main"):
    g = lambda k: Z["%s_%s|%s" % (s, mass, k)]
    S = np.load(os.path.join(W.EXT[s[-1]], "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); r = {}
    f = {}
    for n in "12":
        i = o[np.searchsorted(sid[o], g("source_id" + n))]; assert np.all(sid[i] == g("source_id" + n))
        for q in ("phot_g_mean_mag", "bp_rp", "ruwe", "pmra_error", "pmdec_error", "parallax"):
            f[q + n] = S[q][i].astype(float)
    d = g("d_pc"); G = np.stack([f["phot_g_mean_mag1"], f["phot_g_mean_mag2"]]); C = np.stack([f["bp_rp1"], f["bp_rp2"]]); MG = G - 5 * np.log10(d / 10)
    for n in (0, 1):                                                     # missing colour: median of the 201 nearest in absolute magnitude
        bad = np.flatnonzero(~np.isfinite(C[n])); ok = np.flatnonzero(np.isfinite(C[n]))
        for i in bad:
            j = ok[np.argsort(abs(MG[n][ok] - MG[n][i]))[:201]]; C[n][i] = np.median(C[n][j])
    b = np.argmin(MG, 0); at = np.arange(len(d))
    r["MGb"], r["MGf"] = MG[b, at], MG[1 - b, at]; r["colb"], r["colf"] = C[b, at], C[1 - b, at]; r["dist"] = d
    e = np.sqrt(sum(f[q + n] ** 2 for q in ("pmra_error", "pmdec_error") for n in "12") / 2); r["lnerr"] = np.log(e)
    r["ruwe"] = np.maximum(f["ruwe1"], f["ruwe2"]); r["sep"] = g("sep_kAU"); r["M"] = g("M1_msun") + g("M2_msun"); r["Gb"] = G[b, at]
    r["gN"] = W.H.G * r["M"] * W.H.MSUN / (r["sep"] * W.H.KAU) ** 2
    return r


def joined(P, names):
    return {k: np.concatenate([P[s][k] for s in names]) for k in P[names[0]]}


def feats(p, ii, zone, extra=()):
    X = [p[k][ii] / (v if v else DUNIT[zone]) for k, v in SCALE.items()]
    return np.stack(X + [np.log(p[k][ii]) / u for k, u in extra], 1)


def match(p, weak, strong, zone, k=K, cal=CAL, use=None, extra=()):
    """k nearest strong-pull partners of each weak pair. Returns weak indices, partner indices (n, k), weights (n, k), 0 beyond the limit."""
    a, b = np.flatnonzero(weak), np.flatnonzero(strong); A, B = feats(p, a, zone, extra), feats(p, b, zone, extra)
    if use is not None:
        A, B = A[:, use], B[:, use]
    d, j = cKDTree(B).query(A, k=np.arange(1, k + 1)); ok = d < cal; keep = ok.any(1); w = ok[keep] / ok[keep].sum(1)[:, None]
    return a[keep], b[j[keep]], w, float(keep.mean())


def balance(p, weak, strong, m):
    """difference of means and of medians (weak minus strong) in units of the weak pairs' spread, before and after."""
    a, j, w, _ = m; out = {}
    for q in list(SCALE) + ["Gb", "M"]:
        sd = p[q][weak].std(); before = (p[q][weak].mean() - p[q][strong].mean()) / sd; d = p[q][a] - (w * p[q][j]).sum(1)
        out[q] = [round(float(before), 3), round(float(d.mean() / sd), 3), round(float(np.sqrt(np.mean(d ** 2))), 3)]
    return out


def group(p, targets, wt, strong, zone, **kw):
    """a set of target pairs with weights and its matched partners: (index, weight) above and below the line."""
    t = np.zeros(len(p["M"]), bool); t[targets] = True; a, j, w, fr = match(p, t, strong, zone, **kw)
    W_ = np.zeros(len(t)); np.add.at(W_, targets, wt); v = W_[a]
    return dict(ni=a, nw=v, di=j.ravel(), dw=(w * v[:, None]).ravel(), found=fr, n=int(t.sum()), distinct=int(len(np.unique(j[w > 0]))), m=(a, j, w, fr))


def beside(p, light, zone, keys, ratio=1.4, k=3):
    """up to k pairs at least `ratio` times heavier beside each light one, alike in `keys` (name, unit) and in distance. Within one unit."""
    X = np.stack([np.log(p[q]) / u for q, u in keys] + [p["dist"] / DUNIT[zone]], 1); L, T, V = [], [], []
    for i in np.flatnonzero(light):
        c = np.flatnonzero(p["M"] >= ratio * p["M"][i]); d = np.sqrt(((X[c] - X[i]) ** 2).sum(1)); o = np.argsort(d)[:k]; o = o[d[o] < 1]
        if len(o):
            L.append(i); T += c[o].tolist(); V += [1 / len(o)] * len(o)
    return np.array(L), np.array(T), np.array(V)


def sets(Z):
    """every matched set of the lane, per sample and footing. Index runs over the wide list followed by the close list."""
    P = {s: props(Z, s) for s in ALL}; S, B = {}, {}
    for z in "UR":
        p = joined(P, (z, "c" + z)); n = len(P[z]["M"]); wide = np.arange(len(p["M"])) < n; s = p["sep"]
        for f in A0:
            y = p["gN"] / A0[f]; weak = wide & (y < 1); G = {}; D = {}
            for nm, a, b in (("main", weak, wide & (y > 4)), ("strict", wide & (y < .5), wide & (y > 8)), ("close", weak, ~wide), ("both", weak, y > 4),
                             ("T1", wide & (y > 4) & (s > 3.2), wide & (y > 4) & (s < 2.5)), ("T2", ~wide & (s > 1.2), ~wide & (s < .7)), ("T3", wide & (y > 6) & (s < 3.5), ~wide & (s > .8))):
                G[nm] = group(p, np.flatnonzero(a), 1.0, b, z); D[nm] = (balance(p, a, b, G[nm]["m"]), a, b)
            for nm, keys in (("samesep", (("sep", .07),)), ("samepull", (("gN", .15),))):
                L, T, V = beside(p, weak, z, keys); st = wide & (y > 4); st2 = st
                T_ok = wide[T]; G[nm + "_light"] = group(p, L, 1.0, st, z); G[nm + "_heavy"] = group(p, T[T_ok], V[T_ok], st2, z)
            S[z, f] = G
            for nm, (b_, a, b) in D.items():
                g = G[nm]; med = lambda q, i: round(float(np.median(p[q][i])), 2)
                B["%s %s %s" % (z, f, nm)] = dict(targets=int(a.sum()), pool=int(b.sum()), matched=round(g["found"], 3), partners=g["distinct"], sep=[med("sep", g["ni"]), med("sep", g["di"][g["dw"] > 0])],
                                                  pull=[round(float(np.median(y[g["ni"]])), 2), round(float(np.median(y[g["di"][g["dw"] > 0]])), 1)], worst=max(abs(v[1]) for q, v in b_.items()), balance=b_)
            for nm in ("samesep", "samepull"):
                l, h = G[nm + "_light"], G[nm + "_heavy"]; mw = lambda q, g: round(float(np.average(q[g["ni"]], weights=g["nw"])), 2)
                B["%s %s %s" % (z, f, nm)] = {k: [mw(q, l), mw(q, h)] for k, q in (("mass", p["M"]), ("sep", s), ("pull", y), ("dist", p["dist"]))} | dict(n=[len(l["ni"]), len(h["ni"])], worst=0)
    return S, B


if __name__ == "__main__":
    Z = np.load(os.path.join(sys.argv[1], "pairs.npz")); S, B = sets(Z); out = {}
    for (z, f), G in S.items():
        for nm, g in G.items():
            for k in ("ni", "nw", "di", "dw"):
                out["%s|%s|%s|%s" % (z, f, nm, k)] = g[k]
    np.savez_compressed(os.path.join(sys.argv[2], "match.npz"), **out); json.dump(B, open(os.path.join(HERE, "wbm5_match.json"), "w"), indent=1)
    for k, v in B.items():
        if "balance" in v:
            print("%-22s targets %5d pool %5d matched %.3f partners %5d  sep %s  pull/a0 %s  worst %.3f%s" % (k, v["targets"], v["pool"], v["matched"], v["partners"], v["sep"], v["pull"], v["worst"], "" if v["worst"] < .1 else "  K1 MISSED"))
            print("      before -> after (in spreads): " + "  ".join("%s %+.2f -> %+.3f" % (q, x[0], x[1]) for q, x in v["balance"].items()))
        else:
            print("%-22s light, heavy: " % k, {q: x for q, x in v.items() if q != "worst"})
