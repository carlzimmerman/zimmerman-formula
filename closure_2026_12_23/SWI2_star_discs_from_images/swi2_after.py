#!/usr/bin/env python3
"""SWI2, AFTER THE FACT, changes no word.   python3 -B swi2_after.py attack | halos | age
attack: faults that star masses, sizes and colours do not cover, put into the real galaxies or into the made-up ones
halos:  other models weigh the stars inside with themselves true and forecast the edge: slope with gas share, and level by mass
age:    the fresh galaxies with an SDSS spectrum (GSP2's match): does the age of the middle go with the edge miss?
Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys, os, math
sys.dont_write_bytecode = True
import swi2 as W
import numpy as np

S, E, P, D, A, L10, A0, SM = W.S, W.E, W.P, W.D, W.A, W.L10, W.A0, W.SM
L = W.light()
a0 = A0["canonical"]
G = {w: W.dress(w, L) for w in SM}
ERR = {w: W.ld("swi2_t0.json")["canonical"][w] for w in SM}
E1 = {w: math.hypot(ERR[w]["chance"][0], math.sqrt(sum(v[0] ** 2 for v in ERR[w]["shift"].values()))) for w in SM}
WT = np.array([E1[w] ** -2 for w in SM])
WT = WT / WT.sum()
FALSE = {w: np.array(ERR[w]["false"]) for w in SM}


def joined(f, false=None):
    """joined slope and slope beside size, false trends taken off"""
    v = np.array([W.slopes(f(w, G[w]), a0)[0] - (false or FALSE)[w] for w in SM])
    return WT @ v


if sys.argv[1] == "attack":
    e = W.join(ERR)
    print("as run: b %+.3f (joined error %.3f), beside size %+.3f (%.3f)" % (*[joined(lambda w, g: g)[0], e["eb"]], joined(lambda w, g: g)[1], e["ebs"]))
    out = lambda lab, v: print("  %-86s b %+.3f (%+.1f errors), beside size %+.3f (%+.1f)" % (lab, v[0], v[0] / e["eb"], v[1], v[1] / e["ebs"]), flush=True)

    def blur(w, g, k):
        o = []
        for q in g:
            h = q["r"][1] - q["r"][0]
            up = 1 + k * (h / q["r"]) ** 2 * np.clip(L10(3 * q["Rd"] / q["r"]) + 0.5, 0, 1)
            o.append(dict(q, V=q["V"] * up) if w == "fresh" else q)
        return o

    out("fresh, inner speeds raised for the blur of the beam, 0.1 (ring step / radius)^2", joined(lambda w, g: blur(w, g, 0.1)))
    out("the same, 0.3", joined(lambda w, g: blur(w, g, 0.3)))
    out("random motions of the gas, 10 km/s, held up by pressure: V^2 + 100 * 2 r / gas scale", joined(lambda w, g: [dict(q, V=np.sqrt(q["V"] ** 2 + 100 * np.minimum(q["r"] / (0.25 * q["r"][-1]), 4))) for q in g]))
    out("molecular gas laid like the stars, a fifth of their mass (gas share changed, pull free)", joined(lambda w, g: [dict(q, Mg=q["Mg"] + 0.2 * q["Ms"], x=L10((q["Mg"] + 0.2 * q["Ms"]) / q["Ms"]) - A.mid(np.clip(L10(q["Ms"] * 1.2 + q["Mg"]), 8.5, 11.5)), mb=L10(q["Ms"] * 1.2 + q["Mg"])) for q in g]))
    out("star mass per light at the edge lower by 0.10 dex than colours say", joined(lambda w, g: [dict(q, st=np.r_[q["st"][:-1], q["st"][-1] * 10 ** -0.1]) for q in g]))
    out("the same, HIGHER by 0.10 dex", joined(lambda w, g: [dict(q, st=np.r_[q["st"][:-1], q["st"][-1] * 10 ** 0.1]) for q in g]))
    out("the same, HIGHER by 0.20 dex", joined(lambda w, g: [dict(q, st=np.r_[q["st"][:-1], q["st"][-1] * 10 ** 0.2]) for q in g]))
    out("gas masses all too high: half of them", joined(lambda w, g: [dict(q, gs=0.5 * q["gs"]) for q in g]))
    out("only curves flat between the last two rings (within 5 per cent)", joined(lambda w, g: [q for q in g if abs(q["V"][-1] / q["V"][-2] - 1) < 0.05]))
    rng = np.random.default_rng(12)

    def worse(w, star, dist):
        """false trend when single star masses and distances are worse than assumed"""
        R = []
        for _ in range(40):
            f = W.fake(G[w], rng, a0)
            o = []
            for q in f:
                m, d = star * rng.normal(), dist * rng.normal()
                Ms, Mg = q["Ms"] * 10 ** (m + 2 * d), q["Mg"] * 10 ** (2 * d)
                mb = L10(Ms + Mg)
                o.append(dict(q, r=q["r"] * 10 ** d, st=q["st"] * 10 ** (m + d), gs=q["gs"] * 10 ** d, Ms=Ms, Mg=Mg, mb=mb, x=L10(Mg / Ms) - A.mid(np.clip(mb, 8.5, 11.5))))
            R.append(W.slopes(o, a0)[0])
        return np.mean(R, 0)

    for lab, s, d in (("single star masses worse by 0.15 dex more", 0.15, 0.0), ("single distances worse by 0.10 dex more", 0.0, 0.10)):
        out("false trend if " + lab, joined(lambda w, g: g, {w: worse(w, s, d) for w in SM}))
    one = []
    for w in SM:
        for i in range(len(G[w])):
            v = W.slopes(G[w][:i] + G[w][i + 1:], a0)[0][0] - FALSE[w][0]
            one.append(v * WT[SM.index(w)] + (ERR[SM[1 - SM.index(w)]]["b"][0]) * WT[1 - SM.index(w)])
    print("  any single galaxy left out: b from %+.4f to %+.4f" % (min(one), max(one)))

if sys.argv[1] == "halos":
    U = S.U

    def edge(H, m):
        n = [len(g["r"]) for g in H]
        c = lambda k: np.concatenate([g[k] for g in H])
        e = lambda k: np.repeat([float(g[k]) for g in H], n)
        r, V, eV, st, gs, i, Ms, Mg = c("r"), c("V"), c("eV"), c("st"), c("gs"), c("i"), e("Ms"), e("Mg")
        j, last, s2, C, R = np.repeat(np.arange(len(H)), n), np.cumsum(n) - 1, (eV / V / math.log(10)) ** 2 + 0.03 ** 2, [], []
        for u in U:
            q = 10 ** u
            b = st * q + gs
            f = S.speed(st * q, gs, r, a0, 1.0 if m == "law" else 0.0) if m in ("law", "gas0") else D.fore(dict(r=r, Ms=Ms * q, Mg=Mg, st=np.where(b > 1, st * q, 1.0), gs=np.where(b > 1, gs, 0.0)), m, a0)
            y = L10(V) - f
            C.append(np.bincount(j, np.where(i, y * y / s2, 0)))
            R.append(y[last])
        C, R = np.array(C), np.array(R)
        w_ = np.exp(-0.5 * (C - C.min(0)))
        return (w_ / w_.sum(0) * R).sum(0)

    B = ((9, 9.75), (9.75, 10.4), (10.4, 12))
    print("canonical; false trends of the law taken off all; chance errors; level = middle edge miss at log ordinary mass 9 to 9.75, to 10.4, to 12")
    for m in ("law", "gas0", "count", "moster", "behroozi", "lensing"):
        t, sl, sc = "", [], []
        for w in SM:
            y = edge(G[w], m)
            o = S.pack(G[w])
            b = S.slope(y, o)[0] - FALSE[w][0]
            c = np.std([S.slope(y, o, v)[0] for v in S.draws(len(y), np.random.default_rng(4), 200)])
            sl.append(b)
            sc.append(c)
            t += " | %s %+.3f +- %.3f, level %s, spread %.3f" % (w, b, c, " ".join("%+.3f" % np.median(y[(o["mb"] >= a) & (o["mb"] < z)]) for a, z in B), 1.4826 * np.median(abs(y - np.median(y))))
        print("  %-9s joined slope %+.3f +- %.3f%s" % (m, WT @ sl, math.hypot(*(WT * sc)), t), flush=True)

if sys.argv[1] == "age":
    sys.path.insert(0, os.path.join(W.HERE, "..", "GSP2_ages_from_spectra"))
    import gsp2 as Q
    at = {q["name"]: (float(q["ra"]), float(q["dec"])) for q in W.T}
    T = Q.spectra()
    place = np.array([at[g["n"]] for g in G["fresh"]])
    best = []
    for ra, de in place:
        s = np.hypot((T[:, 0] - ra) * np.cos(np.radians(de)), T[:, 1] - de) * 3600
        i = int(np.argmin(s))
        best.append(i if s[i] < 3 else -1)
    m = np.array(best)
    H = [g for g, i in zip(G["fresh"], m) if i >= 0]
    d = T[m[m >= 0], 4]
    k = np.isfinite(d) & (d > 0.8) & (d < 2.5)
    H, d = [g for g, a in zip(H, k) if a], d[k]
    for ft, a in A0.items():
        y, u, q = W.slopes(H, a)[2]
        dr = S.draws(len(y), np.random.default_rng(4), 300)
        f = lambda w=None: S.slope(y, q, w, cols=(L10(q["Rd"]), d))
        p, e = f(), np.std([f(v) for v in dr], 0)
        print("[%s] n %d: edge miss with gas share %+.3f +- %.3f, star size %+.3f +- %.3f, age (Dn4000) %+.3f +- %.3f, all in one fit; star factor asked for against age %+.2f dex per unit" % (ft, len(y), p[0], e[0], p[1], e[1], p[2], e[2], S.slope(u, q, cols=(d,))[1]))
print(W.TAIL)
