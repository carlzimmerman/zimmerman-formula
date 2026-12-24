#!/usr/bin/env python3
"""WBM10, reading (rules: FROZEN_CRITERIA.md). checks() opens made-up skies only; real() opens the real speeds. Called by wbm10.py."""
import re
from wbm10 import *
FL = {f: f[:3] for f in FOOTS}; ERR = 2.0


class Foot:
    def __init__(self, f):
        self.f = f; self.J = pickle.load(open(os.path.join(OUT, "skies_%s.pkl" % f), "rb")); self.F = pickle.load(open(os.path.join(OUT, "fits_%s.pkl" % f), "rb")); self.S = self.J["S"]; J = self.J; nm = "7 three nearest, WBM5"
        d = {z: J["main", "B", "walk"][nm, z].mean() - J["main", "N", "walk"][nm, z].mean() for z in "UR"}; e = {z: J["main", "N", "walk"][nm, z].std(ddof=1) for z in "UR"}; sy = {z: L9.SYS[z][f] * d[z] / (L9.GAM[f] - 1) for z in "UR"}
        w = {z: 1 / (e[z] ** 2 + sy[z] ** 2) for z in "UR"}; self.d = d; self.w = {z: w[z] / sum(w.values()) for z in "UR"}

    def other(self, c, part, sd, pools=("middle", "close")):
        """the pools put together in each zone with the inverse squares of the sky scatters sd"""
        o = {}
        for z in "UR":
            q = {p: 1 / sd[z, p, part] ** 2 for p in pools}; t = sum(q.values()); o[z] = sum(q[p] / t * c[z, p, part] for p in pools)
        return o

    def share(self, c, zones="UR"):
        return -sum(self.w[z] * c[z] for z in zones) / sum(self.w[z] * self.d[z] for z in zones)

    def all(self, c, part, sd, zones="UR", pools=("middle", "close")):
        T = self.share({z: c[z, "strong", part] for z in "UR"}, zones); return T, self.share(self.other(c, part, sd, pools), zones)

    def sd(self, case="main"):
        J = self.J[case, "N"]; return {k: J[k].std(ddof=1) for k in J if len(k) == 3}

    def joined(self, c, sd):
        o = {}
        for z in "UR":
            q = {p: 1 / sd[z, p, "whole"] ** 2 for p in POOLS}; t = sum(q.values()); o[z] = c[z, "weak"] - c[z, "ref"] - sum(q[p] / t * c[z, p, "whole"] for p in POOLS)
        return o

    def chi2(self, c, sd):
        o = {}
        for z in "UR":
            x = np.array([c[z, p, "whole"] for p in POOLS]); q = 1 / np.array([sd[z, p, "whole"] for p in POOLS]) ** 2; o[z] = float((q * (x - (q * x).sum() / q.sum()) ** 2).sum())
        return o


def word(R, tag):
    """R[f][tag] = T, I, errors eT, eI, eTI, apart (middle against close, in errors)"""
    q = [R[f][tag] for f in FOOTS]
    if any(abs(x["pools"]) > 2.5 for x in q if x["pools"] is not None): return "CANNOT TELL"
    if all(abs(x["I"]) >= ERR * x["eI"] and x["I"] * x["T"] > 0 and abs(x["T"] - x["I"]) < ERR * x["eTI"] for x in q): return "KIND"
    if all(abs(x["I"]) < ERR * x["eI"] and abs(x["T"] - x["I"]) >= ERR * x["eTI"] for x in q): return "CHANCE"
    return "CANNOT TELL"


def checks():
    J = {}; ok = {}
    for f in FOOTS:
        X = Foot(f); sd = X.sd(); K = X.J["known", "N"]; o = J[f] = {}
        for part in ("first", "second", "whole"):
            M = X.all(X.J["main", "N"], part, sd); T, I = X.all(K, part, sd); e = [max(m.std(ddof=1), k.std(ddof=1)) for m, k in zip(M, (T, I))]; o["C1 " + part] = dict(strong=round(T.mean(), 3), other=round(I.mean(), 3), errors_of_mean=[round(e[0] / 8, 3), round(e[1] / 8, 3)], errors=[round(e[0], 3), round(e[1], 3)], beyond2=round(float((abs(I - M[1].mean()) > 2 * e[1]).mean()), 3))
        ok[f, "C1"] = all(abs(x["strong"]) < 2.5 * x["errors_of_mean"][0] and abs(x["other"]) < 2.5 * x["errors_of_mean"][1] and x["beyond2"] < .1 for k, x in o.items() if k[:2] == "C1"); bad = []
        for l in open(os.path.join(HERE, "wbm10_size.out")):             # C2' of addendum A: functions planted with a spread of 0.10
            if l.startswith(("canonical ", "alt ")): at = l.split()[0]
            if at == f and " sign " in l:
                q = [float(x) for x in re.findall(r"(?:strong|others) ([+-][0-9.]+)", l)]; nm = l[:35].strip(); worst = max(abs(q[i] - q[i + 1]) for i in (0, 2, 4)); o["C2 " + nm + l[35:43].replace("sign", "")] = dict(strong_whole=q[4], other_whole=q[5], worst_difference=round(worst, 3))
                if worst > .11 and nm not in bad: bad.append(nm)
        o["C2 failed"] = bad; ok[f, "C2"] = len(bad) < 2; s = X.S; o["C3"] = dict(miss=max(v["off"] for v in s.values()), smallest=min((v["eff"][k], *q, k) for q, v in s.items() for k in ("mix", "all", "near"))); ok[f, "C3"] = o["C3"]["miss"] < .001 and o["C3"]["smallest"][0] > 400
        N, B = (X.joined(X.J["main", h], sd) for h in "NB"); r = {}
        for h, aim in (("N", 0), ("B", 1)):
            Q = X.joined(X.J["known", h], sd); a = [L9.share(f, {z: Q[z][i] for z in "UR"}, N, B, "match")["all"]["A"] for i in range(64)]; r[h] = [round(float(np.mean(a)), 3), round(float(np.std(a, ddof=1) / 8), 3)]
        o["C4"] = r; ok[f, "C4"] = abs(r["N"][0]) < 2.5 * r["N"][1] and abs(r["B"][0] - 1) < 2.5 * r["B"][1]
    J["ok"] = {"%s %s" % k: bool(v) for k, v in ok.items()}
    for f in FOOTS:
        for k, v in J[f].items(): print(FL[f], k, v)
    print(J["ok"]); json.dump(J, open(os.path.join(HERE, "wbm10_checks.json"), "w"), indent=1, default=str)


def boots(D, X, r, n=300, seed=5):
    """contrasts of the real pairs with one random weight for each pair"""
    g = np.random.default_rng(seed); S2 = {}; q = {l: g.exponential(size=(n, len(r[l]))) for l in r}; o = {}
    for (z, pool), s in X.S.items():
        l = s["list"]; x = np.broadcast_to(r[l][s["b"]], (n, len(s["b"]))); w = q[l][:, s["b"]]; L = {k: wmeds(x, w * s[k]) for k in ("mix", "all", "near", "raw")}
        for k, (a, b) in PART.items(): o[z, pool, k] = L[a] - L[b]
        if pool == "strong": o[z, "ref"] = L["mix"]; o[z, "weak"] = wmeds(np.broadcast_to(r[l][s["a"]], (n, len(s["a"]))), q[l][:, s["a"]])
    return o


def real(fake=None):
    assert all(json.load(open(os.path.join(HERE, "wbm10_checks.json")))["ok"].values()), "a check failed"
    D = Data(); J = {"rows": {}}; lists = ("U", "R", "cU", "cR"); V = {l: D.real(l, "all") if fake is None else D.sky("known", l, "N")[fake].astype(float) for l in lists}; B9 = json.load(open(os.path.join(HERE, "..", "WBM9_stars_weighed_by_colour_too", "wbm9_strong.json"))); R = {}; row = {}
    for f in FOOTS:
        X = Foot(f); sd = X.sd(); o = J[f] = {}; N, B = X.J["main", "N"], X.J["main", "B"]; r = {l: D.r(l, V[l]) for l in lists}; c = {k: v[0] for k, v in contrasts(X.S, {l: r[l][None] for l in lists}).items()}; bt = boots(D, X, r)
        # the walk
        wk = {k: v[0] for k, v in walk(X.S, {z: V[z][None] for z in "UR"}).items()}; steps = {}
        for nm in FITS:
            v = {z: D.fit(z, V[z], np.zeros(len(V[z])), f, seeds=32, keep=FITS[nm](D.P[z]["gN"] / A0[f]))[0] for z in "UR"}; steps[nm] = (v, *({z: X.F[h, nm, z] for z in "UR"} for h in "NB"), "fit")
        for nm in sorted({k[0] for k in wk}): steps[nm] = ({z: wk[nm, z] for z in "UR"}, *({z: X.J["main", h, "walk"][nm, z][:128] for z in "UR"} for h in "NB"), "match")
        A = {}; W_ = o["walk"] = {}
        for nm, (v, n, b, kd) in steps.items():
            q = L9.share(f, v, n, b, kd)["all"]; A[nm] = (q["A"], *(((sum(q["w"][z] * S_[z] for z in "UR") - q["n0"]) / q["D"]) for S_ in (n, b))); W_[nm] = dict(share=q["A"], err=q["err"], zN=q["zN"], zB=q["zB"])
        nm = list(steps)
        for i in range(1, len(nm)):
            a, b = A[nm[i - 1]], A[nm[i]]; e = max((b[j] - a[j]).std(ddof=1) for j in (1, 2)); W_[nm[i]].update(change=round(b[0] - a[0], 3), error=round(float(e), 3)); a = A[nm[0]]; e = max((b[j] - a[j]).std(ddof=1) for j in (1, 2)); W_[nm[i]].update(from_first=round(b[0] - a[0], 3), its_error=round(float(e), 3))
        # the test
        def read(c, bt, part, zones="UR", pools=("middle", "close"), case="main", tk=None):
            t = lambda C: X.all(C, tk or part, sd, zones)[0]; i = lambda C: X.all(C, part, sd, zones, pools)[1]; S1, S2 = X.J[case, "N"], X.J["known", "N"]; m = (t(S1).mean(), i(S1).mean()); T, I = t(c) - m[0], i(c) - m[1]; e = lambda g: max(float(np.std(g(C), ddof=1)) for C in (S1, S2, bt)); d = None
            if len(pools) == 2:
                g = lambda C: X.all(C, part, sd, zones, ("middle",))[1] - X.all(C, part, sd, zones, ("close",))[1]; d = round(float((g(c) - g(S1).mean()) / e(g)), 2)
            return dict(T=round(float(T), 3), eT=round(e(t), 3), I=round(float(I), 3), eI=round(e(i), 3), eTI=round(e(lambda C: t(C) - i(C)), 3), pools=d)
        dl = {l: D.delta(l, B9[f]["main"]["b"]) / 2 for l in lists}; r9 = {l: r[l] - dl[l] for l in lists}; c9 = {k: v[0] for k, v in contrasts(X.S, {l: r9[l][None] for l in lists}).items()}; b9 = boots(D, X, r9)
        R[f] = {p: read(c, bt, p) for p in ("first", "second", "whole")}; zz = {"middle pairs alone": dict(pools=("middle",)), "close pairs alone": dict(pools=("close",)), "near alone": dict(zones="U"), "far alone": dict(zones="R"), "published orbit shapes": dict(case="published"), "no hidden stars": dict(case="nohidden")}
        row[f] = {k: read(c, bt, "whole", **kw) for k, kw in zz.items()}; row[f]["masses corrected for colour and brightness"] = read(c9, b9, "whole"); row[f]["partners not balanced"] = read(c, bt, "raw"); o["test"] = R[f]; o["rows"] = row[f]
        o["contrasts, near and far, each pool"] = {"%s %s %s" % k: round(float(-v / X.d[k[0]]), 3) for k, v in c.items() if len(k) == 3}; o["their errors"] = {"%s %s %s" % k: round(float(max(N[k].std(ddof=1), bt[k].std(ddof=1)) / X.d[k[0]]), 3) for k in c if len(k) == 3}
        # the joined reading
        ch = X.chi2(c, sd); q = L9.share(f, X.joined(c, sd), X.joined(N, sd), X.joined(B, sd), "match", {z: float(np.std(X.joined(bt, sd)[z], ddof=1)) for z in "UR"}); o["joined"] = {t: {k: q[t][k] for k in ("A", "err", "stat", "zN", "zB")} for t in q}; o["joined"]["chi2 of the pools"] = {z: round(v, 2) for z, v in ch.items()}; J.setdefault("j", {})[f] = q
        n1 = {z: X.J["published", "N"][z, "weak"].mean() - X.J["published", "N"][z, "ref"].mean() for z in "UR"}; Np, Bp = X.joined(X.J["published", "N"], sd), X.joined(X.J["published", "B"], sd); q = L9.share(f, X.joined(c, sd), Np, Bp, "match", {z: float(np.std(X.joined(bt, sd)[z], ddof=1)) for z in "UR"}); o["joined, published shapes"] = {k: q["all"][k] for k in ("A", "err", "zN", "zB")}
    J["words"] = {p: word(R, p) for p in R["alt"]}; J["rows"] = {k: word(row, k) for k in row["alt"]}; w = J["words"]["whole"]; J["word"] = w + ("; FRAGILE by " + ", ".join(k for k, x in J["rows"].items() if x != w) if any(x != w for x in J["rows"].values()) else ""); jj = J.pop("j"); J["joined word"] = L9.word(jj) if all(v < 9.2 for f in FOOTS for k, v in J[f]["joined"]["chi2 of the pools"].items()) else "not formed"
    for f in FOOTS:
        for k, v in J[f].items():
            print(FL[f], k)
            for a, b in v.items(): print("     %-42s %s" % (a, b))
    print("words of the parts", J["words"]); print("rows", J["rows"]); print("LANE WORD", J["word"]); print("joined reading", J["joined word"]); json.dump(J, open(os.path.join(HERE, "wbm10.json") if fake is None else os.path.join(OUT, "fake_%d.json" % fake), "w"), indent=1, default=float)


def trial():
    real(7)
