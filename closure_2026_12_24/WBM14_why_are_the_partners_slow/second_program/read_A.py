"""Second program of WBM14: the real pairs, read once: A.   python3 -B read_A.py -> read_A.out"""
from learn import *
from skiesD import ROWS, members
from testD import load
import json
V = {l: np.log(real(l))[None] for l in ALL6}; OUT = {}
own = lambda l, q: V[l if q != "close" else CL[l]]


def contrast(l, f, q, nb=200, **kw):
    K = Kind(l, f, **kw); S = K.base(q); v = own(l, q); return float(K.con(q, v)[0] - S.mean()), float(max(S.std(ddof=1), boots(K, q, v, nb).std(ddof=1)))


def rowA(name, kw={}, ls=WIDE, pools=("mid", "close"), Tkw=None, nb=200):
    W, r = [], []
    for f in FOOTS:
        t = {l: contrast(l, f, "strong", nb, **(kw if Tkw is None else Tkw)) for l in ls}; T, w = join({l: t[l][0] for l in ls}, {l: t[l][1] for l in ls}); eT = np.sqrt(sum((w[l] * t[l][1]) ** 2 for l in ls)); p = {}
        for q in pools: c = {l: contrast(l, f, q, nb, **kw) for l in ls}; p[q] = (sum(w[l] * c[l][0] for l in ls), np.sqrt(sum((w[l] * c[l][1]) ** 2 for l in ls)), {l: (round(c[l][0], 3), round(c[l][1], 3)) for l in ls})
        u = {q: p[q][1] ** -2 for q in p}; I = sum(u[q] * p[q][0] for q in p) / sum(u.values()); eI = sum(u.values()) ** -.5; W.append(word_A(T, eT, I, eI)); r.append(dict(T=T, eT=eT, I=I, eI=eI, pools={q: p[q][:2] for q in p}, Tl={l: [round(x, 3) for x in t[l]] for l in ls}, lists={q: p[q][2] for q in p}))
    w = W[0] if W[0] == W[1] else "CANNOT TELL"; OUT["A " + name] = dict(word=w, r=r)
    print("%-34s T %+.4f +- %.4f / %+.4f +- %.4f   I %+.4f +- %.4f / %+.4f +- %.4f   %-11s (%s / %s)" % (name, r[0]["T"], r[0]["eT"], r[1]["T"], r[1]["eT"], r[0]["I"], r[0]["eI"], r[1]["I"], r[1]["eI"], w, *W), flush=True); return r


print("A. partners minus all strong (T); the same kind in the middle and close pools (I). canonical / alt"); m = rowA("main")
for i, f in enumerate(FOOTS): print("   ", f, "T by list", m[i]["Tl"], "\n      pools joined", {q: [round(float(x), 4) for x in v] for q, v in m[i]["pools"].items()}, "\n      by list", m[i]["lists"])
rowA("middle alone", pools=("mid",)); rowA("close alone", pools=("close",)); rowA("far and never-used", ls=("R", "N")); rowA("old lists alone", ls=("U", "R")); rowA("never-used alone", ls=("N",)); rowA("double-looking left in", dict(row="doubles in")); rowA("both RUWE below 1.05", dict(row="ruwe")); rowA("both stars beyond MG 4", dict(row="mg4"))
print("  my own choices (no vote):"); rowA("  matching in the record's units", dict(how="units"), nb=80); rowA("  matching by ranks, not whitened", dict(how="ranks"), nb=80); rowA("  1 partner", dict(k=1), nb=80); rowA("  10 partners", dict(k=10), nb=80); rowA("  balance by partners", dict(bal="partners"), nb=80)

