"""Step 24 (final look): a yardstick for 'without the hosts that carry it'. Invented skies on the real hosts and places of B, C, D, E, for a world that follows the law (level 0.73) or a halo relation:
the hosts whose loss lowers (or raises) the smallest lead most are left out as in s22, and the lead is read again. No real speed is used.
usage: s24_carriers.py nsky [footing]"""
import sys
WHAT = sys.argv[1:]
sys.argv = ["s24"]
import s21_final as F
from s21_final import *
from real import *
ft = WHAT[1] if len(WHAT) > 1 else "canonical"
P = Log("s24_carriers_" + ft)
F.P = W.P = lambda *a: None
L = F.lines()
M = F.load("main")
W.MAIN = M
F.P = W.P = P
names = "BCDE"
SS = {n: ready(n, ft) for n in names}
S = F.big(M, ft, "main", names)


def infl(s, x, p, f_):
    n = s["hid"].max() + 1
    w = 1./np.bincount(s["hid"])[s["hid"]]
    mm = s["m"] - 11
    q = np.arange(len(x))

    def nl(p):
        y = np.clip((s["m"] + np.log10(s["H"]) + (p[0] + p[1]*mm)/np.log(10) - LM[0])/.05, 0, len(LM) - 1.001)
        j = y.astype(int)
        t = y - j
        s2 = np.exp(2*((1 - t)*s["TT"][q, j] + t*s["TT"][q, j + 1])) + s["e2"]
        g = np.exp(-x*x/2/s2)/(np.sqrt(2*np.pi*s2)*erf(V/np.sqrt(2*s2)))
        f = f_[s["c"]]
        return np.bincount(s["hid"], w*np.log((1 - f)*g + f/(2*V)), n)
    h = .02
    e = np.eye(2)*h
    sc = np.stack([(nl(p + e[j]) - nl(p - e[j]))/2/h for j in (0, 1)], 1)
    H = np.array([[(nl(p + e[a] + e[b]).sum() - nl(p + e[a] - e[b]).sum() - nl(p - e[a] + e[b]).sum() + nl(p - e[a] - e[b]).sum())/4/h/h for b in (0, 1)] for a in (0, 1)])
    return sc @ np.linalg.inv(H)


def mn(y):
    return min(verdict(y, S, L, ft, names)["lead"].values())


def one(x):
    r = {n: fit(x[n], SS[n]["m"], SS[n]["H"], SS[n]["hid"], SS[n]["TT"], SS[n]["c"], SS[n]["e2"], start=(-.3, .3), full=True) for n in names}
    y0 = np.concatenate([r[n]["p"] for n in names])
    g = np.array([(mn(y0 + d) - mn(y0 - d))/.04 for d in np.eye(8)*.02])
    I = [infl(SS[n], x[n], r[n]["p"], r[n]["f"]) @ g[2*i:2*i + 2] for i, n in enumerate(names)]
    who = np.concatenate([np.full(len(a), i) for i, a in enumerate(I)])
    hh = np.concatenate([np.arange(len(a)) for a in I])
    o = np.argsort(np.concatenate(I))
    out = [mn(y0)]
    for q in (o, o[::-1]):
        for N in (5, 10, 20):
            y = []
            for i, n in enumerate(names):
                k = ~np.isin(SS[n]["hid"], hh[q[:N]][who[q[:N]] == i])
                y.append(fit(x[n][k], SS[n]["m"][k], SS[n]["H"][k], tie(SS[n]["hid"][k]), SS[n]["TT"][k], SS[n]["c"][k], SS[n]["e2"], start=r[n]["p"]))
            out.append(mn(np.concatenate(y)))
    return out


rng = np.random.default_rng(77)
for t, tr in (("the law, level 0.73", None), ("halos of UniverseMachine, 0.1 dex", ("UniverseMachine", "n1")), ("halos of Bilicki2021, 0 dex", ("Bilicki2021", "n0")), ("halos of Zhang2022, 0.1 dex", ("Zhang2022", "n1"))):
    o = []
    for _ in range(int(WHAT[0])):
        x = {}
        for n in names:
            s = SS[n]
            p = np.array([np.log(.73), 0.]) if tr is None else L[(n, ft, tr[1])] + SH[tr[0]][tr[1]]
            v = sr_draw(s["p"], s["R"], np.exp(p[0] + p[1]*(s["m"] - 11))*s["H"]*10**s["m"], A0[ft], rng) + rng.normal(size=len(s["m"]))*np.sqrt(s["e2"])
            fl = (rng.random(len(v)) < TC["floor_" + n][s["c"]]) | (np.abs(v) > V)
            x[n] = np.where(fl, rng.uniform(-V, V, len(v)), v)
        o.append(one(x))
    o = np.array(o)
    P("%s, %s, %d skies: smallest lead %+.1f +- %.1f; without 5, 10, 20 carriers %s; without 5, 10, 20 fighters %s" % (ft, t, len(o), o[:, 0].mean(), o[:, 0].std(), " ".join("%+.1f" % q for q in o[:, 1:4].mean(0)), " ".join("%+.1f" % q for q in o[:, 4:].mean(0))))
