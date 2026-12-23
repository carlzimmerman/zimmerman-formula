"""Step 23 (final look).
joint: B shares hosts with D and E. All hosts redrawn together; the correlation between the samples' lines goes into the judge.
trend: does the need change with redshift at the same star mass (as step 17), with E.
usage: s23_more.py joint | trend | levels"""
import sys
WHAT = sys.argv[1:]
sys.argv = ["s23"]
import s21_final as F
from s21_final import *
from real import *
P = Log("s23_" + WHAT[0])
F.P = W.P = lambda *a: None
L = F.lines()
M = F.load("main")
W.MAIN = M
F.P = W.P = P


def joint():
    for ft in FEET:
        G_ = {n: (ready(n, ft),) for n in "BDE"}
        G_ = {n: (s[0], speeds(s[0])) for n, s in G_.items()}
        nh = len(raw("desi")[0]["z"])
        rng = np.random.default_rng(21)
        o = []
        for _ in range(80):
            mu = rng.poisson(1., nh).astype(float)
            t = []
            for n in "BDE":
                s, x = G_[n]
                hu = np.unique(s["h"])
                t.append(run(s, x, mult=mu[hu], start=M["%s_%s_p" % (n, ft)]))
            o.append(np.concatenate(t))
        R_ = np.corrcoef(np.array(o).T)
        P("%s: hosts of B that are hosts of D or E too: %d of %d" % (ft, np.isin(np.unique(G_["B"][0]["h"]), np.r_[G_["D"][0]["h"], G_["E"][0]["h"]]).sum(), len(np.unique(G_["B"][0]["h"]))))
        P("   correlations of B with E: a-a %+.2f, b-b %+.2f; B with D: %+.2f, %+.2f; D with E %+.2f, %+.2f (chance +-0.11)" % (R_[0, 4], R_[1, 5], R_[0, 2], R_[1, 3], R_[2, 4], R_[3, 5]))
        names = "BCDE"
        S = F.big(M, ft, "main", names)
        e = np.sqrt(np.diag(S))
        ix = {"B": 0, "D": 2, "E": 4}
        Q = S.copy()
        for i, a in enumerate(names):
            for j, b in enumerate(names):
                if i != j and a in ix and b in ix:
                    Q[2*i:2*i + 2, 2*j:2*j + 2] = R_[ix[a]:ix[a] + 2, ix[b]:ix[b] + 2]*np.outer(e[2*i:2*i + 2], e[2*j:2*j + 2])*.8          # noise in 80 redraws would inflate them
        y = np.concatenate([M["%s_%s_p" % (n, ft)] for n in names])
        say("main", ft, names, verdict(y, S, L, ft, names))
        say("shared hosts counted", ft, names, verdict(y, Q, L, ft, names))


def trend():
    G5 = np.array([-.8, -.3, .2, .7, 1.2])

    def three(x, m, H, hid, TT, c, e2, z, **k):
        u = (z - .08)/.05
        r = [fit(x, m, H*np.exp(g*u), hid, TT, c, e2, full=True, **k) for g in G5]
        q = np.polyfit(G5, [f["nll"] for f in r], 2)
        return (-q[1]/2/q[0] if q[0] > 0 else np.nan), np.array([f["p"] for f in r])
    tot = []
    for nm in "BACDE":
        s = ready(nm, "canonical")
        x = speeds(s)
        a = (x, s["m"], s["H"], s["hid"], s["TT"], s["c"], s["e2"], s["z"])
        g0, r = three(*a)
        n = s["hid"].max() + 1
        rng = np.random.default_rng(6)
        bt = [three(*a, mult=np.bincount(rng.integers(0, n, n), minlength=n).astype(float), start=r[2])[0] for _ in range(24)]
        e = 1.4826*np.nanmedian(np.abs(bt - np.nanmedian(bt)))
        tot.append((g0, e))
        b = [np.interp(g0, G5, r[:, i]) for i in (0, 1)]
        P("%s: change of ln(need/held) per 0.05 in redshift at the same star mass %+.2f +- %.2f; then level at z 0.08 %.2f, slope %+.2f; median z %.3f" % (nm, g0, e, np.exp(b[0]), b[1], np.median(s["z"])))
    t = np.array(tot)
    w = 1/t[:, 1]**2
    for i, q in ((slice(0, 5), "all five"), ([0, 2, 3, 4], "B, C, D, E")):
        P("%s together %+.2f +- %.2f" % (q, (w[i]*t[i, 0]).sum()/w[i].sum(), w[i].sum()**-.5))


def levels():
    """how the word hangs on what the rule allows: level of the halos known to 15, 25, 40 per cent or not at all; law's level held at one value; extra error of the slope"""
    for ft in FEET:
        y = np.concatenate([M["%s_%s_p" % (n, ft)] for n in "BCDE"])
        S = F.big(M, ft, "main", "BCDE")
        for t, k in (("halo level to 0.15", dict(lev=.15)), ("halo level to 0.25", dict(lev=.25)), ("halo level to 0.40 (rule)", dict()), ("halo level free", dict(lev=5.)), ("law level free too", dict(lev=5., rng=(.05, 20.))), ("law level 0.76", dict(rng=(.76, .76))), ("slopes to 0.35", dict(slope=.35))):
            say(t, ft, "BCDE", verdict(y, S, L, ft, "BCDE", **k))
        for n in "BCDE":
            say("without " + n, ft, "BCDE".replace(n, ""), verdict(np.concatenate([M["%s_%s_p" % (j, ft)] for j in "BCDE" if j != n]), F.big(M, ft, "main", "BCDE".replace(n, "")), L, ft, "BCDE".replace(n, "")))


dict(joint=joint, trend=trend, levels=levels)[WHAT[0]]()
