"""Step 17: does the level change with redshift at the same star mass? ln(need/held) = a + b (m-11) + c (z-0.08)/0.05, per sample, and the same on the simulated B and C. canonical only"""
from real import *
P = Log("s17_redshift")
G5 = np.array([-.8, -.3, .2, .7, 1.2])


def three(x, m, H, hid, TT, c, e2, z, **k):
    u = (z - .08)/.05
    r, L = [], []
    for g in G5:
        f = fit(x, m, H*np.exp(g*u), hid, TT, c, e2, full=True, **k)
        r.append(f["p"])
        L.append(f["nll"])
    q = np.polyfit(G5, L, 2)
    return (-q[1]/2/q[0] if q[0] > 0 else np.nan), np.array(r), np.array(L)


tot = []
for nm in "BACD":
    s = ready(nm, "canonical")
    x = speeds(s)
    a = (x, s["m"], s["H"], s["hid"], s["TT"], s["c"], s["e2"], s["z"])
    g0, r, L = three(*a)
    n = s["hid"].max() + 1
    rng = np.random.default_rng(6)
    bt = [three(*a, mult=np.bincount(rng.integers(0, n, n), minlength=n).astype(float), start=r[2])[0] for _ in range(40)]
    e = 1.4826*np.nanmedian(np.abs(bt - np.nanmedian(bt)))
    tot.append((g0, e))
    b = np.array([np.interp(g0, G5, r[:, i]) for i in (0, 1)])
    P("%s: change of ln(need/held) per 0.05 in redshift at the same star mass %+.2f +- %.2f; then level at z 0.08 %.2f, slope %+.2f; median z of the pairs %.3f" % (nm, g0, e, np.exp(b[0]), b[1], np.median(s["z"])))
t = np.array(tot)
w = 1/t[:, 1]**2
P("A, B, C, D together %+.2f +- %.2f; chi2 for one value %.1f for 3" % ((w*t[:, 0]).sum()/w.sum(), w.sum()**-.5, (w*(t[:, 0] - (w*t[:, 0]).sum()/w.sum())**2).sum()))
from prof import fitbreak, WIDE
for nm in "BC":
    o = []
    for v in ("n1", "s1a", "s1b", "s1c"):
        S = np.load(os.path.join(CACHE, "sim_%s.npz" % v))
        p, e, rat = S["pairs_" + nm], S["e_" + nm], S["rat_" + nm]
        p = p[(np.abs(p[:, 2]) < 2000) & (p[:, 1] < 300)]
        q = tuple(np.load(os.path.join(CACHE, "simline_%s.npz" % v))["prof_" + nm])
        m = p[:, 3]
        o.append(three(p[:, 2], m, meanW(m, "canonical") + .95, tie(p[:, 0].astype(int)), rows(table(q, A0["canonical"]), p[:, 1]), cells(p[:, 1], m, CUT[nm]), 0., p[:, 5], pw=rat[np.clip(np.digitize(m, e) - 1, 0, len(rat) - 1)])[0])
    P("simulated %s, 0.1 dex, four draws: %+.2f, spread %.2f" % (nm, np.mean(o), np.std(o)))
