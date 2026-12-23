"""Step 16: what the halos' misfit is made of. The simulated lines again (B, C, D) with (i) their own number profile or the real sample's (one yardstick for both),
(ii) halos as they are or reweighted at fixed star mass to the real companion numbers (step 13; D takes B's ratios). Then the joint words, and the words from slopes alone (levels free on both sides)."""
import sys
sys.argv = ["s16"]
import s10_words as W
from real import *
from prof import fitbreak, WIDE
P = W.P = Log("s16_yardstick")
M = W.load("main")
W.MAIN = M
BE = np.array([10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8])
POW = dict(n0=dict(B=1.10, C=.80), n1=dict(B=1.35, C=1.10))
DR = {"n0": ("n0", "s0a", "s0b"), "n1": ("n1", "s1a", "s1b")}


def tilt(ms, lh, w, ratio, q0):
    t = np.ones(len(ms))
    bi = np.clip(np.digitize(ms, BE) - 1, 0, len(BE) - 2)
    for i in range(len(BE) - 1):
        k = bi == i
        if k.sum() < 10 or not np.isfinite(ratio[i]):
            continue
        y = lh[k] - np.average(lh[k], weights=w[k] + 1e-12)
        mu = 10**(q0*y)
        mu /= np.average(mu, weights=w[k] + 1e-12)
        T_ = np.linspace(-12, 12, 241)
        m_ = np.array([np.average(mu, weights=(w[k] + 1e-12)*np.exp(np.clip(q*y, -30, 30))) for q in T_])
        x = np.exp(np.clip(T_[np.abs(m_ - ratio[i]).argmin()]*y, -30, 30))
        t[k] = x/np.average(x, weights=w[k] + 1e-12)
    return t


L = {}
for v, S in DR.items():
    rr = np.load(os.path.join(CACHE, "rich_%s.npz" % v))
    for nm in "BCD":
        acc = {}
        for sd in S:
            z = np.load(os.path.join(CACHE, "sim_%s%s.npz" % ("D" if nm == "D" else "", sd)))
            p, h, e, rat = z["pairs_" + nm], z["hosts_" + nm], z["e_" + nm], z["rat_" + nm]
            wt = rat[np.clip(np.digitize(h[:, 1], e) - 1, 0, len(rat) - 1)]
            r = "C" if nm == "C" else "B"
            j = np.searchsorted(h[:, 0], p[:, 0])
            near, far = np.abs(p[:, 2]) < 2000, (np.abs(p[:, 2]) > 3000) & (np.abs(p[:, 2]) < 8000)
            for rw in (0, 1):
                pw = (wt*tilt(h[:, 1], h[:, 3], wt, rr["ratio_" + r][:, 0], POW[v][r]) if rw else wt)[j]
                a = np.histogram(p[near, 1], WIDE, weights=pw[near])[0] - .4*np.histogram(p[far, 1], WIDE, weights=pw[far])[0]
                er = np.sqrt(np.histogram(p[near, 1], WIDE, weights=pw[near]**2)[0] + .16*np.histogram(p[far, 1], WIDE, weights=pw[far]**2)[0])
                q = fitbreak(a, np.hypot(er, .03*np.abs(a)) + 1e-9)[0]
                k = near & (p[:, 1] < 300) & (pw > 0)
                hid = tie(p[k, 0].astype(int))
                for pr, pp in (("own", q), ("real", tuple(PF[nm]))):
                    for ft in FEET:
                        x = fit(p[k, 2], p[k, 3], meanW(p[k, 3], ft) + .95, hid, rows(table(pp, A0[ft]), p[k, 1]), cells(p[k, 1], p[k, 3], CUT[nm]), pw=pw[k])
                        acc.setdefault((rw, pr, ft), []).append(x)
        for (rw, pr, ft), x in acc.items():
            x = np.array(x)
            L[(rw, pr, nm, ft, v)] = x.mean(0)
            if ft == "canonical":
                P("%s %s, %s, %s profile: level %.2f, slope %+.2f (spread of the slope over 3 draws %.2f)" % (v, nm, "reweighted to the real companion numbers" if rw else "halos as they are", pr, np.exp(x[:, 0].mean()), x[:, 1].mean(), x[:, 1].std()))
for rw in (0, 1):
    for pr in ("own", "real"):
        for names in ("BC", "BCD"):
            for ft in FEET:
                l = {(n, ft, v): L[(rw, pr, n, ft, v)] for n in names for v in ("n0", "n1")}
                W.judge(M, ft, ("rw " if rw else "as is ") + pr, names, lines=l)
P("slopes alone: levels free on both sides")
for rw in (0, 1):
    for names in ("BC", "BCD"):
        l = {(n, "canonical", v): L[(rw, "own", n, "canonical", v)] for n in names for v in ("n0", "n1")}
        W.judge(M, "canonical", "rw" if rw else "as is", names, lines=l, rng=(.05, 20.), lev=5.)
np.savez(os.path.join(CACHE, "yard.npz"), **{"_".join(map(str, k)): v for k, v in L.items()})
