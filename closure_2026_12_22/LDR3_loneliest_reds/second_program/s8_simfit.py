"""Step 8: the one-line fit on the simulated samples: need under the law over the held mass of the real hosts at that star mass. usage: s8_simfit.py variant nboot nskies"""
from real import *
from prof import fitbreak, WIDE
var, nb, ns = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
P = Log("s8_" + var)
S = np.load(os.path.join(CACHE, "sim_%s.npz" % var))
out = {}
iso = .7 if var == "iso7" else 1.


def load(nm):
    p, h = S["pairs_" + nm], S["hosts_" + nm]
    near = np.abs(p[:, 2]) < 2000
    far = (np.abs(p[:, 2]) > 3000) & (np.abs(p[:, 2]) < 8000)
    e, rat = S["e_" + nm], S["rat_" + nm]
    wt = lambda m: rat[np.clip(np.digitize(m, e) - 1, 0, len(rat) - 1)]
    w = wt(p[:, 3])
    a = np.histogram(p[near, 1], WIDE, weights=w[near])[0] - .4*np.histogram(p[far, 1], WIDE, weights=w[far])[0]
    er = np.sqrt(np.histogram(p[near, 1], WIDE, weights=w[near]**2)[0] + .16*np.histogram(p[far, 1], WIDE, weights=w[far]**2)[0])
    q, dq, c2 = fitbreak(a, np.hypot(er, .03*a))
    k = near & (p[:, 1] < 300)
    return p[k], h, wt, q, c2


for nm in ("B", "C"):
    p, h, wt, q, c2 = load(nm)
    P("%s %s: profile slopes %.2f / %.2f (chi2 %.1f), pairs %d" % (var, nm, q[0], q[1], c2, len(p)))
    out["prof_" + nm] = np.array(q)
    hid = tie(p[:, 0].astype(int))
    hal = h[np.searchsorted(h[:, 0], np.unique(p[:, 0])), 5].astype(int)
    hal = tie(hal)
    m, R, x = p[:, 3], p[:, 1], p[:, 2]
    c = cells(R, m, CUT[nm])
    for f in FEET:
        for pt, pp in (("break", q), ("real", tuple(PF[nm]))):
            H = meanW(m, f, iso=iso) + .95
            TT = rows(table(pp, A0[f]), R)
            r = fit(x, m, H, hid, TT, c, pw=wt(m), full=True)
            if pt == "real":
                P("   %s %s, with the real sample's profile: level %.2f, slope %+.2f" % (nm, f, np.exp(r["p"][0]), r["p"][1]))
                continue
            rng = np.random.default_rng(4)
            bt = []
            for _ in range(nb):
                u = np.bincount(rng.integers(0, hal.max() + 1, hal.max() + 1), minlength=hal.max() + 1).astype(float)[hal]
                bt.append(fit(x, m, H, hid, TT, c, pw=wt(m), mult=u, start=r["p"]))
            bt = np.array(bt) if nb else np.zeros((2, 2))
            P("%s %s %s: level at 10^11 %.3f, slope %+.3f; errors a %.3f, b %.3f; speed %.0f km/s; floor" % (var, nm, f, np.exp(r["p"][0]), r["p"][1], *bt.std(0), r["sig"]), np.round(r["f"].reshape(3, 4), 2).tolist())
            out["%s_%s" % (nm, f)] = np.r_[r["p"], bt.std(0)]
            # need / held in five bins of star mass, for the eye
            t = []
            for lo, hi in ((10.3, 10.6), (10.6, 10.9), (10.9, 11.1), (11.1, 11.3), (11.3, 11.5), (11.5, 11.8)):
                k = (m >= lo) & (m < hi)
                if k.sum() > 40:
                    y = fit(x[k], m[k], H[k], tie(hid[k]), TT[k], cells(R[k], m[k], (0., 1.)) - 4, pw=wt(m[k]), line=False, nc=8)
                    t.append("%.2f" % np.exp(y[0]))
            P("      need/held by bin:", " ".join(t))
            if ns and f == "canonical" or ns and f == "alt":           # skies as large as the real sample, drawn from the simulated hosts
                s = ready(nm, f)
                nh = s["hid"].max() + 1
                pr = np.array([wt(z) for z in m[np.unique(hid, return_index=True)[1]]])
                pr = pr/pr.sum()
                o = []
                E2 = EP[nm]**2
                for _ in range(ns):
                    u = np.bincount(rng.choice(len(pr), nh, p=pr), minlength=len(pr)).astype(float)
                    o.append(fit(x + rng.normal(size=len(x))*E2**.5, m, H, hid, TT, c, E2, mult=u, start=r["p"]))
                o = np.array(o)
                P("      %d skies of %d hosts drawn from it: level %.3f, slope %+.3f +- %.3f; errors of one sky a %.3f, b %.3f" % (ns, nh, np.exp(o[:, 0].mean()), o[:, 1].mean(), o[:, 1].std()/ns**.5, *o.std(0)))
                out["sky_%s_%s" % (nm, f)] = o
np.savez(os.path.join(CACHE, "simline_%s.npz" % var), **out)
