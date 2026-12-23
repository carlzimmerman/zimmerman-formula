"""Step 13: companions per lonely host against star mass, real against simulated, same rule, same cut on both sides, chance floor taken off;
then the simulated line again with its halos reweighted, at fixed star mass, until the companion numbers are the real ones. usage: s13_richness.py variant (n0 | n1)
Companions counted: heavier than the 90 per cent limit of the survey at the host's redshift (complete on both sides), more than 1 dex lighter than the host, 30 to 300 kpc, 2000 km/s less 0.4 of 3000 to 8000 km/s.
Every lone host counts, also those with none."""
from real import *
from prof import fitbreak, WIDE
var = sys.argv[1]
P = Log("s13_" + var)
qd = np.load(os.path.join(CACHE, "depth.npz"))
BE = np.array([10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8])
out = {}


def lim90(z, sv):
    return np.interp(z, qd["zc"], qd[sv][:, 1] + (.08 if sv == "sdss" else 0))


def weight(V):
    a = np.abs(V)
    return (a < 2000)*1. - .4*((a > 3000) & (a < 8000))


def real_counts(nm):
    s = pick(nm, limit="p90", window=False)
    sv = "sdss" if nm == "C" else "desi"
    k = s["mj"] > lim90(s["z"], sv)
    h = raw(sv)[0]
    n = np.bincount(s["h"][k], weight(speeds(s)[k]), minlength=len(h["z"]))[s["hosts"]]
    return h["lm"][s["hosts"]], h["z"][s["hosts"]], n


def sim_counts(nm):
    S = np.load(os.path.join(CACHE, "sim_%s.npz" % var))
    p, h = S["pairs_" + nm], S["hosts_" + nm]
    sv = "sdss" if nm == "C" else "desi"
    j = np.searchsorted(h[:, 0], p[:, 0])
    k = (p[:, 1] < 300) & (p[:, 4] > lim90(p[:, 5], sv)) & (p[:, 4] < p[:, 3] - 1)
    n = np.bincount(j[k], weight(p[k, 2]), minlength=len(h))
    return S, p, h, j, n


def table_(m, n, w=None):
    o = []
    for a, b in zip(BE[:-1], BE[1:]):
        k = (m >= a) & (m < b)
        if k.sum() < 8:
            o.append((np.nan, np.nan))
            continue
        ww = np.ones(k.sum()) if w is None else w[k]
        mu = np.average(n[k], weights=ww)
        o.append((mu, np.sqrt(np.sum(ww**2*(n[k] - mu)**2))/ww.sum()))
    return np.array(o)


MED = 0
for nm in ("B", "A", "C"):
    mr, zr, nr = real_counts(nm)
    if nm == "A":                       # simulated B hosts, given A's redshifts by weight
        pass
    S, p, h, j, ns = sim_counts("C" if nm == "C" else "B")
    ms, zs, lh = h[:, 1], h[:, 2], h[:, 3]
    # same mixture of redshift and star mass: weight simulated hosts to the real numbers in cells of 0.1 dex x 0.02 in z
    cm = lambda m, z: (np.clip(((m - 10.3)/.1).astype(int), 0, 14))*10 + np.clip((z/.02).astype(int), 0, 9)
    wr, ws = np.bincount(cm(mr, zr), minlength=150), np.bincount(cm(ms, zs), minlength=150)
    w = (wr/np.maximum(ws, 1))[cm(ms, zs)]
    tr, ts = table_(mr, nr), table_(ms, ns, w)
    ratio = tr[:, 0]/ts[:, 0]
    er = ratio*np.hypot(tr[:, 1]/tr[:, 0], ts[:, 1]/ts[:, 0])
    P("%s, simulated %s: companions per lone host by star mass (10.3 10.6 10.9 11.1 11.3 11.5 to 11.8)" % (nm, var))
    P("    real      ", "  ".join("%.3f +- %.3f" % tuple(x) for x in tr), " hosts", np.histogram(mr, BE)[0].tolist())
    P("    simulated ", "  ".join("%.3f +- %.3f" % tuple(x) for x in ts))
    P("    real/sim  ", "  ".join("%.2f +- %.2f" % x for x in zip(ratio, er)))
    ok = np.isfinite(ratio) & (ratio > 0) & np.isfinite(er)
    x = (BE[1:] + BE[:-1])/2 - 11
    c = np.polyfit(x[ok], np.log(ratio[ok]), 1, w=(ratio/er)[ok])
    P("    ln(real/sim) = %+.2f %+.2f (m-11)" % (c[1], c[0]))
    out["ratio_" + nm] = np.c_[ratio, er]
    if nm == "A":
        continue
    # reweighting: at each star mass, weights exp(t (log Mh - mean)) with t so that the mean number is the real one
    # mean companion number against halo mass at fixed star mass: a power of the halo mass, one power for all, fitted on the simulated hosts
    bi = np.clip(np.digitize(ms, BE) - 1, 0, len(BE) - 2)
    ym = lh - (np.bincount(bi, w*lh, len(BE) - 1)/np.maximum(np.bincount(bi, w, len(BE) - 1), 1e-9))[bi]
    be = np.arange(0, 2.01, .05)
    c2 = []
    for q in be:
        f = 10**(q*ym)
        A_ = np.bincount(bi, w*f*ns, len(BE) - 1)/np.maximum(np.bincount(bi, w*f*f, len(BE) - 1), 1e-9)
        c2.append(np.sum(w*(ns - A_[bi]*f)**2))
    q0 = be[int(np.argmin(c2))]
    P("  %s: at fixed star mass the number of companions goes as halo mass to the power %.2f" % (nm, q0))
    for how in ("bins as they are", "smooth line"):
        t = np.zeros(len(h))
        txt = []
        for i in range(len(BE) - 1):
            k = bi == i
            if k.sum() < 10 or not ok[i]:
                continue
            goal = ratio[i] if how[0] == "b" else np.exp(np.polyval(c, x[i]))
            y = ym[k]
            mu = 10**(q0*y)
            mu /= np.average(mu, weights=w[k])
            T_ = np.linspace(-12, 12, 481)
            m_ = np.array([np.average(mu, weights=w[k]*np.exp(np.clip(q*y, -30, 30))) for q in T_])
            n_ = np.abs(m_ - goal).argmin()
            t[k] = np.exp(np.clip(T_[n_]*y, -30, 30))
            t[k] /= np.average(t[k], weights=w[k])
            txt.append("%.1f: halo mass %+.2f dex, number x %.2f for %.2f" % (BE[i], np.average(lh[k], weights=w[k]*t[k]) - np.average(lh[k], weights=w[k]), m_[n_], goal))
        P("  %s, %s:" % (nm, how), "; ".join(txt))
        e, rat = S["e_" + nm], S["rat_" + nm]
        pw = rat[np.clip(np.digitize(p[:, 3], e) - 1, 0, len(rat) - 1)]*t[j]
        near = np.abs(p[:, 2]) < 2000
        far = (np.abs(p[:, 2]) > 3000) & (np.abs(p[:, 2]) < 8000)
        a_ = np.histogram(p[near, 1], WIDE, weights=pw[near])[0] - .4*np.histogram(p[far, 1], WIDE, weights=pw[far])[0]
        er_ = np.sqrt(np.histogram(p[near, 1], WIDE, weights=pw[near]**2)[0] + .16*np.histogram(p[far, 1], WIDE, weights=pw[far]**2)[0])
        q = fitbreak(a_, np.hypot(er_, .03*np.abs(a_)) + 1e-9)[0]
        k = near & (p[:, 1] < 300) & (pw > 0)
        hid = tie(p[k, 0].astype(int))
        hal = tie(h[np.searchsorted(h[:, 0], np.unique(p[k, 0])), 5].astype(int))
        for ft in FEET:
            a = (p[k, 2], p[k, 3], meanW(p[k, 3], ft) + .95, hid, rows(table(q, A0[ft]), p[k, 1]), cells(p[k, 1], p[k, 3], CUT[nm]))
            r = fit(*a, pw=pw[k])
            rng = np.random.default_rng(8)
            bt = np.std([fit(*a, pw=pw[k], mult=np.bincount(rng.integers(0, hal.max() + 1, hal.max() + 1), minlength=hal.max() + 1).astype(float)[hal], start=r) for _ in range(25)], 0)
            P("     %s %s: simulated line after reweighting: level %.2f, slope %+.2f +- %.2f" % (nm, ft, np.exp(r[0]), r[1], bt[1]))
            out["line_%s_%s_%s" % (nm, ft, how[0])] = r
np.savez(os.path.join(CACHE, "rich_%s.npz" % var), **out)
