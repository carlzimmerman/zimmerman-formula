"""Step 5: share of close neighbours each survey measured (by angle), number profile of the companions, and the chance floor expected from windows at 3000-8000 km/s.
Of the speeds only two yes/no flags are used: inside 2000 km/s, or between 3000 and 8000 km/s."""
from sample import *
from core import RINGS, cells
from scipy.spatial import cKDTree
from scipy.optimize import minimize
_p = os.path.join(CACHE, "profile.npz"); TC = dict(np.load(_p)) if os.path.exists(_p) else {}
CUT = dict(B=(10.9, 11.2), A=(10.9, 11.2), C=(10.95, 11.2), O=(10.95, 11.2), W=(10.9, 11.2), M=(10.9, 11.2), D=(10.9, 11.2), E=(10.9, 11.2)); wide = np.r_[np.exp(np.linspace(np.log(30), np.log(300), 11)), 400, 550, 750, 1000]
def comp(sv, R, da): th = np.degrees(R/1e3/da)*3600; t, c = (TC["tn"], TC["cn"]) if sv == "strip" else (TC["tE"], TC["cE"]) if sv == "E" else (TC["td"], TC["cd"]) if sv[:4] == "desi" else (TC["ts"], TC["cs"]); return c[np.clip(np.searchsorted(t, th, "right") - 1, 0, len(c) - 1)]
FE = np.exp(np.linspace(np.log(30), np.log(300), 11))
def counts(s, edges, cut=None):
    """companions per ring with each host once: |dv|<2000 less 0.4 of 3000<|dv|<8000; host weight 1 (all hosts), completeness corrected"""
    V = np.abs(speeds(s)); near, far = V < 2000, (V > 3000) & (V < 8000); w = 1/comp(s["sv"], s["R"], s["da"]); w = w if cut is None else w*cut; wf = w*s.get("fw", 1.)
    a, b = np.histogram(s["R"][near], edges, weights=w[near])[0], np.histogram(s["R"][far], edges, weights=wf[far])[0]; e = np.sqrt(np.histogram(s["R"][near], edges, weights=w[near]**2)[0] + .16*np.histogram(s["R"][far], edges, weights=wf[far]**2)[0]); return a - .4*b, np.maximum(e, 1.), a, .4*b
def powfit(y, e, edges):
    """projected slope: counts in ring ~ int R^(1-b) dR"""
    def c2(p): m = np.exp(p[0])*(edges[1:]**(2 - p[1]) - edges[:-1]**(2 - p[1]))/(2 - p[1])*100**p[1]/1e4; return (((y - m)/e)**2).sum()
    r = minimize(c2, [np.log(y.sum()/9 + 1), 1.05], method="Nelder-Mead", options=dict(maxiter=2000, xatol=1e-4, fatol=1e-4)); b0 = r.x[1]
    H = [minimize(lambda q: c2([q[0], b0 + d]), [r.x[0]], method="Nelder-Mead").fun for d in (-.15, .15)]; return b0, .15/np.sqrt(max(np.mean(H) - r.fun, 1e-3)), r.fun
if __name__ == "__main__":
    P = Log("s5"); lim = "p90"; out = {}
    D = np.load(os.path.join(CACHE, "desi.npz")); S = np.load(os.path.join(CACHE, "sdss.npz")); te = np.array([15, 25, 35, 45, 55, 65, 80, 100, 130, 170, 220, 300.])
    # DESI: measured over all targets round lone hosts (targets fainter than the host)
    h = raw("desi")[0]; x = pick("B", limit=lim)["hosts"]; x = np.r_[x, pick("A", limit=lim)["hosts"]]; u = unit(D["ra"], D["de"]); T = cKDTree(u); L = T.query_ball_point(u[h["H"][x]], chord(300.)); n = np.array([len(a) for a in L]); i = np.repeat(x, n); j = np.concatenate([np.asarray(a, int) for a in L]); th = np.degrees(ang(u[j], u[h["H"][i]]))*3600
    a, b = np.histogram(th, te)[0], np.histogram(th[D["meas"][j]], te)[0]; c = b/a; P("DESI, measured share of targets by angle (arcsec", te.astype(int), "):", np.round(c, 3)); out["td"], out["cd"] = te, c/c[-1]
    # SDSS: unrelated galaxies (more than 3000 km/s away) by angle, over the wide mean
    g = S; us = unit(g["ra"], g["de"]); rng = np.random.default_rng(2); near = np.flatnonzero((g["z"] > .02) & (g["z"] < .16)); k = rng.choice(near, 60000, replace=False); T = cKDTree(us); L = T.query_ball_point(us[k], chord(300.)); n = np.array([len(a) for a in L]); i = np.repeat(k, n); j = np.concatenate([np.asarray(a, int) for a in L]); th = np.degrees(ang(us[j], us[i]))*3600; v = C*np.abs(g["z"][j] - g["z"][i])/(1 + g["z"][i])
    a = np.histogram(th[v > 3000], te)[0]/(te[1:]**2 - te[:-1]**2); c = a/a[-3:].mean(); P("SDSS, unrelated neighbours per area, over the wide mean:", np.round(c, 3)); out["ts"], out["cs"] = te, np.minimum(c, 1.)
    TC.update(out)
    for nm in "BCA":
        s = pick(nm, limit=lim, window=False); y, e, a, b = counts(s, FE); sl, se, c2 = powfit(y, e, FE); out["slope_" + nm] = np.array([sl, se]); P("%s: companions per ring" % nm, np.round(y, 0), "+-", np.round(e, 0), "| projected slope %.2f +- %.2f, chi2 %.1f for 8" % (sl, se, c2))
        for lo, hi in ((10.3, CUT[nm][0]), CUT[nm], (CUT[nm][1], 11.8)):
            y, e, _, _ = counts(s, FE, (s["m"] >= lo) & (s["m"] < hi)); t = powfit(y, e, FE); P("     star mass %.2f-%.2f: slope %.2f +- %.2f, %.0f companions" % (lo, hi, t[0], t[1], y.sum()))
        y, e, _, _ = counts(s, FE, 1. - (comp(s["sv"], s["R"], s["da"]) < .5)); w = pick(nm, limit=lim, window=False, rr=(30., 1000.)); y, e, a, b = counts(w, wide); P("     out to 1 Mpc, per kpc2 x R^1:", " ".join("%.2f" % q for q in y/(np.pi*(wide[1:]**2 - wide[:-1]**2))*np.sqrt(wide[1:]*wide[:-1])*1e3/len(w["hosts"])))
        # floor share expected in the 12 cells, hosts once is close to plain counts here
        V = np.abs(speeds(s)); near, far = V < 2000, (V > 3000) & (V < 8000); c = cells(s["R"], s["m"], CUT[nm]); f = .4*np.bincount(c[far], minlength=12)/np.maximum(np.bincount(c[near], minlength=12), 1); out["floor_" + nm] = np.clip(f, .01, .95); P("     floor share by ring (columns) and star mass (rows):", np.round(f.reshape(3, 4), 2).tolist(), "pairs", np.bincount(c[near], minlength=12).reshape(3, 4).tolist())
    for nm in "BCA": out["cut_" + nm] = np.array(CUT[nm])
    np.savez(os.path.join(CACHE, "profile.npz"), **TC)
