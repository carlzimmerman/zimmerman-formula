"""Step 4: the held mass. W = twice the baryons inside the half-light sphere (law, JAM table 4) over the star mass on DESI's scale; surface in log Sigma_Re and star mass.
Sigma_Re of a host from its SDSS speed. Hosts without a speed: mean over A's loneliest hosts of the same mass. No companion speeds."""
from sample import *
from astropy.io import fits
from scipy.spatial import cKDTree
P = Log("s4"); S = np.load(os.path.join(CACHE, "sdss.npz")); D = np.load(os.path.join(CACHE, "desi.npz"))
with fits.open(F_JAM) as h:
    g = h[1].data; q = {k: np.array(g[k]).astype(float) for k in ("obj_ra", "obj_dec", "z", "DA", "Sigma_Re", "Qual")}; tab = {t: (np.array(h[t].data["log_Mt_rhalf"], float), np.array(h[t].data["rhalf_arcsec"], float)) for t in (2, 4, 5)}; names = {t: h[t].name for t in tab}
P("JAM tables", names)
ok = np.isfinite(q["obj_ra"]) & (q["Qual"] >= 1); um = unit(np.where(ok, q["obj_ra"], 0), np.where(ok, q["obj_dec"], 0))
def match(C_, sel): i = np.flatnonzero(sel); d, j = cKDTree(unit(C_["ra"][i], C_["de"][i])).query(um); j = i[j]; return np.where(ok & (d < chord(2.5)) & (np.abs(C_["z"][j] - q["z"]) < .002), j, -1)
def once(j, good):                                  # one row per galaxy, the best quality
    o = np.flatnonzero(good & (j >= 0)); o = o[np.argsort(-q["Qual"][o], kind="stable")]; return np.sort(o[np.unique(j[o], return_index=True)[1]])
def des(s, m): return np.stack([np.ones_like(s), s, m, s*s, s*m, m*m], -1)
def lnW(t, a0, lm): Mt, r = tab[t]; r = np.radians(r/3600)*q["DA"]*1e3; gt = G*10**Mt*MSUN/(r*KPC)**2; return np.log(2*10**(Mt - lm)*gt/(a0 + gt))
js, jd = match(S, S["mw"] > 8), match(D, D["meas"]); out = {}
sR = q["Sigma_Re"]
for tag, cat, j, t in (("main", S, js, 4), ("t2", S, js, 2), ("t5", S, js, 5), ("desi", D, jd, 4)):
    lm = np.where(j >= 0, cat["lm"][j], np.nan); good = (j >= 0) & cat["red"][j] & (lm > 10.2) & (lm < 11.9) & (sR > 50) & (sR < 450) & (tab[t][0] > 8) & (tab[t][1] > 0); k = once(j, good); s, m = np.log10(sR[k]) - 2.3, lm[k] - 11
    if tag == "main":
        v, ve = cat["vd"][j[k]], cat["vde"][j[k]]; c = (v > 60) & (v < 450) & (ve/v < .15); A = np.c_[np.ones(c.sum()), np.log10(v[c]) - 2.3]; B, sd, gg = clipline(A, s[c]); out["sig"] = B; P("log Sigma_Re - 2.3 = %.4f + %.3f (log Vdisp - 2.3), scatter %.3f dex, n %d" % (*B, sd, gg.sum()))
    for f in FEET:
        y = lnW(t, A0[f], lm)[k]; B, sd, gg = clipline(des(s, m), y); A_, y_ = des(s, m)[gg], y[gg]; rng = np.random.default_rng(3); bt = []
        for _ in range(300): i = rng.integers(0, len(y_), len(y_)); bt.append(np.linalg.lstsq(A_[i], y_[i], rcond=None)[0])
        out[tag + "_" + f] = np.array(B); out[tag + "_" + f + "_b"] = np.array(bt); k2 = (m > -.1) & (m < .3); P("%s %s: %d red galaxies, scatter ln W %.2f, median W at 10.9-11.3 %.2f (KND1: 2.05 / 1.96)" % (tag, f, gg.sum(), sd, np.exp(np.median(y[k2]))))
def W(vd, m, foot, tag="main", draw=None):
    s = out["sig"][0] + out["sig"][1]*(np.log10(vd) - 2.3); B = out[tag + "_" + foot] if draw is None else out[tag + "_" + foot + "_b"][draw]; return np.exp(des(s, m - 11) @ B)
# mean weight against star mass, for hosts without a speed: sample A at the same loneliness, square-root mean (speeds go as mass to the quarter)
h = raw("desi")[0]
for nm in ("A",):
    for iso in (1.0, .7):
        x = pick("A", iso=iso, limit="p90")["hosts"]
        for tag in ("main", "t2", "t5", "desi"):
            for f in FEET:
                w = W(h["vd"][x], h["lm"][x], f, tag); mm = h["lm"][x] - 11; c = np.polyfit(mm, np.sqrt(w), 2); out["mean%.1f_%s_%s" % (iso, tag, f)] = c
                if tag == "main" or f == "canonical": P("mean W of A's loneliest (%.1f dex) %s %s at 10.45 10.75 11.0 11.2 11.4 11.65: " % (iso, tag, f), " ".join("%.2f" % np.polyval(c, y - 11)**2 for y in (10.45, 10.75, 11., 11.2, 11.4, 11.65)), "| medians of the speed", " ".join("%.0f" % np.median(h["vd"][x][np.abs(h["lm"][x] - y) < .1]) for y in (10.45, 10.75, 11., 11.2, 11.4, 11.65)))
np.savez(os.path.join(CACHE, "weigh.npz"), **out)
