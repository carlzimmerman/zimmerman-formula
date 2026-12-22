"""Step 4: W, the weighed stars, and C, the companions' stars, per bin at the hosts' own mix. No companion speed is read (floor of C from windows at -6000 and +6000 km/s)."""
from b_fit import *
from astropy.io import fits
def manga(table=4, qual=1, lmkey="lm"):
    m = np.load(os.path.join(CACHE, "b1_manga.npz"))
    with fits.open(F_JAM) as h:
        g, t = h[1].data, h[table].data; q = {k: np.array(g[k]).astype(float) for k in ("DA", "Sigma_Re", "Qual")}; Mt, r = np.array(t["log_Mt_rhalf"], float), np.array(t["rhalf_arcsec"], float)
    r = np.radians(r / 3600.) * q["DA"] * 1e3; lm = m[lmkey]
    ok = m["ok"] & m["red"] & (q["Qual"] >= qual) & np.isfinite(Mt) & (Mt > 8) & (r > 0) & np.isfinite(lm) & (q["Sigma_Re"] > 20); ok &= (lm > 10.2) & (lm < 11.9)
    i = np.flatnonzero(ok); i = i[np.argsort(-q["Qual"][i], kind="stable")]; _, u = np.unique(m["idx"][i], return_index=True); i = np.sort(i[u])
    return dict(Mt=10 ** Mt[i], r=r[i], S=np.log10(q["Sigma_Re"][i]), lm=lm[i], v=m["wv"][i], wm=m["wm"][i], lms=m["lm"][i], z=m["z"][i], f0=m["f0"][i])
def lnw(m, a0):
    """twice the baryons inside the half-light sphere, by the law, over the star mass"""
    g = GN * m["Mt"] * MSUN / (m["r"] * KPC) ** 2; return np.log(2 * m["Mt"] * g / (g + a0) / 10 ** m["lm"])
def clipfit(A, y, w=None, k=4.):
    g = np.ones(len(y), bool)
    for _ in range(15):
        B = np.linalg.lstsq(A[g], y[g], rcond=None)[0]; e = y - A @ B; s = 1.4826 * np.median(np.abs(e[g] - np.median(e[g]))); n = np.abs(e) < k * s
        if (n == g).all(): break
        g = n
    return B, e[g].std(), g
def des(S, lm): s, m = S - 2.3, lm - 11.; return np.c_[np.ones(len(s)), s, m, s * s, s * m, m * m]
def cal(m): k = np.isfinite(m["v"]) & (m["v"] > 40); A = np.c_[np.ones(k.sum()), np.log10(m["v"][k]) - 2.3, m["lm"][k] - 11.]; return clipfit(A, m["S"][k])
def Wbins(m, a0, hosts, rng=None):
    """W per bin. hosts: list of (log v, lm) arrays. sqrt average (speeds go as mass^1/4, squares as mass^1/2) with the scatter term"""
    n = len(m["lm"]); i = np.arange(n) if rng is None else rng.integers(0, n, n); mm = {k: v[i] for k, v in m.items()}; Bs, ss, _ = cal(mm); B, s, _ = clipfit(des(mm["S"], mm["lm"]), lnw(mm, a0)); o = []
    for lv, lm in hosts:
        if rng is not None: j = rng.integers(0, len(lm), len(lm)); lv, lm = lv[j], lm[j]
        S = np.c_[np.ones(len(lm)), lv - 2.3, lm - 11.] @ Bs; o.append(np.mean(np.exp(.5 * (des(S, lm) @ B))) ** 2 * np.exp(s * s / 4))
    return np.array(o), dict(cal=Bs, scal=ss, fit=B, s=s)
def scalecorr(m, d, bins, key="lm"):
    """dex: median (star mass less Wisconsin's) of MaNGA galaxies less that of the hosts, per bin"""
    o = []
    for b in range(NB):
        k = (m["lm"] >= EDGES[b]) & (m["lm"] < EDGES[b + 1]) & np.isfinite(m["wm"]); h = np.unique(bins[b]["h"]); o.append((np.median((m["lm"] - m["wm"])[k]) - np.median(d[key][h] - d["wm"][h]), k.sum()))
    return np.array(o)
def companions(d, bins, rmax=150., cond=True, lone="lone"):
    """stars of companions inside rmax over the host's, floor off; mean over hosts with a pair (cond) or over all the bin's lone hosts; with bootstrap error"""
    i = d["PI"]; fa = (d["plm"] < d["lm"][i] - .5) if lone == "lone_m" else (d["pap"] >= d["ap"][i] + 1); k = np.flatnonzero(fa & (d["PR"] < rmax) & np.isfinite(d["plm"])); x = 10 ** (d["plm"][k] - d["lm"][i[k]]); v = d["PD"][k]; w = (np.abs(v) < 2000) * 1. - .5 * (np.abs(v - 6000) < 2000) - .5 * (np.abs(v + 6000) < 2000); tot = np.bincount(i[k], w * np.minimum(x, 1.), len(d["lm"])); rng = np.random.default_rng(3); o = []
    for b in range(NB): h = np.unique(bins[b]["h"]) if cond else bins[b]["hosts"]; t = tot[h]; o.append((t.mean(), t.std() / len(t) ** .5))
    return np.array(o)
if __name__ == "__main__":
    out = []
    def P(s): print(s, flush=True); out.append(s)
    d = dict(np.load(os.path.join(CACHE, "b1.npz"))); bins = sample(d); m = manga(); hosts = [(np.log10(d["wv"][np.unique(b["h"])]), d["lm"][np.unique(b["h"])]) for b in bins]; hall = [(np.log10(d["wv"][b["hosts"]]), d["lm"][b["hosts"]]) for b in bins]; j = lambda x, f="{:.2f}": " ".join(f.format(y) for y in x)
    P(f"red MaNGA galaxies to weigh {len(m['lm'])}, with a central speed {np.isfinite(m['v']).sum()}; per bin " + " ".join(str(((m['lm'] >= a) & (m['lm'] < b)).sum()) for a, b in zip(EDGES[:-1], EDGES[1:])))
    for f in FEET:       # known answer: stars of known mass with the law's own pull
        Mt = 10 ** 11.2; r = 6.; b = GN * Mt / 2 * MSUN / (r * KPC) ** 2; g = b / 2 + np.sqrt(b * b / 4 + A0[f] * b); t = dict(Mt=np.array([g * (r * KPC) ** 2 / GN / MSUN]), r=np.array([r]), lm=np.array([11.2])); P(f"known answer {f}: W of a planted galaxy {np.exp(lnw(t, A0[f]))[0]:.4f}")
    sc = scalecorr(m, d, bins); P("scale, MaNGA less hosts (dex): " + j(sc[:, 0], "{:+.3f}")); P("mean log star mass and median central speed of the hosts: " + j([x[1].mean() for x in hosts], "{:.3f}") + " | " + j([10 ** np.median(x[0]) for x in hosts], "{:.0f}"))
    res = dict(sc=sc)
    for f in FEET:
        W, q = Wbins(m, A0[f], hosts); rng = np.random.default_rng(11); D = np.array([Wbins(m, A0[f], hosts, rng)[0] for _ in range(500)]); c = 10 ** sc[:, 0]; res[f] = W * c; res[f + "_d"] = D * c
        if f == "canonical": P(f"log Sigma_Re = {q['cal'][0]:.3f} {q['cal'][1]:+.3f} (log v-2.3) {q['cal'][2]:+.3f} (lm-11), scatter {q['scal']:.3f}; scatter of ln W {q['s']:.2f}")
        P(f"{f}: ln W coefficients (1, s, m, ss, sm, mm) " + j(q["fit"], "{:+.3f}")); P(f"{f}: W without scale step " + j(W) + " +- " + j(D.std(0), "{:.3f}") + " | W " + j(W * c) + " | all lone hosts " + j(Wbins(m, A0[f], hall)[0] * c))
        y = lnw(m, A0[f]); P(f"{f}: MaNGA's own red galaxies in the bin, no central speed used (sqrt mean): " + j([np.mean(np.exp(.5 * y[(m['lm'] >= a) & (m['lm'] < b)])) ** 2 for a, b in zip(EDGES[:-1], EDGES[1:])]))
    for t in (2, 5): P(f"JAM table {t}, canonical W: " + j(Wbins(manga(t), A0["canonical"], hosts)[0] * c))
    for t, x in (("hosts with a pair", True), ("all lone hosts", False)): C = companions(d, bins, cond=x); P(f"C, {t}: " + j(C[:, 0], "{:.3f}") + " +- " + j(C[:, 1], "{:.3f}")); res["C" if x else "Call"] = C
    res["lmh"] = np.array([x[1].mean() for x in hosts]); np.savez(os.path.join(CACHE, "b5.npz"), **res); open(os.path.join(CACHE, "b5_weigh.txt"), "w").write("\n".join(out) + "\n")
