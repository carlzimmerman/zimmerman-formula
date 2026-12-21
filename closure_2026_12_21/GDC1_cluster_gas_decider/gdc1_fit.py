#!/usr/bin/env python3
"""GDC1 fits (FROZEN_CRITERIA.md, commit b832a2fdfc): one free gas factor per cluster, RAW13b's likelihood and APEC folding read only.
    python3 -I gdc1_fit.py ka k/n      RAW13b's own 326 clusters, per-cluster likelihood rows (check KA, item 5)
    python3 -I gdc1_fit.py PX          samples P and X with every sweep, plant KP, MUTATE
    python3 -I gdc1_fit.py E | H       eFEDS overlap | HSC lensing clusters
Writes tmp/fit_*.json / npz here.  kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import glob, importlib.util, json, math, os, sys, warnings
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
os.environ["RAW13B_EMIS"] = "apec"; warnings.filterwarnings("ignore"); sys.dont_write_bytecode = True
import numpy as np
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); R13B = os.path.join(REPO, "closure_2026_12_09", "RAW13b_g13a_slope_and_emissivity")
s_ = importlib.util.spec_from_file_location("raw13b_fit_ro", os.path.join(R13B, "raw13b_fit.py")); F = importlib.util.module_from_spec(s_); s_.loader.exec_module(F)
S0, S1 = 2.7774425603108597, 2.825; F.SG = np.array([S0, S1]); LG = F.LG; TMP = os.path.join(HERE, "tmp"); COS = F.COS
def rows70(r):
    """published M_gas and R500 moved to the raw route's distances (h 0.70, Om 0.30): R ~ D, M_gas ~ D^2.5"""
    q = COS.angular_diameter_distance(r["z"]).value / FlatLambdaCDM(H0=100 * r["h"], Om0=r["Om"]).angular_diameter_distance(r["z"]).value
    return r["Mgas"] * q ** 2.5, r["R500"] * q
def like(P, Mg, R5, kT=4.0, mask=1.0, NH=3e20, arfn=1.0, ab=0.3, rin=None, plant=None, rng=None):
    """log likelihood rows L[slope, lg f] of one cluster, RAW13b's prep_items for a given gas mass and radius; None without background exposure"""
    p = dict(P); p["Mgas500"], p["R500"] = Mg, R5; p["X_sel"] = p[f"X_m{mask}"]; C = np.array(p[f"C_m{mask}"], float)
    K = F.model_K(p, kT, NH=NH, arfn=arfn, ab=ab)
    if plant is not None: C = C + rng.poisson(F.model_K(p, 4.0)[0] * plant)
    idx, nb = F.annuli(p, F.EDGES, (4.0, 6.0), rin if rin is not None else F.EDGES[0]); Cb, Xb, Kb = F.bins(C, idx, nb), F.bins(np.asarray(p["X_sel"]), idx, nb), F.bins(K, idx, nb)
    if Xb[-1] <= 0 or Cb.sum() <= 0: return None
    g = Xb > 0; g[-1] = True; return F.ll_table(Cb[g], Xb[g], Kb[..., g])[0], float(Cb[:-1].sum()), float((Cb[:-1] - Cb[-1] / Xb[-1] * Xb[:-1]).sum())
def est(l):
    """best lg f and half width at Delta lnL = 0.5"""
    j = int(np.argmax(l)); ok = LG[l >= l[j] - 0.5]; return float(LG[j]), float(max(0.5 * (ok.max() - ok.min()), 0.002)), bool(j in (0, len(LG) - 1))
def load(s): return {os.path.basename(f)[3:-4]: dict(np.load(f)) for f in sorted(glob.glob(os.path.join(TMP, "prof", f"{s}__*.npz")))}
def key(t): return t["name"].replace(" ", "_").replace("/", "_")
SWEEP = {"central": {}, "kT 2": dict(kT=2.0), "kT 8": dict(kT=8.0), "abund 0.5": dict(ab=0.5), "NH 1e20": dict(NH=1e20), "NH 8e20": dict(NH=8e20), "ARF x0.9": dict(arfn=0.9), "ARF x1.1": dict(arfn=1.1),
         "mask 0": dict(mask=0.0), "mask 1.5": dict(mask=1.5), "rin 0.10": dict(rin=0.10), "rin 0.40": dict(rin=0.40)}
def catalogue():
    d = fits.getdata(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"), 1)
    return {str(n).strip(): dict(Mg=float(m) * 1e11, R5=float(r) / 1e3, cts=float(c), z=float(z)) for n, m, r, c, z in zip(d["NAME"], d["MGAS500"], d["R500"], d["CTS500"], d["BEST_Z"])}
def fit_targets(T, PR, sweeps):
    out = {}
    for t in T:
        k = key(t)
        if k not in PR: continue
        o = dict(set=t["set"], z=t["z"], erass=t["erass"], margin=t["margin"], tabs=[r["cat"] for r in t["rows"]], sweep={})
        for lab, kw in sweeps.items():
            D = []
            for r in t["rows"]:
                a = like(PR[k], *rows70(r), **kw)
                if a is None: continue
                d, e, edge = est(a[0][0]); D.append((d, e, edge)); o["counts"], o["net"] = a[1], a[2]
            if D: o["sweep"][lab] = dict(d=float(np.mean([x[0] for x in D])), e=float(np.mean([x[1] for x in D])), spread=float(np.std([x[0] for x in D])), edge=any(x[2] for x in D), per=[x[0] for x in D])
        c = CAT.get(t["erass"])
        if c and c["Mg"] > 0:
            a = like(PR[k], c["Mg"], c["R5"]); d, e, edge = est(a[0][0]) if a else (float("nan"), float("nan"), True); o["cat"] = dict(d=d, e=e, edge=edge, cts=c["cts"])
        out[t["name"]] = o
    return out
if __name__ == "__main__":
    st = sys.argv[1]; T = json.load(open(os.path.join(HERE, "gdc1_targets.json"))); CAT = catalogue()
    if st == "ka":
        k, n = map(int, sys.argv[2].split("/")); fl = sorted(f for f in glob.glob(os.path.join(R13B, "tmp", "prof", "*.npz")) if not os.path.basename(f).startswith(("RAND_", "XCOP_")))[k::n]; N, L, Mg, net = [], [], [], []
        for f in fl:
            p = dict(np.load(f)); a = like(p, float(p["Mgas500"]), float(p["R500"]))
            if a is None: continue
            N.append(str(p["name"])); L.append(a[0]); Mg.append(float(p["Mgas500"])); net.append(a[2])
        np.savez(os.path.join(TMP, f"fit_ka_{k}.npz"), name=np.array(N), L=np.array(L), Mg=np.array(Mg), net=np.array(net)); print("ka", k, len(N))
    elif st == "PX":
        PR = {**load("P"), **load("X")}; TT = [t for t in T if t["set"] in "PX"]; O = dict(fit=fit_targets(TT, PR, SWEEP))
        rng = np.random.default_rng(7); PP = [t for t in TT if t["set"] == "P" and key(t) in PR and "central" in O["fit"].get(t["name"], {}).get("sweep", {})]; pm = rng.permutation(len(PP)); M = {}
        for t, j in zip(PP, pm): a = like(PR[key(t)], *rows70(PP[j]["rows"][0])); M[t["name"]] = est(a[0][0])[:2]
        O["mutate"] = M; RN = sorted(glob.glob(os.path.join(R13B, "tmp", "prof", "RAND_*.npz")))[::12][:24]; r2 = np.random.default_rng(23); KP = []
        for f in RN:
            if len(KP) == 20: break
            t = PP[int(r2.integers(len(PP)))]; a = like(dict(np.load(f)), *rows70(t["rows"][0]), plant=10 ** 0.2, rng=r2)
            if a is not None: KP.append(est(a[0][0])[:2])
        O["plant"] = KP; X5 = {}
        for n in ("A3158", "A3266", "A644", "ZW1215", "A1644"):   # item 2: the grader's shape with X-COP's own M_gas(<R500)
            f = os.path.join(R13B, "tmp", "prof", f"XCOP_{n}.npz")
            if not os.path.exists(f): continue
            with fits.open(os.path.join(REPO, "real_research", "data", "xcop", n, f"{n}_fgas_profile.fits")) as h: g = h[1].data; x, m = np.array(g["RADIUS"], float), np.array(g["MGAS"], float)
            p = dict(np.load(f)); ok = np.isfinite(m) & (x > 0); m5 = float(np.exp(np.interp(0.0, np.log(x[ok]), np.log(m[ok])))); kT = F.xcop_T(n, float(p["z"]), float(p["R500"])); a, b = like(p, m5, float(p["R500"])), like(p, m5, float(p["R500"]), kT=kT)
            X5[n] = None if a is None else dict(shape_4keV=est(a[0][0])[:2], shape_ownT=est(b[0][0])[:2], kT=kT)
        O["xcop_shape"] = X5; O["xcop_own_profile"] = {k: v["d"] for k, v in F.xcop_d(F.load(os.path.join(R13B, "tmp", "prof")) if False else {f"XCOP_{n}": dict(np.load(os.path.join(R13B, "tmp", "prof", f"XCOP_{n}.npz"))) for n in X5})[0].items()}
        json.dump(O, open(os.path.join(TMP, "fit_PX.json"), "w"), indent=1); print("PX", len(O["fit"]))
    else:
        PR = load(st); TT = [t for t in T if t["set"] == st]; O = dict(fit=fit_targets(TT, PR, {"central": {}})); L = {}
        for t in TT:
            if st == "H" and key(t) in PR:
                a = like(PR[key(t)], t["rows"][0]["Mgas"], t["rows"][0]["R500"])
                if a is not None: L.setdefault(str(t["terc"]), []).append(a[0])
        if L: O["stack"] = {k: dict(n=len(v), d_s2777=est(np.sum(v, 0)[0]), d_s2825=est(np.sum(v, 0)[1])) for k, v in L.items()}; O["stack"]["all"] = dict(n=sum(map(len, L.values())), d_s2777=est(np.sum([x for v in L.values() for x in v], 0)[0]), d_s2825=est(np.sum([x for v in L.values() for x in v], 0)[1]))
        json.dump(O, open(os.path.join(TMP, f"fit_{st}.json"), "w"), indent=1); print(st, len(O["fit"]))
