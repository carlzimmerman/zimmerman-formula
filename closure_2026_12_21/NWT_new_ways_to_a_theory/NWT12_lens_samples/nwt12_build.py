#!/usr/bin/env python3
"""NWT12 step 1 (CANDIDATES.md, committed alone first): inputs and model tables, cached. No grade is made here.
  nice -n 10 python3 -I -B nwt12_build.py pop | models | aug
pop: sample S's 1-Mpc and 2-Mpc veto populations (LIP1's own selection code). models: ESD tables of form B (both footings)
and LCDM's line L3 (LIP2's functions) on a fine radius grid, host tables, sample K's components. aug: GPC1's C-AUG matrix.
Harnesses are executed read-only from their own source. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing."""
import contextlib, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)
LIP1 = os.path.join(REPO, "closure_2026_12_16", "LIP1_li_isolated_profile_test", "lip1.py")
LIP2 = os.path.join(REPO, "closure_2026_12_20", "LIP2_li_isolated_profile_lcdm", "lip2.py")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
GPC = os.path.join(REPO, "closure_2026_12_10", "GPC1_g11a_pair_c", "gpc1.py")
T0 = time.time()
def P(s): print(f"[{time.time() - T0:5.0f} s] {s}", flush=True)
def quiet(code, name, ns):
    a = sys.argv; sys.argv = [name]
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(code, name, "exec"), ns)
    sys.argv = a

def pop():
    src = open(LIP1).read(); a = src.index("d = fits.open(GRP"); b = src.index("lmG = np.log10(10 ** lm[I]")
    seg = src[a:b]; assert seg.count("np.sin(1.0 / DAl[sl] / 2)") == 1
    from astropy.io import fits
    from scipy.spatial import cKDTree
    GRP = os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"); out = {}
    for R in (1.0, 2.0):
        ns = dict(np=np, fits=fits, cKDTree=cKDTree, GRP=GRP, P=lambda s="": None, T0=T0, time=time)
        quiet(seg.replace("np.sin(1.0 / DAl[sl] / 2)", f"np.sin({R} / DAl[sl] / 2)"), LIP1, ns); I = ns["I"]; t = f"r{int(R)}"
        out[t + "_lm"] = ns["lm"][I].astype("f4"); out[t + "_z"] = ns["z"][I].astype("f4"); out[t + "_q"] = ns["qu"][I]; out[t + "_dA"] = ns["dA"](ns["z"][I]).astype("f4")
        P(f"{R:.0f}-Mpc veto: {len(I):,} lenses, median log M* {np.median(ns['lm'][I]):.3f}, mean z {ns['z'][I].mean():.4f}, quiescent {ns['qu'][I].mean():.3f}")
    np.savez_compressed(os.path.join(CACHE, "pop.npz"), **out)

def harness():
    src = open(ISO).read(); G = {"__file__": ISO, "__name__": "iso1_lib"}
    a = sys.argv; sys.argv = [ISO, "main"]
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src[:src.index("# ---------------- reproduction with the old inputs (main mode only)")], ISO, "exec"), G)
        NS = G["build"](os.path.join(ISOD, "iso1_nb_iso.npz"), np.ones(181477, bool))
    sys.argv = a; assert NS["KA_OK"]; return NS

def models():
    NS = harness(); P("ISO1 harness built (W10 lenses, W10 neighbour recount)"); RO = NS["RO"]; RN = NS["RN"]; out = dict(RO=RO, RN=RN, RR=NS["RR"], COV=NS["COV"], dvec=NS["dvec"])
    LG = np.round(np.arange(7.80, 12.801, 0.01), 2); LGH = np.round(np.arange(7.8, 12.81, 0.1), 1); out.update(LG=LG, LGH=LGH)
    def host_of(M3, lg):                                    # lip1.py's host_esd / lip2.py's host_esd_L, on the RN grid
        Rh = min(3.0, math.sqrt(NS["G"] * 10 ** lg * NS["MS"] / 1e-15) / NS["MPC"]); s = 0.68 * Rh; c = NS["cyl_on"](M3, NS["PG"])
        return NS["esd_from_M2"](c[0] * (RN > s) + NS["frac"](RN[:, None], s, NS["PM"][None, :]) @ np.diff(c), RN)
    for f in NS["FOOTS"]:
        out[f"B_{f}"] = np.array([NS["esd_from_M2"](NS["cyl_from_M3"](NS["M3_formB"](f, 10 ** l, 0.3, 3, "R6cX"))) for l in LG])
        out[f"BH_{f}"] = np.array([host_of(NS["host_M3"]("B", f, 3, 0.3, 3 * 10 ** l, "R6cX"), l) for l in LGH])
        comp = NS["components"]("B", f, 3, "central", "R6cX")
        for k in ("base", "a1", "host"): out[f"K_{k}_{f}"] = np.array([c[k] for c in comp])
        P(f"form B tables [{f}] done")
    out["HC"] = NS["HC"]; out["Kh"] = np.array([[b["h"][t][0] for t in (0, 1)] for b in NS["BINS"]]); out["Kz"] = np.array([b["z"] for b in NS["BINS"]])
    out["Kfe"] = np.array([b["fe"] for b in NS["BINS"]]); out["Kmed"] = np.array([b["lmG_med"] for b in NS["BINS"]])
    # LCDM L3: LIP2's functions, its own source between two markers, on this harness
    s2 = open(LIP2).read(); seg = s2[s2.index("mn = lambda y: np.log1p(y)"):s2.index('assert NS["RN"][0]')]
    L = dict(np=np, math=math, NS=NS, RO=RO); quiet(seg, LIP2, L)
    LL = np.round(np.arange(8.40, 12.601, 0.02), 2); ZZ = np.round(np.arange(0.05, 0.501, 0.05), 2); out.update(LL=LL, ZZ=ZZ)
    MST = {l: NS["mstar_of_mgal"](10 ** l) for l in LL}
    out["L"] = np.array([[NS["esd_from_M2"](NS["cyl_from_M3"](L["M3_line"](MST[l], z, 0.15, True)[0])) for z in ZZ] for l in LL]); P("LCDM lens table done")
    ze = L["ZEFF"]; out["LH"] = np.array([host_of(L["M3_line"](NS["mstar_of_mgal"](3 * 10 ** min(l, 12.4)), ze, 0.15, True)[0], l) for l in LGH])
    th = []
    for l in LGH:
        Mh, w = L["halo_mix"](NS["mstar_of_mgal"](10 ** l), ze, 0.15); b = float(np.sum(w * np.interp(np.log10(Mh), L["LMH"], L["bias_grid"]()))); Mm = float(np.sum(w * Mh))
        th.append(L["esd_2h_at"](b, NS["nfw_pars"](Mm, ze)[1], RN))
    out["L2"] = np.array(th); np.savez_compressed(os.path.join(CACHE, "models.npz"), **out); P("saved models.npz")

def aug():
    """GPC1's C-AUG on the KiDS-1000 raw stack: its own functions, executed from its source, one catalogue."""
    import zipfile
    M = np.load(os.path.join(CACHE, "models.npz")); RR = M["RR"]; COVB = M["COV"]; dB = M["dvec"]; s = open(GPC).read()
    ns = dict(np=np, zipfile=zipfile, os=os, NPATCH=200, RAWD=os.path.join(REPO, "closure_2026_12_09", "RAW11_g11a_raw_kids"))
    quiet(s[s.index("def member(path, name):"):s.index("RAW = {}\n")], GPC, ns); R = ns["load_raw"]("K1000"); kap = np.ones(60)
    for b in range(4):
        ix = np.array([b * 15 + i for i in range(15) if 0.08 <= RR[i] <= 0.45]); Ci = np.linalg.inv(COVB[np.ix_(ix, ix)]); dr = R["d"][ix]
        kap[b * 15:(b + 1) * 15] = (dr @ Ci @ dB[ix]) / (dr @ Ci @ dr)
    E = np.outer(kap, kap) * (R["Ct"] - R["Crot"]); E = 0.5 * (E + E.T); w, U = np.linalg.eigh(E); E = (U * np.clip(w, 0, None)) @ U.T
    np.savez_compressed(os.path.join(CACHE, "aug.npz"), E=E, kappa=kap); P(f"C-AUG saved; kappa_b {np.round(kap[::15], 3).tolist()}")

dict(pop=pop, models=models, aug=aug)[sys.argv[1]]()
