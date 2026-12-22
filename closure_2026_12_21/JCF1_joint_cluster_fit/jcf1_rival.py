#!/usr/bin/env python3
"""JCF1 (FROZEN_CRITERIA.md, fce7ed3842): standard cosmology's rows from the same baryons. Halo mass M500 = M_b(<R500) / (0.90 x 0.157), NFW (CAG5's rule), evaluated at
both h with a distance conversion q, applied as form B's rows are (gas x q^2.5, radius x q, shear x q). Frame "rec": q = the record's distances (what the stored
CAG2 rows used). Frame "own": q = 0.7 / h, standard cosmology's own distances (flat, 0.3).
    python3 -I jcf1_rival.py hsc|kids|efeds|pointed 0.672|0.686 rec|own   -> cache/rival_<part>_<h>_<frame>.json      (hsc|kids|efeds 0.7 own: the check runs of KA3)
Stored lanes are read only. Adopts nothing. kappa = 1/2, 5.41 and L* FITTED."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); UP = os.path.join(REPO, "closure_2026_11_19"); D21 = os.path.join(REPO, "closure_2026_12_21"); FG = 0.90 * 0.157; part, h, frame = sys.argv[1], float(sys.argv[2]), sys.argv[3]; OUT = {}
assert frame in ("rec", "own"); qz = lambda F, z: F.qd(z, h) if frame == "rec" else 0.7 / h
VAR = {"base": (1, 1), "gas+0.05": (10 ** 0.05, 1), "stars+0.10": (1, 10 ** 0.10)}                    # (gas factor, star factor at fixed gas)
from colossus.cosmology import cosmology; from colossus.halo import profile_nfw, concentration, mass_defs; from colossus.lss import bias as hbias
def ro(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; a = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = a; return ns
def at_h(E):
    """the same reference cosmology (flat, 0.3) with H0 = 100 h; clears the lane's two-halo store, which is keyed on redshift only"""
    c = cosmology.setCosmology(f"jcf1_{h}", dict(flat=True, H0=100 * h, Om0=0.3, Ob0=0.048, sigma8=0.81, ns=0.96)); E["cosmo"] = c; E["_LIN"].clear(); return c
def shear(E, M, z, r, Lz, q):
    """reduced shear profile in the reference frame of a halo of true mass M: r and Sigma_crit are converted by q as in ESH1's model_formb"""
    H = E["cosmo"].h; Mh = M * H; cc = concentration.concentration(Mh, "500c", z, model="diemer19"); p = profile_nfw.NFWProfile(M=Mh, c=cc, z=z, mdef="500c"); R = q * np.asarray(r); ds = p.deltaSigma(R * 1e3 * H) * H * 1e-6; sg = p.surfaceDensity(R * 1e3 * H) * H * 1e-6
    ds = ds + hbias.haloBias(mass_defs.changeMassDefinition(Mh, cc, z, "500c", "200m")[0], z, "200m", model="tinker10") * E["ds_lin"](R, z); return q * ds / (1 - Lz * q * sg)
def own(mg, ms, R5, z, slope, q, shape):
    """printed only: M500 with the baryons counted inside the halo's OWN R500 (MIC1's fixed point) instead of the catalogue's R500. mg, ms already at h; R5 catalogue R500 in Mpc"""
    rho = 500 * cosmology.getCurrent().rho_c(z) * h ** 2 * 1e9; M = (mg + ms) / FG
    for _ in range(300):
        Mn = (mg * shape((3 * M / (4 * math.pi * rho)) ** (1 / 3) / (R5 * q), slope) + ms) / FG
        if abs(Mn / M - 1) < 1e-7: return Mn
        M = Mn
    return M
if part == "hsc":
    N = ro(os.path.join(D21, "MIC1_measured_inputs_clusters", "mic1_hsc.py"), "use = [c for c in", "mic1_ro"); E, I = N["E"], N["I"]; lgF, slope = I.GAS["G0"]; fs = N["fs_of"]("S1", lgF); F = E["F"]; Q = {round(c["cat_z"], 6): qz(F, c["cat_z"]) for b in N["BINS"] for c in E["ZB"][b]}; at_h(E)
    for v, (g, s) in VAR.items():
        def fn(c, r):
            q = Q[round(c["cat_z"], 6)]; mg = c["MGAS500"] * 1e11 * 10 ** lgF[c["tercile_like"]] * q ** 2.5; return shear(E, (mg * g + mg * fs(c) * s) / FG, c["cat_z"], r, c["Lz"], q)
        gs = []
        for b in N["BINS"]: R, d, sg = E["dset"](b); gs.append(E["grade"](R, d, sg, E["stack"](E["ZB"][b], R, fn)))
        o = N["comb"](gs); OUT[v] = {k: [o[k]["v"], o[k]["s"]] for k in ("out", "anc")}
    def fo(c, r): q = Q[round(c["cat_z"], 6)]; mg = c["MGAS500"] * 1e11 * 10 ** lgF[c["tercile_like"]] * q ** 2.5; return shear(E, own(mg, mg * fs(c), c["R500_kpc"] / 1e3, c["cat_z"], slope, q, N["shape_M"]), c["cat_z"], r, c["Lz"], q)
    o = N["comb"]([E["grade"](*E["dset"](b), E["stack"](E["ZB"][b], E["dset"](b)[0], fo)) for b in N["BINS"]]); OUT["own"] = {k: [o[k]["v"], o[k]["s"]] for k in ("out", "anc")}
    OUT["q"] = float(np.median(list(Q.values()))); OUT["fstar"] = float(np.median([fs(c) for b in N["BINS"] for c in E["ZB"][b] if c["MGAS500"] > 0]))
if part == "kids":
    S = ro(os.path.join(D21, "LSC1_one_lensing_scale", "lsc1_scale.py"), "KD = {", "lsc1_ro"); sys.path.insert(0, os.path.join(D21, "MIC1_measured_inputs_clusters")); import mic1_inputs as I; from astropy.io import fits
    E = S["E"]; lgF, slope = I.GAS["G0"]; k = S["KiDS"](S["LEGP"], S["CAL"]["LEGACY"]["bin"]); X = np.load(S["LEGP"], allow_pickle=True); t3 = np.digitize(k.mg, np.quantile(k.mg, [1 / 3, 2 / 3])); E_ = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; ix = {str(q).strip(): j for j, q in enumerate(E_["NAME"])}; KT = np.asarray(E_["KT"], float)[np.array([ix[str(q).strip()] for q in X["name"]])]      # the temperature thirds of X30, whose keys the card uses
    fst = np.array([I.fstar(m, M, z, "S1", lgF[t]) for m, M, z, t in zip(k.mg, k.M, k.z, t3)]); mg = k.mg * np.array([10 ** lgF[t] for t in t3]); Q = np.array([qz(E["F"], z) for z in k.z]); LZ = [E["lens_w"](z)["Lz"] for z in k.z]; at_h(E); RA = S["RALL"]; r = RA.reshape(8, 9)
    ok = np.isfinite(KT) & (KT > 0); xk = np.log10(np.where(ok, KT, 1)); Tt = np.where(ok, np.digitize(xk, np.quantile(xk[ok], [1 / 3, 2 / 3])), -1); rows = {"G-IN-Mall": (np.ones(len(k.z), bool), [0, 1, 2]), **{f"G-MID-T{j + 1}": (Tt == j, [3, 4, 5]) for j in range(3)}, **{f"G-OUT-M{j + 1}": (t3 == j, [6, 7]) for j in range(3)}}
    for v, (g, s) in VAR.items(): TM = np.array([(shear(E, M, z, RA, L, q).reshape(8, 9) * r).sum(1) / r.sum(1) for M, z, L, q in zip((mg * g + mg * fst * s) * Q ** 2.5 / FG, k.z, LZ, Q)]); OUT[v] = {n: float(k.nv[w][:, b].sum() / (k.WB * TM)[w][:, b].sum()) for n, (w, b) in rows.items()}
    r5 = np.asarray(E_["R500"], float)[np.array([ix[str(q).strip()] for q in X["name"]])] / 1e3; NM = ro(os.path.join(D21, "MIC1_measured_inputs_clusters", "mic1_hsc.py"), "use = [c for c in", "mic1_ro2"); at_h(E); MO = [own(m * q ** 2.5, m * f * q ** 2.5, a, z, slope, q, NM["shape_M"]) for m, f, a, z, q in zip(mg, fst, r5, k.z, Q)]
    TM = np.array([(shear(E, M, z, RA, L, q).reshape(8, 9) * r).sum(1) / r.sum(1) for M, z, L, q in zip(MO, k.z, LZ, Q)]); OUT["own"] = {n: float(k.nv[w][:, b].sum() / (k.WB * TM)[w][:, b].sum()) for n, (w, b) in rows.items()}; OUT["own mass / frozen mass"] = float(np.median(np.array(MO) / ((mg + mg * fst) * Q ** 2.5 / FG))); OUT["R500 median"] = float(np.median(r5))
    if h == 0.7: T0 = np.array([S["binned"](M, S["c500"](M, z), z, "500c") for M, z in zip((mg + mg * fst) / FG, k.z)]); OUT["check: LSC1's own functions"] = {n: float(k.nv[w][:, b].sum() / (k.WB * T0)[w][:, b].sum()) for n, (w, b) in rows.items()}
    OUT["n"] = {n: int(w.sum()) for n, (w, b) in rows.items()}; OUT["lgMgas"] = {n: float(np.log10(np.median(mg[w]))) for n, (w, b) in rows.items()}; OUT["fstar"] = {n: float(np.median(fst[w])) for n, (w, b) in rows.items()}
if part == "efeds":
    C = ro(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py"), "E1 = {}\n", "cag5_ro"); W, G0, D, DR = C["W45"], C["G0"], C["DW"]["45"], C["DR"]; z = 0.35; FS = {2e14: 0.37159072056518117, 5e13: 0.5953402660731781}      # GLC3's stored star shares (SBC1 primary)
    lm = np.linspace(12.9, 14.9, 41); f0 = np.array([math.log10(C["nfw_band"](10 ** x, z, C["BE1"], "diemer15")) for x in lm]); q = qz(C["F"], z); c = cosmology.setCosmology(f"jcf1_{h}", dict(flat=True, H0=100 * h, Om0=0.3, Ob0=0.048, sigma8=0.81, ns=0.96))
    def ds(M): Mh = M * h; p = profile_nfw.NFWProfile(M=Mh, c=concentration.concentration(Mh, "500c", z, model="diemer15"), z=z, mdef="500c"); return float(np.mean(q * p.deltaSigma(q * C["BE1"] * 1e3 * h) * h * 1e-6))
    f1 = np.array([math.log10(ds(10 ** x)) for x in lm]); d0 = lambda M: np.interp(np.log10(M), lm, f0); d1 = lambda M: np.interp(np.log10(M), lm, f1); dr = {}      # data in the paper's frame, prediction at h
    for v, (g, s) in VAR.items():
        for M, fsx in FS.items():
            m0 = C["Mg_rel"](M, z, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"]); w0 = C["bWL"](M, z, W["A"], W["B"], W["g"]) * M; mb = lambda m: (m * g + m0 * fsx * s) * q ** 2.5 / FG; mgd = np.array([C["Mg_rel"](M, z, a, b, u, w) for a, b, u, w in zip(DR["Ag"], DR["Bg"], DR["gg"], DR["dg"])]); wd = np.array([C["bWL"](M, z, a, b, u) for a, b, u in zip(D["A"], D["B"], D["g"])]) * M; Ld = d0(wd) - d1(mb(np.clip(mgd, 1e11, None))); OUT.setdefault(v, {})[f"{M:.0e}"] = [float(d0(w0) - d1(mb(m0))), float(np.std(Ld))]
            if v == "base": dr[M] = Ld
    OUT["cov"] = float(np.cov(dr[2e14], dr[5e13])[0, 1]); OUT["q"] = q
    if h == 0.7: OUT["check: star share 0.034"] = {f"{M:.0e}": float(d0(C["bWL"](M, z, W["A"], W["B"], W["g"]) * M) - d1(C["Mg_rel"](M, z, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"]) * 1.034 / FG)) for M in FS}
if part == "pointed":
    C = ro(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py"), "E1 = {}\n", "cag5_ro"); SB = json.load(open(os.path.join(UP, "SBC1_cluster_stellar_budget", "sbc1_results.json"))); hk = str(h); CS = json.load(open(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_samples.json")))
    for n, s in (("LoCuSS", "S1"), ("CCCP", "S2"), ("CLASH", "S3"), ("XXL", "S4")): a = SB["cag2"][s]["lcdm"][hk]; zz = np.array([c["z"] for c in CS[s] if not c.get("dropped")]); gg = np.array([c.get("Mgas", c.get("Mgas2500")) for c in CS[s] if not c.get("dropped")]); u = (gg * np.array([C["F"].qd(z, h) for z in zz]) ** 1.5).sum() / (gg * np.array([qz(C["F"], z) for z in zz]) ** 1.5).sum(); OUT[n] = [a["L"] + math.log10(u), a["sL"], SB["cag2"][s]["fs_median"]]
    SP = json.load(open(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_spt.json"))); m = np.array([SP["chiu2018"][n]["MICM"] for n in SP["matched"]]); q = np.array([qz(C["F"], SP["chiu2018"][n]["z"]) for n in SP["matched"]]); a = SB["cag5"]["SPT"]["lcdm"][hk]; OUT["SPT"] = [a["L"] - math.log10((m * q ** 1.5).sum() / m.sum()), a["s"], SB["cag5"]["SPT"]["fs_median"]]; OUT["SPT stored at h 0.7"] = a["L"]
    from astropy.io import fits; DX = os.path.join(REPO, "real_research", "data", "xcop"); FX = 0.1211; dd, by = [], {}; c7 = cosmology.setCosmology("jcf1_x", dict(flat=True, H0=70.0, Om0=0.3, Ob0=0.048, sigma8=0.81, ns=0.96)); li = lambda r, y, t: float(10 ** np.interp(np.log10(t), np.log10(r), np.log10(y)))      # X-COP is graded in its own frame at both h, as in the record
    for n in sorted(os.listdir(DX)):
        p = os.path.join(DX, n)
        if not os.path.exists(os.path.join(p, f"{n}_mstar.fits")): continue
        with fits.open(os.path.join(p, f"{n}_hydro_mass.fits")) as H: hm = H[1].data.copy(); r5 = H[1].header["R500"]; z = float(H[1].header["REDSHIFT"])
        with fits.open(os.path.join(p, f"{n}_fgas_profile.fits")) as H: g = H[1].data.copy(); rg = H[1].header["R500"]
        M = li(g["RADIUS"] * rg, g["MGAS"], r5) * (1 + FX) / FG; Mh = M * .7; P = profile_nfw.NFWProfile(M=Mh, c=concentration.concentration(Mh, "500c", z, model="diemer19"), z=z, mdef="500c")
        for x in (.1, .2, .3, .5, .7): v = math.log10(li(hm["RADIUS"], hm["M_FORW"], x * r5) / (P.enclosedMass(x * r5 * .7) / .7)); dd.append(v); by.setdefault(f"{x:g}", []).append(v)
    OUT["X-COP"] = [float(np.mean(dd)), float(np.sqrt(np.mean(np.square(dd))) / math.sqrt(len(dd) / 5)), FX]; OUT["X-COP by x"] = {k: float(np.mean(v)) for k, v in by.items()}; OUT["X-COP n"] = len(dd) // 5
os.makedirs(os.path.join(HERE, "cache"), exist_ok=True); json.dump(OUT, open(os.path.join(HERE, "cache", f"rival_{part}_{h}_{frame}.json"), "w"), indent=1); print(part, h, frame, json.dumps(OUT)[:1500])
