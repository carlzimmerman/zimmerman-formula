#!/usr/bin/env python3
"""CLD05 step 1: predicted masses per cluster, no galaxy is read here. Form B through the record's own chain (ocs1_formb: gas shape to turnaround,
cold share on ZN4's shapes; same body as ESH1's formb_full and CAG2's formb), stars S1 and gas G0 of MIC1. Standard cosmology: M500 = M_b(<R500) / (0.90 x 0.157), NFW.
Targets: eRASS1 (z 0.02 to 0.26, Dec > -20, gas measured), LoCuSS and CCCP (pointed gas, lensing masses), X-COP.
    python3 -I cld05_pred.py   -> cld05_pred.npz, cld05_pred.out      kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, re, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = HERE.split("/closure_2026_12_21")[0]; UP = os.path.join(REPO, "closure_2026_11_19"); D21 = os.path.join(REPO, "closure_2026_12_21"); LOG = []
def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def ro(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; a = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = a; return ns
C = ro(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_grade.py"), "# per-sample: gas radius R_g", "cag2_ro")          # its data block, formb(), m3d()
F, NS, NZ, RM, RG, MSUN, MPC = C["F"], C["F"].NS, C["F"].NZ, C["RM"], C["RG"], C["MSUN"], C["MPC"]
sys.path.insert(0, os.path.join(D21, "MIC1_measured_inputs_clusters")); import mic1_inputs as I; sys.path.pop(0)
from colossus.cosmology import cosmology; from colossus.halo import concentration, mass_defs
assert abs(NS["GC2_SLOPE"] - I.S0) < 1e-6; HS = (0.672, 0.686); FG = 0.90 * 0.157; RR = np.logspace(-2, 1, 61)
def hz(z, h, om): return h * math.sqrt(om * (1 + z) ** 3 + 1 - om)
def rhoc(z, h, om): H = 100e3 * hz(z, h, om) / MPC; return 3 * H ** 2 / (8 * math.pi * 6.674e-11) * MPC ** 3 / MSUN       # M_sun / Mpc^3
def formb(mg_true, R5_true, z, fs, foot):
    """gas [M_sun] inside R5 [Mpc], both already in the record's distances; the first lines of ESH1's formb_full. Returns M_b(r), M_tot(r) in M_sun on RG [Mpc]"""
    NS["FSTAR_INJ"] = fs; Mb, Mbt = NS["_gc2_ext"](mg_true, R5_true, z, mg_true * MSUN * (1 + fs) * 3.0); rta = NS["r_ta_com"](Mbt) / (1 + z)
    f = NZ["zn1_fn"](foot, "A_c2b_refit", dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R5_true), z); return Mb / MSUN, (Mb + f(RM)) / MSUN
def m_delta(M, D, z, h):
    d = M / (4 / 3 * math.pi * RG ** 3) / (D * rhoc(z, h, NS["NAT_OM"])); i = int(np.where(d >= 1)[0].max()); t = math.log(d[i]) / (math.log(d[i]) - math.log(d[i + 1])); R = math.exp(math.log(RG[i]) + t * (math.log(RG[i + 1]) - math.log(RG[i]))); return D * rhoc(z, h, NS["NAT_OM"]) * 4 / 3 * math.pi * R ** 3, R
def li(x, xp, fp): return np.exp(np.interp(np.log(x), np.log(xp), np.log(fp)))
COS = {h: cosmology.setCosmology(f"cld05_{h}", dict(flat=True, H0=100 * h, Om0=0.3, Ob0=0.048, sigma8=0.81, ns=0.96)) for h in HS}
def lcdm(mb7, z, h):
    """mb7: baryons inside R500 in the catalogue's frame (h 0.7); standard cosmology's own distances: q = 0.7 / h"""
    M = mb7 * (0.7 / h) ** 2.5 / FG; cosmology.setCurrent(COS[h]); c = concentration.concentration(M * h, "500c", z, model="diemer19"); a, b, c2 = mass_defs.changeMassDefinition(M * h, c, z, "500c", "200c"); return M, a / h, b / h / 1e3, c2
def one(mg7, R57, z, fs):
    """catalogue-frame gas [M_sun] and R500 [Mpc] -> every prediction"""
    o = {}
    for h in HS:
        q = F.qd(z, h); mg, R5 = mg7 * q ** 2.5, R57 * q
        for foot in ("canonical", "alt"):
            Mb, Mt = formb(mg, R5, z, fs, foot); M2, R2 = m_delta(Mt, 200, z, h); M5, R5b = m_delta(Mt, 500, z, h); o[(foot, h)] = [mg * (1 + fs), M2, R2, M5, R5b, q]
            if foot == "canonical" and h == 0.672: o["prof"] = li(RR, RG, Mt); o["profb"] = li(RR, RG, Mb)
        M5l, M2l, R2l, c2l = lcdm(mg7 * (1 + fs), z, h); o[("lcdm", h)] = [mg7 * (1 + fs) * (0.7 / h) ** 2.5, M2l, R2l, M5l, c2l, 0.7 / h]
    return o
# ---------------- known answer of the mass chain: LoCuSS against SBC1's stored level, own route
sb = json.load(open(os.path.join(UP, "SBC1_cluster_stellar_budget", "sbc1_results.json")))["cag2"]["S1"]["cells"]; S1, S2 = C["S1"], C["S2"]
for h in HS:
    a = b = 0
    for c in S1:
        fs = I.ST.mstar_a22(c["M_lens"] * 1e14, c["z"], 0.07, 1.0) / (c["Mgas"] * 1e14); q = F.qd(c["z"], h); Mb, Mt = formb(c["Mgas"] * 1e14 * q ** 2.5, c["r500"] * q, c["z"], fs, "canonical"); a += c["M_lens"] * 1e14; b += float(li(q * c["r500"], RG, Mt)) / q
    L = math.log10(a / b); P(f"K1 mass chain, LoCuSS level at r500, h {h}: {L:+.5f}, SBC1 stored {sb[f'canonical|{h}']['L']:+.5f}: {'PASS' if abs(L - sb[f'canonical|{h}']['L']) < 1e-3 else 'FAIL'}")
# ---------------- targets
d = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"), memmap=True)[1].data
sel = (d["BEST_Z"] > 0.02) & (d["BEST_Z"] < 0.26) & (d["DEC"] > -20) & (d["MGAS500"] > 0) & (d["M500"] > 0); e = d[sel]; T = []
for r in e:
    mg = float(r["MGAS500"]) * 1e11 * 10 ** I.REC; fs = I.fstar(float(r["MGAS500"]) * 1e11, float(r["M500"]) * 1e13, float(r["BEST_Z"]), "S1", I.REC)
    T.append(dict(set="eRASS1", name=str(r["NAME"]).strip(), ra=float(r["RA"]), dec=float(r["DEC"]), z=float(r["BEST_Z"]), ez=float(r["BEST_ZERR"]), zt=str(r["BEST_Z_TYPE"]).strip(), mg=mg, R5=float(r["R500"]) / 1e3, fs=fs, Mref=float(r["M500"]) * 1e13, elg=0.5 * math.log10(max(r["MGAS500_H"], 1e-9) / max(r["MGAS500_L"], 1e-9)) if r["MGAS500_L"] > 0 else 0.3,
                  ext=float(r["EXT_LIKE"]), pc=float(r["PCONT"]), L5=float(r["L500"]), cr=float(r["CR500"]), cts=float(r["CTS500"]), kt=float(r["KT"])))
def num(s): return [float(x) for x in re.findall(r"-?\d+\.?\d*", s)]
X = os.path.join(REPO, "_external_data", "cag2"); LO = {}
for ln in open(os.path.join(X, "src_1901.11276", "sr_sample_table.tex")):
    p = ln.split("&")
    if len(p) >= 6 and all(re.fullmatch(r"\s*-?\d+\.\d+\s*", q) for q in p[1:4]): LO[p[0].strip()] = (num(p[1])[0], num(p[2])[0], num(p[3])[0])
HO = {}
for ln in open(os.path.join(X, "src_1502.01883", "cal.tex")):
    p = ln.split("&")
    if len(p) == 11 and "circ" in p[4]:
        a, b = num(p[3].replace("^{\\rm", "").replace("}", "")), num(p[4].replace("^\\circ", " ")); s = -1 if "-" in p[4].split("^")[0] else 1; HO[p[1].strip()] = (15 * (a[0] + a[1] / 60 + a[2] / 3600), s * (abs(b[0]) + b[1] / 60 + b[2] / 3600), num(p[2])[0])
miss = []; nk = lambda n: re.sub(r"^A(?:bell)?0*(\d+)", r"A\1", n.replace(" ", "")).upper()
LO = {nk(k): v for k, v in LO.items()}; HO = {nk(k): v for k, v in HO.items()}
for st, S, K in (("LoCuSS", S1, LO), ("CCCP", S2, HO)):
    for c in S:
        k = nk(c["name"])
        if k not in K: miss.append(st + " " + c["name"]); continue
        ra, de, zz = K[k]; fs = I.ST.mstar_a22(c["M_lens"] * 1e14, c["z"], 0.07, 1.0) / (c["Mgas"] * 1e14)
        T.append(dict(set=st, name=c["name"], ra=ra, dec=de, z=c["z"], ez=0.002, zt="table", mg=c["Mgas"] * 1e14, R5=c["r500"], fs=fs, Mref=c["M_lens"] * 1e14, elg=c["e_gas"] / c["Mgas"] / 2.3026, ext=0, pc=0, L5=0, cr=0, cts=0, kt=0, elens=c["e_lens"] / c["M_lens"] / 2.3026))
P("pointed clusters without a position in the source tables:", miss)
XR = {"A1795": (207.2188, 26.5920), "A2029": (227.7336, 5.7447), "A2142": (239.5833, 27.2333), "A2255": (258.1970, 64.0610), "ZW1215": (184.4213, 3.6558), "A85": (10.4600, -9.3030)}       # X-ray centres as commonly tabulated; good to about 0.01 deg
DX = os.path.join(REPO, "real_research", "data", "xcop")
for n, (ra, de) in XR.items():
    with fits.open(os.path.join(DX, n, f"{n}_hydro_mass.fits")) as H: hm = H[1].data.copy(); r5 = float(H[1].header["R500"]); z = float(H[1].header["REDSHIFT"])
    with fits.open(os.path.join(DX, n, f"{n}_fgas_profile.fits")) as H: g = H[1].data.copy(); rg = float(H[1].header["R500"])
    u = 1e3 if r5 > 50 else 1.0; mg = float(10 ** np.interp(np.log10(r5), np.log10(g["RADIUS"] * rg), np.log10(g["MGAS"])))
    mh = float(10 ** np.interp(np.log10(r5), np.log10(hm["RADIUS"]), np.log10(hm["M_FORW"]))); T.append(dict(set="X-COP", name=n, ra=ra, dec=de, z=z, ez=0.001, zt="table", mg=mg, R5=r5 / u, fs=0.1211, Mref=mh, elg=0.01, ext=0, pc=0, L5=0, cr=0, cts=0, kt=0, elens=0.02))
P("targets:", {s: sum(t["set"] == s for t in T) for s in ("eRASS1", "LoCuSS", "CCCP", "X-COP")})
OUT = {k: np.array([t.get(k, 0.0) for t in T]) for k in ("set", "name", "ra", "dec", "z", "ez", "zt", "mg", "R5", "fs", "Mref", "elg", "ext", "pc", "L5", "cr", "cts", "kt", "elens")}; PR = [one(t["mg"], t["R5"], t["z"], t["fs"]) for t in T]
for k in [(f, h) for f in ("canonical", "alt", "lcdm") for h in HS]: OUT["|".join(map(str, k))] = np.array([p[k] for p in PR])          # columns: M_b(<R500), M200c, R200c, M500c, (R500c or c200c), q
OUT["prof"] = np.array([p["prof"] for p in PR]); OUT["profb"] = np.array([p["profb"] for p in PR]); OUT["RR"] = RR; np.savez_compressed(os.path.join(HERE, "cld05_pred.npz"), **OUT)
w = OUT["set"] == "eRASS1"; B = OUT["canonical|0.672"][w]; Lc = OUT["lcdm|0.672"][w]
P("eRASS1, h 0.672, percentiles 2/16/50/84/98: lg M_b", np.round(np.percentile(np.log10(B[:, 0]), [2, 16, 50, 84, 98]), 2), "lg M200c form B", np.round(np.percentile(np.log10(B[:, 1]), [2, 16, 50, 84, 98]), 2), "R200c", np.round(np.percentile(B[:, 2], [2, 16, 50, 84, 98]), 2))
P("form B M200c / M_b(<R500), median by M_b tercile:", [round(float(np.median((B[:, 1] / B[:, 0])[(B[:, 0] > a) & (B[:, 0] <= b)])), 2) for a, b in zip(np.quantile(B[:, 0], [0, 1 / 3, 2 / 3]), np.quantile(B[:, 0], [1 / 3, 2 / 3, 1]))], "standard cosmology:", [round(float(np.median((Lc[:, 1] / Lc[:, 0])[(Lc[:, 0] > a) & (Lc[:, 0] <= b)])), 2) for a, b in zip(np.quantile(Lc[:, 0], [0, 1 / 3, 2 / 3]), np.quantile(Lc[:, 0], [1 / 3, 2 / 3, 1]))])
P("largest |alt / canonical - 1| of M200c:", float(np.max(np.abs(OUT["alt|0.672"][:, 1] / OUT["canonical|0.672"][:, 1] - 1)))); P("star share f*, eRASS1 median", round(float(np.median(OUT["fs"][w])), 3), "; catalogue error of lg gas, percentiles 16/50/84:", np.round(np.percentile(OUT["elg"][w], [16, 50, 84]), 3))
open(os.path.join(HERE, "cld05_pred.out"), "w").write("\n".join(LOG) + "\n")
