#!/usr/bin/env python3
"""CLD07 library: catalogues, matching, gas from light. X-ray data only; reads stored tables, writes nothing except lam_bands.npz (python3 -I cld07_lib.py lam).
Sign everywhere: lg(other gas / eRASS1 gas), positive = the eRASS1 catalogue is too low. h 0.70, matter 0.30, gas inside the catalogue's R500.
kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import csv, json, math, os, re, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(D21); RB = os.path.join(REPO, "rebuild_2026_10_22"); DATA = os.path.join(REPO, "real_research", "data"); X = os.path.join(REPO, "_external_data"); LINE = 13.238; BANDS = dict(soft=(.5, 2.), rosat=(.1, 2.4), ero=(.2, 2.3), bol=(.01, 50.))
if __name__ == "__main__" and "lam" in sys.argv:
    d = np.load(os.path.join(X, "exr1r_erass1", "apec_fine_table.npz")); E = np.geomspace(1e-3, 60, 40001); lo, hi = E[:-1], E[1:]; o = dict(kT=d["kT"])
    for k, (a, b) in BANDS.items():
        w = np.clip((np.minimum(hi, b) - np.maximum(lo, a)) / (hi - lo), 0, 1) * np.sqrt(lo * hi) * 1.602176634e-9
        for q in ("hhe", "met"): o[f"{k}_{q}"] = np.array([float(np.dot(r, w)) for r in d[q]])
    np.savez(os.path.join(HERE, "lam_bands.npz"), **o); print("lam_bands.npz written"); sys.exit()
_L = np.load(os.path.join(HERE, "lam_bands.npz")); LK = np.log(_L["kT"])
def lam(band, kT, Z): return np.interp(np.log(kT), LK, _L[band + "_hhe"]) + Z * np.interp(np.log(kT), LK, _L[band + "_met"])      # erg cm3/s, Z relative to Anders & Grevesse 1989
ZASP = 0.3 * 0.676                                                                                                        # 0.3 solar of Asplund 2009 in units of AG89 iron
def DA(z, h=.7, Om=.3): x = np.linspace(0, z, 400); return 299792.458 / (100 * h) * np.trapz(1 / np.sqrt(Om * (1 + x) ** 3 + 1 - Om), x) / (1 + z)
def EZ(z): return np.sqrt(.3 * (1 + np.asarray(z)) ** 3 + .7)
def r500(M, z, h=.7, Om=.3): H = h * .1 * np.sqrt(Om * (1 + z) ** 3 + 1 - Om); return (3 * M / (4 * math.pi * 500 * 3 * H ** 2 / (8 * math.pi * 4.30091e-6))) ** (1 / 3)      # kpc
def tsv(p):
    L = [l.rstrip("\n") for l in open(p, errors="replace") if not l.startswith("#") and l.strip()]; H = [h.strip() for h in L[0].split("\t")]; return [dict(zip(H, [t.strip() for t in l.split("\t")])) for l in L[3:]]
F = lambda s: float(s) if s not in ("", None, "NaN") else float("nan")
_E = fits.open(os.path.join(DATA, "erass1cl_primary_v3.2.fits"))[1].data; g_ = lambda k: np.asarray(_E[k], float)
E = dict(name=np.array([str(n).strip() for n in _E["NAME"]]), ra=g_("RA"), dec=g_("DEC"), z=g_("BEST_Z"), M=g_("M500") * 1e13, G=g_("MGAS500") * 1e11, Gl=g_("MGAS500_L") * 1e11, Gh=g_("MGAS500_H") * 1e11, R=g_("R500"), cts=g_("CTS500"), L=g_("L500_0520") * 1e42, Ll=g_("L500_L_0520") * 1e42, Lh=g_("L500_H_0520") * 1e42, L300=g_("L300kpc0520") * 1e42, Lero=g_("L500") * 1e42, F=g_("F500_0520") * 1e-14, kT=g_("KT"), Yx=g_("YX500") * 1e11, ext=g_("EXT_LIKE"), pc=g_("PCONT"))
IX = {n: i for i, n in enumerate(E["name"])}
# ---------------- pointed light: REXCESS (0.5-2 keV), L20 (0.1-2.4), M08 (bolometric), all to 0.5-2 keV
def _num(s): return float(re.search(r"[-+]?\d+\.?\d*", s.replace("$", "")).group())
P09 = {}
for l in open(os.path.join(X, "gs4", "pratt09", "x", "0944.tex")):
    m = re.match(r"^RXC\\,J(\d{4})([-+])(\d{4}) & ([\d.]+) & (.*?) & (.*?) & (.*?) & (.*?) & (.*?) & (.*?) \\\\", l)
    if m: P09[m[1] + m[2] + m[3]] = dict(z=float(m[4]), T=_num(m[5]), L=_num(m[7]) * 1e44, Lros=_num(m[6]) * 1e44, L2=_num(m[10]) * 1e44)
L20 = {r["PLCKESZ"]: dict(T=F(r["kT"]), L=F(r["LX"]) * 1e44 * float(lam("soft", F(r["kT"]), .3) / lam("rosat", F(r["kT"]), .3)), L2=F(r["LXexc"]) * 1e44 * float(lam("soft", F(r["kT"]), .3) / lam("rosat", F(r["kT"]), .3))) for r in tsv(os.path.join(X, "gs4", "lovisari20", "table3.tsv"))}
M08 = {r["Name"]: dict(T=F(r["kT"]), L=F(r["LX"]) * 1e44 * float(lam("soft", F(r["kT"]), .3) / lam("bol", F(r["kT"]), .3)), L2=F(r["LX2"]) * 1e44 * float(lam("soft", F(r["kT"]), .3) / lam("bol", F(r["kT"]), .3))) for r in tsv(os.path.join(X, "gs4", "maughan08", "clusters.tsv")) if F(r["kT"]) > 0}
XXL = {int(r["XLSSC"]): dict(z=F(r["z"]), T=F(r["T300kpc"]), L300=F(r["LXXL300kpc"]) * 1e43, R=F(r["r500MT"]) * 1e3, G=F(r["Mgas500"]) * 1e13, ra=F(r["RAJ2000"]), dec=F(r["DEJ2000"])) for r in tsv(os.path.join(X, "gpc1", "xxl100gc.tsv"))}
def light(c):
    k = c["name"]
    if c["cat"] == "C08": m = re.match(r"RXCJ(\d{4})\.\d([-+])(\d{4})", k); return P09.get(m[1] + m[2] + m[3]) if m else None
    return L20.get(k) if c["cat"] == "L20" else M08.get(k) if c["cat"] == "M08" else None
# T-L relation (input, no gas in it): REXCESS T1, L1 and XXL T300, L300 x 1.35 (beta model)
_t = [(math.log10(v["L"] / 1e44 / EZ(v["z"])), math.log10(v["T"])) for v in P09.values()] + [(math.log10(1.35 * v["L300"] / 1e44 / EZ(v["z"])), math.log10(v["T"])) for v in XXL.values() if v["T"] > 0 and v["L300"] > 0]; TL = np.polyfit(*np.array(_t).T, 1)
def T_of_L(L, z): return np.clip(10 ** np.polyval(TL, np.log10(np.asarray(L) / 1e44 / EZ(z))), .4, 15)
MPC, MSUN = 3.0856775815e24, 1.98847e33
def lgQ0(L, R_kpc, Lm):
    """lg of the gas mass that would give light L (erg/s) in a sphere R at uniform density: (L V / Lambda)^0.5 with n_H = n_e / 1.17, 1.17 m_p per electron"""
    V = 4 / 3 * math.pi * (np.asarray(R_kpc) * 1e-3 * MPC) ** 3; return np.log10(1.17 * 1.67262192e-24 / MSUN) + .5 * np.log10(np.asarray(L) * V * 1.17 / Lm)
def gas_from_light(band="soft", Zab=ZASP):
    L = E["L"] if band == "soft" else E["Lero"]; ok = (L > 0) & (E["R"] > 0) & (E["R"] < 3200); y = np.full(len(L), np.nan); T = T_of_L(np.where(E["L"] > 0, E["L"], 1e43), E["z"]); y[ok] = lgQ0(L, E["R"], lam(band, T, Zab))[ok]
    ref = ok & (E["cts"] >= 300) & (E["G"] >= 10 ** LINE) & (E["G"] < 1e14); return y + np.median(np.log10(E["G"][ref]) - y[ref])
# ---------------- catalogues of pointed gas
def cats(gs4_radii=False):
    C = []
    for r in csv.DictReader(open(os.path.join(RB, "GS4_pointed_gas_offset", "gs4_inputs.csv"))):
        c = dict(cat=r["cat"], inst=r["inst"], name=r["name"], ra=float(r["ra"]), dec=float(r["dec"]), z=float(r["z"]), G=float(r["Mgas"]), R=float(r["R500"]), h=float(r["h"]), Om=float(r["Om"]), M=F(r["M500"]))
        if not gs4_radii and c["cat"] in ("L20", "M13"): c["R"] = float(r500(c["M"], c["z"], c["h"], c["Om"])) if c["M"] > 0 else c["R"]
        C.append(c)
    XT = json.load(open(os.path.join(DATA, "xcop", "xcop_r500_ettori2019.json")))
    for n, v in XT.items():
        p = os.path.join(DATA, "xcop", n, f"{n}_fgas_profile.fits")
        if not os.path.exists(p): continue
        with fits.open(p) as H: q = H[1].data.copy(); rg = float(H[1].header["R500"]); ra, de = float(H[1].header["RA"]), float(H[1].header["DEC"])
        C.append(dict(cat="XC", inst="XMM", name=n, ra=ra, dec=de, z=v["z"], prof=(np.array(q["RADIUS"] * rg, float), np.array(q["MGAS"], float)), G=1., R=v["R500"] * 1e3, h=.7, Om=.3))
    return C
def chiu():
    f = lambda s: float(re.sub(r"[\$\s\\~]", "", s.split("\\pm")[0])); D = os.path.join(X, "gpc1", "src_1711.00917"); pos = {l.split("&")[0].strip(): l.split("&") for l in open(os.path.join(D, "xvp.master.tex")) if l.count("&") >= 6}; o = []
    for l in open(os.path.join(D, "xvp.measurement.tex")):
        p = l.split("&")
        if len(p) < 7: continue
        q = pos[p[0].strip()]; z, ra, de = f(q[1]), f(q[2]), f(q[3]); o.append(dict(cat="CH", inst="Chandra", name=p[0].strip().replace("$", "").replace("~", " "), ra=ra, dec=de, z=z, G=f(p[3]) * 1e13, eG=float(re.sub(r"[\$\s]", "", p[3].split("\\pm")[1])) / f(p[3]) / math.log(10), R=f(p[1]) / 60 * math.pi / 180 * DA(z, .68, .304) * 1e3, h=.68, Om=.304))
    return o
def efeds(own_frame=False, limits=False):
    o = []
    for r in tsv(os.path.join(X, "gpc1", "bahar22_table2.tsv")):
        if r["Mgas500"] == "" or (r["l_Mgas500"] == "<" and not limits): continue
        z = F(r["z"]); h, Om = (.7, .3) if own_frame else (.6774, .3089); o.append(dict(cat="EF", inst="eFEDS", name=r["ID"], ra=F(r["RAJ2000"]), dec=F(r["DEJ2000"]), z=z, G=F(r["Mgas500"]) * 1e12, R=F(r["R500"]) / 60 * math.pi / 180 * DA(z, h, Om) * 1e3, h=h, Om=Om, L=F(r["Lx500"]) * 1e42 * (0 if r["l_Lx500"] == "<" else 1), T=F(r["T500"]), eG=.5 * (F(r["e_Mgas500"]) + F(r["E_Mgas500"])) / F(r["Mgas500"]) / math.log(10) if r["l_Mgas500"] != "<" else np.nan))
    return o
def sep(ra, de): return 60 * np.degrees(np.arccos(np.clip(np.sin(np.radians(de)) * np.sin(np.radians(E["dec"])) + np.cos(np.radians(de)) * np.cos(np.radians(E["dec"])) * np.cos(np.radians(E["ra"] - ra)), -1, 1)))
def match(C, rmax=3., dz=.01, s=1.19, slight=None, grow=.22, dra=0., one=True):
    """nearest eRASS1 cluster; one row per catalogue and cluster (one=False: every row, GPC1's rule); gas (and light, growth 0.22) moved to eRASS1's R500 and to h 0.70, matter 0.30 at fixed angle"""
    best = {}
    for c in C:
        q = sep((c["ra"] + dra) % 360, c["dec"]); ok = (q <= rmax) & (np.abs(E["z"] - c["z"]) <= dz) & (E["G"] > 0) & (E["R"] > 0) & (E["M"] > 0)
        if not ok.any(): continue
        j = int(np.where(ok)[0][np.argmin(q[ok])]); k = (c["cat"], j) if one else (c["cat"], c["name"])
        if k in best and best[k]["sep"] <= q[j]: continue
        qd = DA(c["z"]) / DA(c["z"], c["h"], c["Om"]); G, R = c["G"] * qd ** 2.5, c["R"] * qd; sl = slight if (slight is not None and G < 10 ** LINE) else s
        if "prof" in c: r, m = c["prof"]; lgG = float(np.interp(math.log10(E["R"][j]), np.log10(r), np.log10(m)))
        else: lgG = math.log10(G) + sl * math.log10(E["R"][j] / R)
        lt = c if c.get("L", 0) > 0 else light(c); best[k] = dict(cat=c["cat"], inst=c["inst"], name=c["name"], j=j, sep=float(q[j]), lgG=lgG, lgR=math.log10(E["R"][j] / R), eG=c.get("eG", .02), lgL=(math.log10(lt["L"] * qd ** 2) + grow * math.log10(E["R"][j] / R)) if lt and lt["L"] > 0 else np.nan, T=lt["T"] if lt else np.nan)
    return list(best.values())
def uniq(rows, key):
    """one value per eRASS1 cluster: the median over tables"""
    D = {}; [D.setdefault(r["j"], []).append(r[key]) for r in rows if np.isfinite(r[key])]; j = np.array(sorted(D)); return j, np.array([np.median(D[i]) for i in j])
def med(x, n=5000, seed=7):
    x = np.asarray(x, float)
    if len(x) < 2: return (float(x[0]) if len(x) else np.nan), np.nan
    r = np.random.default_rng(seed); return float(np.median(x)), float(np.std(np.median(x[r.integers(0, len(x), (n, len(x)))], axis=1)))
