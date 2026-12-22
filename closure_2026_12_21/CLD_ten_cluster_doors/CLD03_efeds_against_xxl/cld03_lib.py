"""CLD03 shared code: the two samples' tables, form B's aperture mass (record's predictor with GLC3's measured outer gas, as in JCF1's rows), stars (SBC1 "primary").
Other lanes' files are only read. kappa = 1/2, 5.41 and L* FITTED; cold dark energy is a gravitating field component, never a particle; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); REPO = os.path.dirname(os.path.dirname(TOP)); UP = os.path.join(REPO, "closure_2026_11_19"); EXT = os.path.join(REPO, "_external_data")
FG = 0.90 * 0.157; HS = (0.672, 0.686)
# ---------------- the papers' frame: flat, h 0.7, Om 0.3 (XXL papers use 0.28: below 1 per cent)
_DA = {}
def DA(z):
    k = round(float(z), 5)
    if k not in _DA: _DA[k] = 299792.458 / 70. * quad(lambda t: 1 / math.sqrt(.3 * (1 + t) ** 3 + .7), 0, k)[0] / (1 + k)
    return _DA[k]
E2 = lambda z: .3 * (1 + np.asarray(z)) ** 3 + .7
rhoc = lambda z: 2.77536627e11 * .49 * E2(z)
r500_of = lambda M, z: (3 * np.asarray(M) / (4 * math.pi * 500 * rhoc(z))) ** (1 / 3)          # Mpc, M in M_sun
m500_of = lambda R, z: 500 * rhoc(z) * 4 / 3 * math.pi * np.asarray(R) ** 3
def mstar(M, z, icl=.07, imf=1.): e = np.sqrt(E2(z)); return 1e12 * np.exp(.76 + .85 * np.log(np.asarray(M) * e / 1e14)) / e * (1 + icl) * imf      # Akino et al. 2022, SBC1's rule
# ---------------- tables
def tsv(p):
    h = None; out = []
    for ln in open(p):
        if ln.startswith("#") or not ln.strip(): continue
        q = ln.rstrip("\n").split("\t")
        if h is None: h = [x.strip() for x in q]; continue
        if q[0].strip().isdigit(): out.append(dict(zip(h, [x.strip() for x in q])))
    return out
fl = lambda s: float(s) if s not in ("", None) else np.nan
def load_efeds(fcont=.2):
    B = {r["ID"]: r for r in tsv(os.path.join(EXT, "gpc1", "bahar22_table2.tsv"))}; T1 = {r["ID"]: r for r in tsv(os.path.join(EXT, "gpc1", "bahar22_table1.tsv"))}; o = []
    for c in tsv(os.path.join(EXT, "gpc1", "chiu22_tablec1.tsv")):
        n = c["Name"].lstrip("J"); b = B.get(n)
        if b is None or (c["n_Name"] == "*" and fcont <= .2): continue
        z = fl(b["z"]); o.append(dict(name=n, z=z, R500=fl(b["R500"]) * math.pi / 10800 * DA(z), Mg=fl(b["Mgas500"]) * 1e12, lim=b["l_Mgas500"] == "<", eMg=np.nanmean([fl(b["e_Mgas500"]), fl(b["E_Mgas500"])]) * 1e12 if b["l_Mgas500"] != "<" else np.nan,
            M500=10 ** fl(c["logM500R0.5B"]) / .7, eM=fl(c["e_logM500R0.5B"]), M500draw=10 ** fl(c["logM500R0.5A"]) / .7, M500core=10 ** fl(c["logM500R0.2B"]) / .7, Lbol=fl(b["Lbol500"]) * 1e42, Lbol_lim=b["l_Lbol500"] == "<", Lx=fl(b["Lx500"]) * 1e42, Lx_lim=b["l_Lx500"] == "<",
            T=fl(b["T500"]), eT=np.nanmean([fl(b["e_T500"]), fl(b["E_T500"])]), DET=fl(b["DetLike"]), EXTL=fl(b["ExtLike"]), prof={k: fl(T1[n][k]) for k in ("n0", "rs", "epsilon", "beta", "alpha")} if n in T1 else None))
    return {k: np.array([r[k] for r in o]) for k in o[0] if k != "prof"} | {"prof": [r["prof"] for r in o]}
def load_xxl():
    """the 42 clusters of the record's row (CAG2 S4: Eckert et al. 2016 gas inside r500,MT; Umetsu et al. 2020 NFW masses) with Umetsu's other mass columns and the 100-GC table's luminosities"""
    S4 = json.load(open(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_samples.json")))["S4"]; U = {int(r["XLSSC"]): r for r in tsv(os.path.join(EXT, "cag2", "hscxxl_table2.tsv"))}; X = {int(r["XLSSC"]): r for r in tsv(os.path.join(EXT, "gpc1", "xxl100gc.tsv"))}; o = []
    for c in S4:
        n = int(c["name"].split()[1]); u, x = U[n], X[n]
        o.append(dict(id=n, z=c["z"], rMT=c["r500MT"], Mg=c["Mgas"] * 1e14, eMg=c["e_gas"] * 1e14, M200=fl(u["M200"]) * 1e14, eM200=fl(u["e_M200"]) * 1e14, M200med=fl(u["M200Med"]) * 1e14, c200=fl(u["c200"]), c200med=fl(u["c200Med"]), M500=fl(u["M500"]) * 1e14, eM500=fl(u["e_M500"]) * 1e14, M500med=fl(u["M500Med"]) * 1e14,
            MT=fl(u["M500MT"]) * 1e14, eMTm=fl(u["e_M500MT"]) * 1e14, eMTp=fl(u["E_M500MT"]) * 1e14, T=fl(x["T300kpc"]), eT=np.nanmean([fl(x["e_T300kpc"]), fl(x["E_T300kpc"])]), Tu=fl(u["T300kpc"]), SN=fl(u["S/N"]), Cl=int(u["Cl"]), Lbol=fl(x["Lbol500MT"]) * 1e43, Lx300=fl(x["LXXL300kpc"]) * 1e43, F60=fl(x["F60"])))
    return {k: np.array([r[k] for r in o]) for k in o[0]}
def load_umetsu():
    U = tsv(os.path.join(EXT, "cag2", "hscxxl_table2.tsv")); g = lambda k, f=1.: np.array([fl(r[k]) * f for r in U])
    return dict(id=g("XLSSC").astype(int), z=g("z"), Cl=g("Cl").astype(int), T=g("T300kpc"), M200=g("M200", 1e14), eM200=g("e_M200", 1e14), M200med=g("M200Med", 1e14), c200=g("c200"), c200med=g("c200Med"), M500=g("M500", 1e14), eM500=g("e_M500", 1e14), MT=g("M500MT", 1e14), SN=g("S/N"), SNq=g("SNRq"))
def nfw_frac(x, c): m = lambda y: np.log(1 + y) - y / (1 + y); return m(x * c) / m(c)                       # M(< x r_D) / M_D
# ---------------- form B: CAG2's and CAG5's own code with GLC3's outer gas, as in the rows JCF1 uses
def ro(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; a = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = a; return ns
class FormB:
    def __init__(s, cag5=False):
        import contextlib, io
        g3 = os.path.join(UP, "GLC3_where_the_gas_went"); sys.path.insert(0, g3); import glc3_gas as GG; sys.path.pop(0); an = json.load(open(os.path.join(g3, "glc3_anchors.json")))["anchors"]["primary"]
        with contextlib.redirect_stdout(io.StringIO()):
            s.D2 = ro(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_grade.py"), "RES = dict(tag=TAG, sets={}, checks={})", "cag2_ro")
            GG.install(s.D2["NS"], dict(mode="M1", anch=an))
            if cag5:
                p = os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py"); s.D5 = ro(p, "RES = dict(tag=TAG, checks=CHK)", "cag5_ro"); t = open(p).read(); exec(compile(t[t.index("MPIV = "):t.index('P("\\n== E1 eFEDS')], "cag5_defs", "exec"), s.D5); GG.install(s.D5["NS"], dict(mode="M1", anch=an))
    def mass(s, Mg, Rg, z, fstar, h, r=None, foot="canonical"):
        """M_B(< r) in M_sun (papers' frame) from the gas mass Mg (M_sun) inside Rg (Mpc); r defaults to Rg"""
        return s.D2["m3d"](s.D2["formb"](Mg / 1e14, Rg, Rg, z, fstar, h, foot), "B", Rg if r is None else r) * 1e14
