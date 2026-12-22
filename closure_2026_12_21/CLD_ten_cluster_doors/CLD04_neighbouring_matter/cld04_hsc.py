#!/usr/bin/env python3
"""CLD04 HSC rows (PLAN.md, e072bfd09f): form B with GLC3's measured outskirts gas (the rows JCF1 uses) and standard cosmology, each with no neighbours' term, the summed term and the exclusion.
    python3 -I cld04_hsc.py off   -> checks with the term off only (KA2)          python3 -I cld04_hsc.py 0.672|0.686 -> hsc_<h>.json, per-cluster profiles to scratch for the second route
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(D21); UP = os.path.join(REPO, "closure_2026_11_19"); SCR = os.environ.get("CLD04_SCRATCH", "/tmp/cld04")
sys.path.insert(0, HERE); import cld04_term as CT; sys.path.pop(0)
sys.path.insert(0, os.path.join(UP, "GLC3_where_the_gas_went")); import glc3_gas as GG; sys.path.pop(0)
def ro(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; a = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = a; return ns
N = ro(os.path.join(D21, "MIC1_measured_inputs_clusters", "mic1_hsc.py"), "use = [c for c in", "mic1_ro"); E, I = N["E"], N["I"]; NS, NZ, F = E["NS"], E["NZ"], E["F"]; BINS = N["BINS"]; RG = NS["RG"]; RM = E["RM"]; MSUN, KG, MPC = E["MSUN_"], E["KG"], NS["MPC"]
AN = json.load(open(os.path.join(UP, "GLC3_where_the_gas_went", "glc3_anchors.json")))["anchors"]; ORIG = NS["_gc2_ext"]
from colossus.halo import profile_nfw, concentration, mass_defs
FG = 0.90 * 0.157; lgF, slope = I.GAS["G0"]; RMAX = float(RG[-1])
def project(M_kg): rho = np.gradient(M_kg, RM) / (4 * np.pi * RM ** 2); S = NS["project_floor"](rho); return NS["dsig_from_sig"](S) / KG, S / KG
def unif(R, rb): """Delta Sigma of a uniform sphere of the mean density cut at RMAX (an artefact of the finite grid)"""; a = RMAX; return rb * ((4 / 3) * (a ** 3 - (a * a - R * R) ** 1.5) / R ** 2 - 2 * np.sqrt(a * a - R * R)) / 1e12
_P = {}
def formb(c, h, foot, gas):
    """total cumulative profile of form B for one HSC cluster (ESH1's formb_full body), R200, turnaround, distance factor"""
    k = (c["name"], h, foot, gas)
    if k not in _P:
        z = c["cat_z"]; q = F.qd(z, h); mg0 = c["MGAS500"] * 1e11 * 10 ** 0.005; fs = I.fstar(c["MGAS500"] * 1e11, c["M500cat"] * 1e13, z, "S1", lgF[c["tercile_like"]]); mg = mg0 * q ** 2.5
        if gas == "M1": GG.install(NS, dict(mode="M1", anch=AN["primary"]))
        else: NS["_gc2_ext"] = ORIG
        NS["FSTAR_INJ"] = fs; Mb, Mbt = NS["_gc2_ext"](mg, c["R500_kpc"] / 1e3 * q, z, mg * MSUN * (1 + fs) * 3.0); rta = NS["r_ta_com"](Mbt) / (1 + z); pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=c["R500_kpc"] / 1e3 * q)
        M = Mb + NZ["zn1_fn"](foot, "A_c2b_refit", pp, z)(RM); R2 = NZ["zn1_m200_fs"](Mb, z)[1]; _P[k] = dict(M=M, z=z, q=q, rta=rta / MPC, R200=R2 / MPC, ds=None)
    return _P[k]
IL = E["interp_log"]; ROWS = {}
def fB(h, foot, gas, treat, T):
    def fn(c, r):
        p = formb(c, h, foot, gas); q, z = p["q"], p["z"]
        if p["ds"] is None: p["ds"], p["sg"] = project(p["M"])
        ds, sg = p["ds"], p["sg"]; R = q * r
        if treat == "off": DS = IL(NS["RF"], ds, R)
        else:
            M2, _ = T.m200m(RG, p["M"] / MSUN, z); b = T.b(M2, z); ROWS[c["name"]] = dict(z=z, lgM200m=math.log10(M2), b=b, R200=p["R200"], rta=p["rta"])
            if treat == "sum": DS = IL(NS["RF"], ds, R) + T.ds(R, z, b)
            else: DS = IL(NS["RF"], project(p["M"] + T.madd(RG, p["M"] / MSUN, z, b, p["R200"], p["rta"]) * MSUN)[0], R)
        return q * DS / (1 - c["Lz"] * q * IL(NS["RF"], sg, R))
    return fn
def rival(h, treat, T):
    """JCF1's `shear` (own distances, q = 0.7 / h) with the neighbours' term none / sum / max(NFW, linear)"""
    q = 0.7 / h; fs = N["fs_of"]("S1", lgF)
    def fn(c, r):
        z = c["cat_z"]; mg = c["MGAS500"] * 1e11 * 10 ** lgF[c["tercile_like"]] * q ** 2.5; Mh = (mg + mg * fs(c)) / FG * h; T.use(); cc = concentration.concentration(Mh, "500c", z, model="diemer19"); p = profile_nfw.NFWProfile(M=Mh, c=cc, z=z, mdef="500c"); R = q * np.asarray(r)
        ds = p.deltaSigma(R * 1e3 * h) * h * 1e-6; sg = p.surfaceDensity(R * 1e3 * h) * h * 1e-6
        if treat != "none":
            M2 = mass_defs.changeMassDefinition(Mh, cc, z, "500c", "200m")[0] / h; b = T.b(M2, z)
            if treat == "sum": ds = ds + T.ds(R, z, b)
            else: rh = p.density(RG * 1e3 * h) * h * h * 1e9; ad = np.maximum(rh, T.lin(RG, z, b)) - rh; S = NS["project_floor"](ad * MSUN / MPC ** 3); ds = ds + np.interp(np.log(R), np.log(NS["RF"]), NS["dsig_from_sig"](S) / KG) - unif(R, T.rhom(z))
        return q * ds / (1 - c["Lz"] * q * sg)
    return fn
def grade(fn):
    gs = [E["grade"](*E["dset"](b), E["stack"](E["ZB"][b], E["dset"](b)[0], fn)) for b in BINS]; o = {}
    for lab in ("out", "anc"): v = np.array([g[lab]["L"] for g in gs]); s = np.array([g[lab]["sL"] for g in gs]); w = 1 / s ** 2; o[lab] = [float((w * v).sum() / w.sum()), float(1 / math.sqrt(w.sum()))]; o[lab + " bins"] = [[float(a), float(e)] for a, e in zip(v, s)]
    return o
if __name__ == "__main__":
    G3 = json.load(open(os.path.join(UP, "GLC3_where_the_gas_went", "glc3_results.json")))["H"]
    if sys.argv[1] == "off":
        d = 0; e = 0
        for h in (.672, .686):
            T = CT.Term(h)
            for ft in ("canonical", "alt"): g = grade(fB(h, ft, "M1", "off", T)); s = G3[f"R2M1|primary|{ft}|{h}"]; d = max(d, abs(g["out"][0] - s["L"]), abs(g["anc"][0] - s["Lanc"])); print(ft, h, "outer", round(g["out"][0], 5), "stored", round(s["L"], 5), "inner", round(g["anc"][0], 5), "stored", round(s["Lanc"], 5), flush=True)
            g = grade(rival(h, "sum", T)); s = json.load(open(os.path.join(D21, "JCF1_joint_cluster_fit", "cache", f"rival_hsc_{h}_own.json")))["base"]; e = max(e, *(abs(g[k][0] - s[k][0]) for k in ("out", "anc"))); print("rival", h, g["out"][0], s["out"][0])
        print(f"KA2 HSC, term off: form B against GLC3's stored rows {d:.1e}; the rival (sum) against JCF1's stored rows {e:.1e}: {'PASS' if max(d, e) < 1e-6 else 'FAIL'}"); json.dump(dict(formb=d, rival=e), open(os.path.join(HERE, "hsc_off.json"), "w")); sys.exit(0)
    h = float(sys.argv[1]); T = CT.Term(h); O = {}
    for ft in ("canonical", "alt"):
        for tr in ("off", "sum", "excl"): O[f"formb|{ft}|{tr}"] = grade(fB(h, ft, "M1", tr, T))
    O["clusters"] = {k: dict(v) for k, v in ROWS.items()}
    O["formb|canonical|sum x5"] = grade(fB(h, "canonical", "M1", "sum", CT.Term(h, mult=5.0))); O["formb|canonical|excl x5"] = grade(fB(h, "canonical", "M1", "excl", CT.Term(h, mult=5.0)))
    O["formb|canonical|sum, sigma8 0.826"] = grade(fB(h, "canonical", "M1", "sum", CT.Term(h, sigma8=.826))); O["formb|canonical|sum, DR6's bias"] = grade(fB(h, "canonical", "M1", "sum", CT.Term(h, bias="pbs")))
    for tr in ("off", "sum"): O[f"formb|canonical|{tr}, record gas"] = grade(fB(h, "canonical", "rec", tr, T))
    for tr in ("none", "sum", "excl"): O[f"lcdm|{tr}"] = grade(rival(h, tr, T))
    for k, v in O.items():
        if k != "clusters": print(f"{h} {k:42s} outer {v['out'][0]:+.4f} +- {v['out'][1]:.4f}   0.5-1.4 {v['anc'][0]:+.4f} +- {v['anc'][1]:.4f}   outer by z " + " ".join(f"{a:+.3f}" for a, _ in v["out bins"]), flush=True)
    json.dump(O, open(os.path.join(HERE, f"hsc_{h}.json"), "w"), indent=1); np.savez(os.path.join(SCR, f"hsc_prof_{h}.npz"), r=RG, name=[k[0] for k in _P if k[1] == h and k[2] == "canonical" and k[3] == "M1"], M=np.array([v["M"] / MSUN for k, v in _P.items() if k[1] == h and k[2] == "canonical" and k[3] == "M1"]), z=[v["z"] for k, v in _P.items() if k[1] == h and k[2] == "canonical" and k[3] == "M1"], q=[v["q"] for k, v in _P.items() if k[1] == h and k[2] == "canonical" and k[3] == "M1"])
