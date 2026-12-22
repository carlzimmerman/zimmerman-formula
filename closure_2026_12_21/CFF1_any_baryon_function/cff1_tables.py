#!/usr/bin/env python3
"""CFF1 tables: what each non-KiDS sample's level becomes under a cold-share multiplier lambda, per cluster, with the baryon mass x the rule reads.
    python3 -I cff1_tables.py HSC | PTD | S5       -> tmp/tab_<part>.json
Graders exec'd read only (ESH1, CAG2, CAG5) with SBC1's measured stars. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); UP = os.path.join(REPO, "closure_2026_11_19"); PART = sys.argv[1]
def ro_exec(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; argv = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = argv; return ns
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_21", "MIC1_measured_inputs_clusters")); import mic1_inputs as I; sys.path.pop(0); ST = I.ST
LGRID = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0]; HS = (0.672, 0.686); O = {"lgrid": LGRID}
class Hook:
    """uniform lambda on one grader's cluster path, recording x = lg baryons inside R2 (same definition as cff1_rule.py)"""
    def __init__(s, NZ): s.NZ, s.o, s.lam, s.x = NZ, NZ["zn1_fn"], 1.0, None; NZ["zn1_fn"] = s
    def __call__(s, foot, tag, pp, z):
        f = s.o(foot, tag, pp, z); M = s.NZ["zn1_m200_fs"](pp["Mb"], z)[0]; s.x = None if M is None else math.log10(M / (1 + s.NZ["NAT_RRAT"]) / s.NZ["MSUNE"]); l = s.lam; return lambda r, f=f, l=l: l * f(r)
if PART == "HSC":
    E = ro_exec(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_grade.py"), "RES = dict(tag=TAG", "esh1_ro"); H = Hook(E["NZ"]); SREC = E["NS"]["GC2_SLOPE"]
    for lab, (lgF, slope) in (("G0", I.GAS["G0"]), ("Gcal", I.GAS["Gcal"]), ("Gdeep", ([0.005 - 0.092] * 3, SREC))):
        E["NS"]["GC2_SLOPE"] = slope; E["_FB"].clear()
        for t in range(3): E["GASD"][f"T{t}"] = lgF[t] - 0.005
        for h in HS:
            for b in ("H_z1", "H_z2", "H_z3"):
                R, d, s = E["dset"](b); use = [c for c in E["ZB"][b] if c["name"] not in E["NOGAS"]]; q = {k: [] for k in ("x", "W", "Lz", "dN", "dC", "sN", "sC")}
                for c in use:
                    fs = I.fstar(c["MGAS500"] * 1e11, c["M500cat"] * 1e13, c["cat_z"], "S1", lgF[c["tercile_like"]]); H.x = None; Rp, o, qq = E["formb_cl"](c, fs, h, False, "canonical", f"T{c['tercile_like']}")
                    v = {l: (qq * E["interp_log"](Rp, o[l][0], qq * R), qq * E["interp_log"](Rp, o[l][1], qq * R)) for l in ("B", "N")}
                    for k, w in zip(("x", "W", "Lz", "dN", "dC", "sN", "sC"), (H.x, c["W"], c["Lz"], v["N"][0], v["B"][0] - v["N"][0], v["N"][1], v["B"][1] - v["N"][1])): q[k].append(w if np.isscalar(w) or w is None else w.tolist())
                O[f"{lab}|{h}|{b}"] = dict(q, R=R.tolist(), d=d.tolist(), s=s.tolist())
elif PART == "PTD":
    D = ro_exec(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_grade.py"), "RES = dict(tag=TAG, sets={}, checks={})", "cag2_ro"); H = Hook(D["NZ"])
    def fs_c2(sn, c, mode, fs):
        ms = lambda M: ST.mstar_a22(M, c["z"], 0.07, 1.0)
        if sn == "S1": return None if c.get("LK") is None else 0.75 * c["LK"] * 1e12 * 1.07 / (c["Mgas"] * 1e14)
        if sn == "S2": return ms(c["M_lens"] * 1e14) / (c["Mgas"] * 1e14)
        if sn == "S3": return ms(c["M500_U16"] * 1e14) / (c["Mgas2500"] * D["shape_ratio"](c["r2500X"], c["r500X"]) * 1e14)
        return ms(c["M500MT"] * 1e14) / (c["Mgas"] * 1e14)
    D["fstar_of"] = fs_c2
    for sn, nm in (("S1", "LoCuSS"), ("S2", "CCCP"), ("S3", "CLASH"), ("S4", "XXL")):
        cls = D[sn]; F = [fs_c2(sn, c, "", 0) for c in cls]; med = float(np.median([f for f in F if f is not None])); F = [med if f is None else f for f in F]
        for h in HS:
            D["_C"].clear(); xs, N, B = [], [], []
            for c, f in zip(cls, F): H.x = None; B.append(D["predict"](sn, c, "B", f, h)); xs.append(H.x); N.append(D["predict"](sn, c, "N", f, h))
            O[f"{nm}|{h}"] = dict(x=xs, N=N, C=[b - n for b, n in zip(B, N)], ML=[D["spec_of"](sn, c)["ML"] for c in cls], z=[c["z"] for c in cls])
else:
    p5 = os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py"); D = ro_exec(p5, "RES = dict(tag=TAG, checks=CHK)", "cag5_ro"); t5 = open(p5).read(); H = Hook(D["NZ"])
    for a, b in (("MPIV = ", 'P("\\n== E1 eFEDS'), ("def s1_eval", "S1R = {}")): exec(compile(t5[t5.index(a):t5.index(b)], "cag5_ro_defs", "exec"), D)
    SP = json.load(open(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_spt.json"))); S5 = []
    for n in SP["matched"]:
        s, c = SP["schrabback"][n], SP["chiu2018"][n]; tab = "T7" if "T7" in s else "T9"
        S5.append(dict(name=n, z=c["z"], M500SZ=c["M500"], MICM=c["MICM"], Mstar=c["Mstar"], R500_arcmin=c["R500_arcmin"], tab=tab, MWL=s[tab]["M500"] * 1e14, sMWL=s[tab]["sM500"] * 1e14, MWL_T8=None, B=(0.5, 1.5) if tab == "T7" else (0.5, 0.9)))
    MEDR = float(np.median([c["Mstar"] / c["MICM"] for c in S5 if c["Mstar"]])); G0 = D["G0"]
    def clear():
        for k in ("_C", "_FB", "_CB"):
            if isinstance(D.get(k), dict): D[k].clear()
    for h in HS:
        T, xs = [], []
        for l in LGRID:
            H.lam = l; clear(); r = []
            for c in S5: H.x = None; r.append(D["s1_eval"](c, ((c["Mstar"] / c["MICM"]) if c["Mstar"] else MEDR) * 1.07, h)["B"]); xs.append(H.x)
            T.append(r)
        O[f"SPT|{h}"] = dict(x=xs[: len(S5)], T=T, ML=[D["data_mass"](c) for c in S5], z=[c["z"] for c in S5])
        for M in (2e14, 5e13):
            z = 0.35; mg = D["Mg_rel"](M, z, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"]); L, sL = [], []
            for l in LGRID: H.lam = l; clear(); H.x = None; c = D["e1_cell"](M, z, ST.mstar_a22(M, z, 0.07, 1.0) / mg, h)["B"]; L.append(c["L"]); sL.append(c["s"])
            H.lam = 1.0; clear(); H.x = None; D["formb_band"](mg, D["r500"](M, z), z, ST.mstar_a22(M, z, 0.07, 1.0) / mg, h, D["BE1"])   # x at the central gas, not at the end of e1_cell's gas scan
            O[f"eFEDS_{M:.0e}|{h}"] = dict(x=H.x, L=L, s=sL)
    print("caches in cag5:", [k for k, v in D.items() if isinstance(v, dict) and k.startswith("_") and k != "__builtins__"])
json.dump(O, open(os.path.join(HERE, "tmp", f"tab_{PART}.json"), "w"), default=float); print(PART, "done", len(O))
