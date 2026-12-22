#!/usr/bin/env python3
"""CSW: every non-KiDS sample predicted on each side of the switch (csw_rule.py), cluster by cluster. Graders exec'd read only, stars and gas as CFF1's
cff1_tables.py.   python3 -B csw_rows.py HSC | LoCuSS | CCCP | CLASH | XXL | S5   -> rows/<part>.json. Adopts nothing. kappa = 1/2 FITTED."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UPD = os.path.dirname(HERE); REPO = os.path.dirname(UPD); UP = os.path.join(REPO, "closure_2026_11_19"); PART = sys.argv[1]
def ro_exec(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; argv = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = argv; return ns
sys.path.insert(0, os.path.join(UPD, "MIC1_measured_inputs_clusters")); import mic1_inputs as I; sys.path.pop(0); ST = I.ST
SURF = json.load(open(os.path.join(HERE, "csw_surf.json"))); RULE = open(os.path.join(HERE, "csw_rule.py")).read(); HS = (0.672, 0.686); FEET = ("canonical", "alt"); SIDES = ("ref", "r6", "law", "twin"); O = {}
def hook(NZ): NZ.update(math=math, np=np, json=json, CSW=dict(side="ref", surf=SURF)); exec(compile(RULE, "csw_rule", "exec"), NZ); return NZ
def last(NZ): e = [q for q in NZ["CSW_LOG"]]; NZ["CSW_LOG"].clear(); return {k: v for k, v in e[-1].items() if k != "g"} if e else None
if PART == "HSC":
    E = ro_exec(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_grade.py"), "RES = dict(tag=TAG", "esh1_ro"); NZ = hook(E["NZ"]); lgF, slope = I.GAS["G0"]; E["NS"]["GC2_SLOPE"] = slope
    for t in range(3): E["GASD"][f"T{t}"] = lgF[t] - 0.005
    for h in HS:
        for ft in FEET:
            for sd in SIDES:
                NZ["CSW"]["side"] = sd; E["_FB"].clear()
                for b in ("H_z1", "H_z2", "H_z3"):
                    R, d, s = E["dset"](b); q = {k: [] for k in ("W", "Lz", "D", "S", "info")}
                    for c in [c for c in E["ZB"][b] if c["name"] not in E["NOGAS"]]:
                        fs = I.fstar(c["MGAS500"] * 1e11, c["M500cat"] * 1e13, c["cat_z"], "S1", lgF[c["tercile_like"]]); NZ["CSW_LOG"].clear(); Rp, o, qq = E["formb_cl"](c, fs, h, False, ft, f"T{c['tercile_like']}")
                        for k, w in zip(q, (c["W"], c["Lz"], (qq * E["interp_log"](Rp, o["B"][0], qq * R)).tolist(), (qq * E["interp_log"](Rp, o["B"][1], qq * R)).tolist(), last(NZ))): q[k].append(w)
                    O[f"{h}|{ft}|{sd}|{b}"] = dict(q, R=R.tolist(), d=d.tolist(), s=s.tolist())
elif PART in ("LoCuSS", "CCCP", "CLASH", "XXL"):
    D = ro_exec(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_grade.py"), "RES = dict(tag=TAG, sets={}, checks={})", "cag2_ro"); NZ = hook(D["NZ"]); sn = {"LoCuSS": "S1", "CCCP": "S2", "CLASH": "S3", "XXL": "S4"}[PART]
    def fs_c2(sn, c, mode=None, fs=None):
        ms = lambda M: ST.mstar_a22(M, c["z"], 0.07, 1.0)
        if sn == "S1": return None if c.get("LK") is None else 0.75 * c["LK"] * 1e12 * 1.07 / (c["Mgas"] * 1e14)
        if sn == "S2": return ms(c["M_lens"] * 1e14) / (c["Mgas"] * 1e14)
        if sn == "S3": return ms(c["M500_U16"] * 1e14) / (c["Mgas2500"] * D["shape_ratio"](c["r2500X"], c["r500X"]) * 1e14)
        return ms(c["M500MT"] * 1e14) / (c["Mgas"] * 1e14)
    D["fstar_of"] = fs_c2; cls = D[sn]; F = [fs_c2(sn, c) for c in cls]; med = float(np.median([f for f in F if f is not None])); F = [med if f is None else f for f in F]
    sp = [D["spec_of"](sn, c) for c in cls]; O["ML"] = [q["ML"] for q in sp]; O["spec"] = [{k: v for k, v in q.items() if isinstance(v, (int, float, str))} for q in sp]; O["z"] = [c["z"] for c in cls]; O["name"] = [str(c["name"]) for c in cls]
    for h in HS:
        for ft in FEET:
            for sd in SIDES:
                NZ["CSW"]["side"] = sd; D["_C"].clear(); p, inf = [], []
                for c, f in zip(cls, F): NZ["CSW_LOG"].clear(); p.append(D["predict"](sn, c, "B", f, h, ft)); inf.append(last(NZ))
                O[f"{h}|{ft}|{sd}"] = dict(P=p, info=inf)
else:
    p5 = os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py"); D = ro_exec(p5, "RES = dict(tag=TAG, checks=CHK)", "cag5_ro"); t5 = open(p5).read(); NZ = hook(D["NZ"])
    for a, b in (("MPIV = ", 'P("\\n== E1 eFEDS'), ("def s1_eval", "S1R = {}")): exec(compile(t5[t5.index(a):t5.index(b)], "cag5_ro_defs", "exec"), D)
    SP = json.load(open(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_spt.json"))); S5 = []
    for n in SP["matched"]:
        s, c = SP["schrabback"][n], SP["chiu2018"][n]; tab = "T7" if "T7" in s else "T9"
        S5.append(dict(name=n, z=c["z"], M500SZ=c["M500"], MICM=c["MICM"], Mstar=c["Mstar"], R500_arcmin=c["R500_arcmin"], tab=tab, MWL=s[tab]["M500"] * 1e14, sMWL=s[tab]["sM500"] * 1e14, MWL_T8=None, B=(0.5, 1.5) if tab == "T7" else (0.5, 0.9)))
    MR = float(np.median([c["Mstar"] / c["MICM"] for c in S5 if c["Mstar"]])); G0 = D["G0"]; O["ML"] = [D["data_mass"](c) for c in S5]
    def clear():
        for k in ("_C", "_FB", "_CB"):
            if isinstance(D.get(k), dict): D[k].clear()
    for h in HS:
        for ft in FEET:
            for sd in SIDES:
                NZ["CSW"]["side"] = sd; clear(); p, inf = [], []
                for c in S5: NZ["CSW_LOG"].clear(); p.append(D["s1_eval"](c, ((c["Mstar"] / c["MICM"]) if c["Mstar"] else MR) * 1.07, h, ft)["B"]); inf.append(last(NZ))
                O[f"{h}|{ft}|{sd}|SPT"] = dict(P=p, info=inf)
                for M in (2e14, 5e13):
                    mg = D["Mg_rel"](M, 0.35, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"]); fs = ST.mstar_a22(M, 0.35, 0.07, 1.0) / mg; clear(); L = D["e1_cell"](M, 0.35, fs, h, ft)["B"]["L"]
                    clear(); NZ["CSW_LOG"].clear(); D["formb_band"](mg, D["r500"](M, 0.35), 0.35, fs, h, D["BE1"], ft); O[f"{h}|{ft}|{sd}|eFEDS_{M:.0e}"] = dict(L=L, info=last(NZ))
os.makedirs(os.path.join(HERE, "rows"), exist_ok=True); json.dump(O, open(os.path.join(HERE, "rows", f"{PART}.json"), "w"), default=float); print(PART, "done")
