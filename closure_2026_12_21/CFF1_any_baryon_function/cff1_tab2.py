#!/usr/bin/env python3
"""CFF1 per-cluster tables for either layout (ADDENDUM_A1.md): the cold term of every non-KiDS cluster on a grid of lambda, or at a solution.
    python3 -I cff1_tab2.py LAYOUT PART H [SOL.json]     PART = HSC | LoCuSS | CCCP | CLASH | XXL | S5
Same graders and stars as cff1_tables.py (its text is reused). kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
import numpy as np
LAY, PART, h = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]); SOLF = sys.argv[4] if len(sys.argv) > 4 else None
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "cff1_tables.py")).read(); KIND = "PTD" if PART in ("LoCuSS", "CCCP", "CLASH", "XXL") else PART
sys.argv = ["cff1_tables.py", KIND]; pre = src[:src.index('if PART == "HSC":')]; ns = {"__file__": os.path.join(HERE, "cff1_tables.py"), "__name__": "ro"}; exec(compile(pre, "tables_ro", "exec"), ns)
ro_exec, UP, I, ST = ns["ro_exec"], ns["UP"], ns["I"], ns["ST"]; LG = [0.0, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]; NOD = [round(12.2 + .2 * k, 1) for k in range(13)]
LAM = None if SOLF is None else json.load(open(SOLF))["lam"]
class Hook:
    def __init__(s, NZ): s.NZ, s.o, s.lam, s.x = NZ, NZ["zn1_fn"], 1.0, None; NZ["zn1_fn"] = s
    def __call__(s, foot, tag, pp, z):
        M = s.NZ["zn1_m200_fs"](pp["Mb"], z)[0]; s.x = None if M is None else math.log10(M / (1 + s.NZ["NAT_RRAT"]) / s.NZ["MSUNE"])
        l = s.lam if LAM is None else float(np.interp(NOD[0] if s.x is None else s.x, NOD, LAM))
        if l <= 0: return lambda r: 0.0 * np.asarray(r, float)
        if LAY == 2: return s.o(foot, tag, dict(pp, Mb=pp["Mb"] * l, Mfair=pp["Mfair"] * l, rta=pp["rta"] * l ** (1 / 3)), z)
        f = s.o(foot, tag, pp, z); return lambda r, f=f, l=l: l * f(r)
GRID = LG if LAM is None else [None]; O = {"lgrid": LG}
def setl(H, l): H.lam = 1.0 if l is None else l
if PART == "HSC":
    E = ro_exec(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_grade.py"), "RES = dict(tag=TAG", "esh1_ro"); H = Hook(E["NZ"]); GV = os.environ.get("CFF_HSCGAS", "G0"); lgF, SLP = ([0.005 - 0.092] * 3, E["NS"]["GC2_SLOPE"]) if GV == "Gdeep" else I.GAS[GV]
    if GV != "G0": E["NS"]["GC2_SLOPE"] = SLP; E["_FB"].clear(); [E["GASD"].__setitem__(f"T{q}", lgF[q] - 0.005) for q in range(3)]
    for b in ("H_z1", "H_z2", "H_z3"):
        R, d, s = E["dset"](b); use = [c for c in E["ZB"][b] if c["name"] not in E["NOGAS"]]; T = []
        for l in GRID:
            setl(H, l); E["_FB"].clear(); row = []; xs = []
            for c in use:
                fs = I.fstar(c["MGAS500"] * 1e11, c["M500cat"] * 1e13, c["cat_z"], "S1", lgF[c["tercile_like"]]); H.x = None; Rp, o, q = E["formb_cl"](c, fs, h, False, "canonical", "0" if GV == "G0" else f"T{c['tercile_like']}"); xs.append(H.x); row.append([(q * E["interp_log"](Rp, o["B"][i], q * R)).tolist() for i in (0, 1)])
            T.append(row)
        O[b] = dict(x=xs, W=[c["W"] for c in use], Lz=[c["Lz"] for c in use], R=R.tolist(), d=d.tolist(), s=s.tolist(), T=T)
elif KIND == "PTD":
    D = ro_exec(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_grade.py"), "RES = dict(tag=TAG, sets={}, checks={})", "cag2_ro"); H = Hook(D["NZ"]); a = src.index("    def fs_c2("); b = src.index('    D["fstar_of"] = fs_c2'); exec("\n".join(q[4:] for q in src[a:b].splitlines()), globals())
    sn = dict(LoCuSS="S1", CCCP="S2", CLASH="S3", XXL="S4")[PART]; cls = D[sn]; Fs = [fs_c2(sn, c, "", 0) for c in cls]; med = float(np.median([f for f in Fs if f is not None])); Fs = [med if f is None else f for f in Fs]; T = []
    for l in GRID:
        setl(H, l); D["_C"].clear(); row, xs = [], []
        for c, f in zip(cls, Fs): H.x = None; row.append(D["predict"](sn, c, "B", f, h)); xs.append(H.x)
        T.append(row)
    O[PART] = dict(x=xs, T=T, ML=[D["spec_of"](sn, c)["ML"] for c in cls])
else:
    a = src.index("    p5 = os.path.join"); b = src.index("    for h in HS:\n        T, xs = [], []"); body = "\n".join(q[4:] for q in src[a:b].splitlines()); exec(body, globals())
    setl(H, 1.0); T = []
    for l in GRID:
        setl(H, l); clear(); row, xs = [], []
        for c in S5: H.x = None; row.append(D["s1_eval"](c, ((c["Mstar"] / c["MICM"]) if c["Mstar"] else MEDR) * 1.07, h)["B"]); xs.append(H.x)
        T.append(row)
    O["SPT"] = dict(x=xs, T=T, ML=[D["data_mass"](c) for c in S5])
    for M in (2e14, 5e13):
        z = 0.35; mg = D["Mg_rel"](M, z, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"]); fs = ST.mstar_a22(M, z, 0.07, 1.0) / mg; setl(H, 1.0); clear(); H.x = None; D["formb_band"](mg, D["r500"](M, z), z, fs, h, D["BE1"]); x0 = H.x; L, e = [], []
        for l in GRID:
            if LAM is not None: LAMK, LAM_ = LAM, float(np.interp(x0, NOD, LAM)); globals()["LAM"] = [LAM_] * 13     # the relation is read at its central gas
            else: setl(H, l)
            clear(); c = D["e1_cell"](M, z, fs, h)["B"]; L.append(c["L"]); e.append(c["s"])
            if LAM is not None: globals()["LAM"] = LAMK
        O[f"eFEDS {M:.0e}"] = dict(x=x0, L=L, s=e)
json.dump(O, open(os.path.join(HERE, "tmp", f"t{LAY}_{PART}_{h}{'' if os.environ.get('CFF_HSCGAS', 'G0') == 'G0' else '_' + os.environ['CFF_HSCGAS']}{'' if SOLF is None else '_' + os.path.basename(SOLF)[:-5]}.json"), "w"), default=float); print(LAY, PART, h, "done")
