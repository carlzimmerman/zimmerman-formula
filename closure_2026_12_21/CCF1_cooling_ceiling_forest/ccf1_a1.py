#!/usr/bin/env python3
"""CCF1 ADDENDUM_A1 (0a6f61a9e6): Part A, 24 cooling limits against redshift; Part B, the capacity limit at five surfaces: q(z), who is covered, and
the matter-level forest.  CCF1_FOOT=canonical|alt python3 -B ccf1_a1.py -> ccf1_a1_<foot>.json / .out. Adopts nothing. kappa = 1/2 FITTED."""
import os, sys, json, math, csv, warnings
warnings.filterwarnings("ignore"); FOOT = os.environ["CCF1_FOOT"]
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
os.environ["HLF1_FOOT"] = FOOT; os.environ.pop("HLF1_MUTATE", None); sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
import ccf1_lib as C
sys.path.insert(0, os.path.join(C.REPO, "closure_2026_11_13", "JNT2_crossing_speed_joint")); import jnt2_common as J
X, XL = C.X, C.XL; XL.install(); Z = X.rec(); L = Z["L"]; K = C.cool1(); a0 = C.A0[FOOT]; G, MS, KPC = J.G, J.MSUN, 3.0856775814913673e19; Xs = C.XS
OUT = []
def P(*a): s = " ".join(map(str, a)); print(s, flush=True); OUT.append(s)
RES = dict(lane="CCF1", part="ADDENDUM_A1", criteria="0a6f61a9e6", footing=FOOT, note="Adopts nothing. kappa = 1/2 FITTED.", A={}, B={}, KA={})
H = lambda z: J.H0 * J.E(z); rM = lambda M: math.sqrt(G * M * MS / a0) / KPC; vf = lambda M: (G * a0 * M * MS) ** 0.25 / 1e3; mb = lambda v: (v * 1e3) ** 4 / (G * a0) / MS
r200 = lambda M, z: (G * (1 + Xs) * M * MS / (100 * H(z) ** 2)) ** (1 / 3) / KPC
COL = {"R_3": 7, "R_2": 6, "R_fold": 2, "R_ta": 3}; surf = lambda n, M, z: r200(M, z) if n == "r200c" else XL.surf_kpc(FOOT, z, math.log10(M), COL[n])
# ---------------- Part A
ZA = (0.0, 1.0, 2.2, 3.0, 4.4); V = np.geomspace(20, 3000, 700); fall = []
def ratio(v, z, rad, clock, Zm):
    M = mb(v); R = (rM(M) if rad == "r_M" else surf(rad, M, z)) * KPC; T = K["Tof"](v * 1e5); rho = 3 * M * MS / (4 * math.pi * R ** 3) * 1e-3
    return K["tcool"](T, rho, Zm) / (R / (v * 1e3) if clock == "cross" else 1 / H(z))
for rad in ("r_M", "R_3", "r200c"):
    for clock in ("cross", "Hubble"):
        for Zm in (0.0, 0.1, 0.3, 1.0):
            lim = []
            for z in ZA:
                y = np.array([ratio(v, z, rad, clock, Zm) for v in V]) - 1; i = np.where(y <= 0)[0]
                lim.append(None if len(i) == 0 else math.inf if i[-1] == len(V) - 1 else brentq(lambda v: ratio(v, z, rad, clock, Zm) - 1, V[i[-1]], V[i[-1] + 1]))
            key = f"{rad} {clock} Z{Zm:g}"; val = [0.0 if q is None else q for q in lim]
            falls = val[0] > 0 and all(q < 0.95 * val[0] for q in val[2:]); fall += [key] if falls else []; RES["A"][key] = dict(limits=[str(q) if q in (None, math.inf) else q for q in lim], falls=bool(falls))
            P(f"[{FOOT}] A {key:22s} limit km/s at z 0/1/2.2/3/4.4: " + " / ".join("none" if q is None else ">3000" if q == math.inf else f"{q:.0f}" for q in lim) + (" FALLS" if falls else ""))
main = C.ceilings(FOOT)["all"]; d = max(abs(RES["A"][f"r_M cross Z{Zm:g}"]["limits"][0] / main[f"uni x1 Z{Zm:g}"] - 1) for Zm in (0.0, 0.1, 0.3, 1.0)); RES["KA"]["A"] = dict(max_rel=d, pass_=d <= 1e-3)
RES["A_word"] = "NO COOLING LIMIT FALLS" if not fall else "FALLING: " + "; ".join(fall); P(f"[{FOOT}] Part A: {RES['A_word']}; KA-A max rel {d:.1e} {'PASS' if d <= 1e-3 else 'FAIL'}")
# ---------------- Part B: q(z)
def switch(name, z, y): return brentq(lambda l: math.log(surf(name, 10 ** l, z) / (y * rM(10 ** l))), 4, 22)
def q_of(name, z, y=math.sqrt(Xs * (Xs + 1))): return J.vL_kms(10 ** switch(name, z, y), z) / J.vstar_kms(FOOT, z)
ka = max(abs(q_of("r200c", z, 1 + Xs) - 1) for z in C.ZB + [0.0]); RES["KA"]["B"] = dict(max_dev=ka, pass_=ka <= 0.01); P(f"[{FOOT}] KA-B far-field r200c gives q = 1: worst {ka:.1e} {'PASS' if ka <= 0.01 else 'FAIL'}")
rc = [(r["name"], float(r["z"]), 10 ** float(r["logMbar_Msun"])) for r in csv.DictReader(open(os.path.join(C.REPO, "data_assembly", "rc100_provenance", "rc100_table3_six_fields_paper_values.csv")))]
cl = json.load(open(os.path.join(C.REPO, "closure_2026_11_13", "JNT2_crossing_speed_joint", "jnt2_clusters.json")))["foot"][FOOT]["membership"]; sp = json.load(open(os.path.join(C.REPO, "closure_2026_11_13", "JNT2_crossing_speed_joint", "jnt2_rc.json")))["foot"][FOOT]["SPARC"]["vL_max"]
# matter level: JNT2's route
SRC = os.path.join(C.REPO, "closure_2026_11_10", "FRZ1_forest_redistribution_at_z", "frz1_forest.py"); code = open(SRC).read(); N = {"__file__": SRC, "__name__": "frz1_forest_lib"}
exec(compile(code[:code.index('FZ = json.load(open(os.path.join(HERE, "frz1_hm.json")))')], SRC, "exec"), N)
_b = C.below; C.below = lambda hb, ft, z, b: (not Z["F"]["v_vir"](hb) > b[1] * X.vstar(ft, z)) if isinstance(b, tuple) else _b(hb, ft, z, b)
NAMES = ["far-field r200c (v*)", "r200c", "R_3", "R_2", "R_fold", "R_ta"]; Q = {n: {z: 1.0 if n.startswith("far") else q_of(n, z) for z in [0.0, 1.0, 2.0, 2.5] + C.ZB} for n in NAMES}; RT = {n: {} for n in NAMES}
qz = lambda n, z: 1.0 if n.startswith("far") else q_of(n, z)
for z in C.ZB:
    Z["set_z"](z); Z["CUR"][0] = 0.0; Ps = L["spectra_std"](L["U_std"]())[0]; spec = lambda fn: L["spectra_ta"](L["U_set"](fn)[0])[0]
    PL = spec(lambda hb: Z["layout"](hb, FOOT, mode="L")); PR = spec(C.reference(FOOT, z))
    for n in NAMES: RT[n][str(z)] = ((1 + (spec(C.exact(FOOT, z, ("q", Q[n][z]))) - PL) / Ps) / (1 + (PR - PL) / Ps)).tolist()
for n in NAMES:
    m = N["forest_eval"](N["FD"], N["BGB"], N["Rkz_z"](RT[n]))["dchi2"]; up = [q[0] for q in rc if J.vL_kms(q[2], q[1]) > qz(n, q[1]) * J.vstar_kms(FOOT, q[1])]
    sparc = sp <= Q[n][0.0] * J.vstar_kms(FOOT, 0.0); xc = sum(v["v200"] > qz(n, v["z"]) * J.vstar_kms(FOOT, v["z"]) for v in cl["xcop"].values()); gr = sum(v["v200"] > qz(n, v["z"]) * J.vstar_kms(FOOT, v["z"]) for v in cl["groups"].values())
    RES["B"][n] = dict(q={str(k): v for k, v in Q[n].items()}, switch_kms_z0=Q[n][0.0] * J.vstar_kms(FOOT, 0.0), sparc_on_law=bool(sparc), xcop_cold=int(xc), n_xcop=len(cl["xcop"]), groups_cold=int(gr), rc100_covered=100 - len(up), rc100_missed=up, matter=m, matter_word="PASS" if m <= 4 else "FAIL",
                       goes_to_flux=bool(sparc and xc == len(cl["xcop"]) and 100 - len(up) > {"canonical": 90, "alt": 98}[FOOT]))
    r = RES["B"][n]; P(f"[{FOOT}] B {n:21s} q at z 0/1/2.2/3/4.4 " + "/".join(f"{Q[n][z]:.3f}" for z in ZA) + f"; switch today {r['switch_kms_z0']:.0f} km/s; SPARC on law {sparc}; X-COP cold {xc}/{r['n_xcop']}; groups cold {gr}/20; RC100 covered {r['rc100_covered']}; matter level {m:.3f} {r['matter_word']}; to flux level: {r['goes_to_flux']}")
b0 = RES["B"][NAMES[0]]; w = {"canonical": (2.8721, 90), "alt": (6.3684, 98)}[FOOT]; ok = abs(b0["matter"] / w[0] - 1) <= 0.01 and b0["rc100_covered"] == w[1]; RES["KA"]["C"] = dict(pass_=bool(ok)); P(f"[{FOOT}] KA-C: {'PASS' if ok else 'FAIL'}")
json.dump(RES, open(f"ccf1_a1_{FOOT}.json", "w"), indent=1, default=float); open(f"ccf1_a1_{FOOT}.out", "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED.\n")
