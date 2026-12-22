#!/usr/bin/env python3
"""CCF1 ADDENDUM_A1 (0a6f61a9e6), Part A follow-through: the four cooling limits that do fall with redshift (gas inside r_M, Hubble-time clock) put
through Part B's tests (i) to (iv). One redshift per process, then one grading call.
  CCF1_FOOT=<foot> python3 -B ccf1_a1_falling.py z <z> | grade     -> ccf1_a1_falling_<foot>.json / .out. Adopts nothing. kappa = 1/2 FITTED."""
import os, sys, json, math, csv, warnings
warnings.filterwarnings("ignore"); FOOT = os.environ["CCF1_FOOT"]; TMP = os.environ["CCF1_CACHE"]
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
os.environ["HLF1_FOOT"] = FOOT; os.environ.pop("HLF1_MUTATE", None); sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
import ccf1_lib as C
sys.path.insert(0, os.path.join(C.REPO, "closure_2026_11_13", "JNT2_crossing_speed_joint")); import jnt2_common as J
X, XL = C.X, C.XL; K = C.cool1(); a0 = C.A0[FOOT] * 100; ZM = (0.0, 0.1, 0.3, 1.0); ns = lambda Zm: f"r_M Hubble Z{Zm:g}"
V = np.geomspace(20, 3000, 700)
def limit(Zm, z):
    def f(v): c = v * 1e5; r = c * c / a0; return K["tcool"](K["Tof"](c), 3 * c ** 4 / (K["G"] * a0) / (4 * math.pi * r ** 3), Zm) * J.H0 * J.E(z) - 1
    i = np.where(np.array([f(v) for v in V]) <= 0)[0][-1]; return brentq(f, V[i], V[i + 1])
if sys.argv[1] == "z":
    z = float(sys.argv[2]); XL.install(); Z = X.rec(); L = Z["L"]; Z["set_z"](z); Z["CUR"][0] = 0.0; Ps = L["spectra_std"](L["U_std"]())[0]; spec = lambda fn: L["spectra_ta"](L["U_set"](fn)[0])[0]
    PL = spec(lambda hb: Z["layout"](hb, FOOT, mode="L")); PR = spec(C.reference(FOOT, z)); o = {}
    for Zm in ZM: Z["CUR"][0] = 0.0; o[ns(Zm)] = ((1 + (spec(C.exact(FOOT, z, limit(Zm, z))) - PL) / Ps) / (1 + (PR - PL) / Ps)).tolist()
    json.dump(o, open(os.path.join(TMP, f"a1f_{FOOT}_{z:.1f}.json"), "w")); sys.exit(0)
SRC = os.path.join(C.REPO, "closure_2026_11_10", "FRZ1_forest_redistribution_at_z", "frz1_forest.py"); code = open(SRC).read(); N = {"__file__": SRC, "__name__": "frz1_forest_lib"}
exec(compile(code[:code.index('FZ = json.load(open(os.path.join(HERE, "frz1_hm.json")))')], SRC, "exec"), N)
part = {z: json.load(open(os.path.join(TMP, f"a1f_{FOOT}_{z:.1f}.json"))) for z in C.ZB}; JD = os.path.join(C.REPO, "closure_2026_11_13", "JNT2_crossing_speed_joint")
rc = [(r["name"], float(r["z"]), 10 ** float(r["logMbar_Msun"])) for r in csv.DictReader(open(os.path.join(C.REPO, "data_assembly", "rc100_provenance", "rc100_table3_six_fields_paper_values.csv")))]
xc = json.load(open(os.path.join(JD, "jnt2_clusters.json")))["foot"][FOOT]["membership"]["xcop"]; a1 = json.load(open(f"ccf1_a1_{FOOT}.json"))["A"]; OUT = []; RES = dict(lane="CCF1", part="ADDENDUM_A1 falling limits", footing=FOOT, note="Adopts nothing. kappa = 1/2 FITTED.", cases={})
vM = lambda M: (J.G * C.A0[FOOT] * M * J.MSUN) ** 0.25 / 1e3; vl = lambda v, z: vM(v ** 3 * 1e9 / (10 * J.G * J.H0 * J.E(z)) / J.MSUN / 6.41)
for Zm in ZM:
    n = ns(Zm); d = max(abs(limit(Zm, z) / a1[n]["limits"][i] - 1) for i, z in enumerate((0.0, 1.0, 2.2, 3.0, 4.4))); m = N["forest_eval"](N["FD"], N["BGB"], N["Rkz_z"]({str(z): part[z][n] for z in C.ZB}))["dchi2"]
    cold = sum(vl(v["v200"], v["z"]) > limit(Zm, v["z"]) for v in xc.values()); top = max(vl(v["v200"], v["z"]) for v in xc.values()); cov = sum(vM(q[2]) <= limit(Zm, q[1]) for q in rc)
    RES["cases"][n] = dict(against_a1=d, xcop_cold=int(cold), n_xcop=len(xc), fastest_xcop_law_speed=top, rc100_covered=int(cov), matter=m, matter_word="PASS" if m <= 4 else "FAIL", word="CLOSED" if cold < len(xc) or m > 4 else "TO FLUX LEVEL")
    s = f"[{FOOT}] {n}: limit today {limit(Zm, 0.0):.0f}, at z 2.2 {limit(Zm, 2.2):.0f} km/s (agrees with A1 to {d:.0e}); X-COP cold {cold}/{len(xc)} (fastest, law speed {top:.0f}); RC100 covered {cov}; matter level {m:.4g} {RES['cases'][n]['matter_word']} -> {RES['cases'][n]['word']}"; print(s); OUT.append(s)
json.dump(RES, open(f"ccf1_a1_falling_{FOOT}.json", "w"), indent=1, default=float); open(f"ccf1_a1_falling_{FOOT}.out", "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED.\n")
