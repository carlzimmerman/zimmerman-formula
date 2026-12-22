#!/usr/bin/env python3
"""CCF1 after the numbers were seen (post hoc, sets no word): how far does the matter-level score rest on halo counts and concentrations fitted to
LCDM simulations (FRZ1's Tinker 2008 / 2010, Duffy 2008)? Same route as ccf1_matter.py with counts from Press-Schechter + Mo-White (analytic, no simulation fit)
and concentrations x 0.7 / 1.3. The starting power spectrum is still the CMB-fitted linear one. CCF1_FOOT=.. CCF1_MF=tinker_z|ps CCF1_CF=1.0 python3 -B ccf1_nolcdm.py
-> nolcdm/<foot>_<mf>_<cf>.json. Adopts nothing."""
import os, sys, json, warnings
warnings.filterwarnings("ignore")
FOOT = os.environ.get("CCF1_FOOT", "canonical"); assert FOOT in ("canonical", "alt")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
os.environ["HLF1_FOOT"] = FOOT; os.environ.pop("HLF1_MUTATE", None); sys.dont_write_bytecode = True
import numpy as np
import ccf1_lib as C
MF, CF = os.environ.get("CCF1_MF", "ps"), float(os.environ.get("CCF1_CF", "1.0"))
X, XL = C.X, C.XL; XL.install(); Z = X.rec(); L = Z["L"]; layout, CUR, KK = Z["layout"], Z["CUR"], Z["KK"]
SRC = os.path.join(C.REPO, "closure_2026_11_10", "FRZ1_forest_redistribution_at_z", "frz1_forest.py"); code = open(SRC).read()
N = {"__file__": SRC, "__name__": "frz1_forest_lib"}; exec(compile(code[:code.index('FZ = json.load(open(os.path.join(HERE, "frz1_hm.json")))')], SRC, "exec"), N)
OUT = []
def P(*a): s = " ".join(map(str, a)); print(s, flush=True); OUT.append(s)
STORED = json.load(open(os.path.join(C.REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface", f"xj1_matter3_{FOOT}.json")))["cases"]["Ec3"]["dchi2"]
CASES = ["Ec3", "CC", "CL", "NULL"]; R = {nm: {} for nm in CASES}
for z in C.ZB:
    Z["set_z"](z, mf=MF, cfac=CF); CUR[0] = 0.0
    Pstd = L["spectra_std"](L["U_std"]())[0]; spec = lambda fn: L["spectra_ta"](L["U_set"](fn)[0])[0]
    PL = spec(lambda hb: layout(hb, FOOT, mode="L")); ref = {"R": spec(C.reference(FOOT, z))}
    for nm in CASES:
        PS = spec(C.make(nm, FOOT, z)); CUR[0] = 0.0; PR = ref[C.REF.get(nm, "R")]
        R[nm][str(z)] = ((1 + (PS - PL) / Pstd) / (1 + (PR - PL) / Pstd)).tolist()
RES = dict(lane="CCF1", part="matter level", footing=FOOT, criteria="b6ecbb1d02", gate=4.0, note="Adopts nothing. kappa = 1/2 FITTED.", cases={})
for nm in CASES:
    RZ = N["Rkz_z"](R[nm]); r = N["forest_eval"](N["FD"], N["BGB"], RZ); at = lambda zz: [float(np.interp(k, KK, R[nm][zz])) for k in (1.0, 3.0, 5.0, 10.0)]
    RES["cases"][nm] = dict(dchi2=r["dchi2"], word="PASS" if r["dchi2"] <= 4 else "FAIL", r_min=r["r_min"], r_max=r["r_max"], per_z=N["perz"](RZ), ratio_k1_3_5_10={q: at(q) for q in ("2.2", "3.0", "4.4")})
    P(f"[{FOOT}] {nm:4s}: Delta chi^2 {r['dchi2']:10.4f} (1D ratio {r['r_min']:.5f}-{r['r_max']:.5f}) -> {RES['cases'][nm]['word']}; power ratio at k 1/3/5/10, z 2.2 " + "/".join(f"{x:.4f}" for x in at("2.2")) + ", z 4.4 " + "/".join(f"{x:.4f}" for x in at("4.4")))
RES.update(mf=MF, cfac=CF, stored_Ec3=STORED, null_ok=abs(RES["cases"]["NULL"]["dchi2"]) < 1e-12)
os.makedirs(os.path.join(C.HERE if hasattr(C, "HERE") else os.path.dirname(os.path.abspath(__file__)), "nolcdm"), exist_ok=True); json.dump(RES, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "nolcdm", f"{FOOT}_{MF}_{CF:g}.json"), "w"), indent=1, default=float)
