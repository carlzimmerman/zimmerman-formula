#!/usr/bin/env python3
"""XKP1 step 5, G13a: RTG13's grader text (closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_grade.py, read-only, executed
here with this folder as its HERE), with ONE added substitution passed through ZN1's XFILE: the cluster chain's cold share
NAT_RRAT (the native background's (Omega_m - Omega_b)/Omega_b = 5.2715, NOT 5.41) is overwritten by XKP1_X right after its
definition, so every downstream use (XH1's Mfair, FC1's cold fraction, ZN1's fair-share R200 and native profile) sees it.
Omega_m and h of the native background are left as they are (a share-only regrade).
Jobs: CTRL_<fs>  XKP1_X = the native value: must reproduce RTG13's BASE cells to 1e-6 (control)
      TIE_<fs>   XKP1_X = 16/3
      MUT_<fs>   XKP1_X = 12 (MUTATE, kappa = 1/3)
fs in {0.034, 0.0615}. Outputs in this folder only (cache_g13a/). kappa = 1/2 and 5.41 FITTED; adopts nothing."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
RT = os.path.join(REPO, "closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_grade.py")
NAT = (0.2976016 - 0.0223081 / 0.6856427 ** 2) / (0.0223081 / 0.6856427 ** 2)
XS = {"CTRL": repr(NAT), "TIE": repr(16 / 3), "MUT": repr(12.0)}
src = open(RT).read(); K = src.rindex('if __name__ == "__main__":')
NS = {"__file__": os.path.join(HERE, "rtg13_grade_xkp1_exec.py"), "__name__": "rtg13_lib"}
exec(compile(src[:K], RT, "exec"), NS)
NS["CJ"] = os.path.join(HERE, "cache_g13a"); os.makedirs(NS["CJ"], exist_ok=True)
OVR = ('sub("NAT_RRAT = (NAT_OM - NAT_OB) / NAT_OB\\n", "NAT_RRAT = (NAT_OM - NAT_OB) / NAT_OB\\n'
       'NAT_RRAT = float(os.environ[\'XKP1_X\'])\\n")\n')
_gas0 = NS["gasfile"]
NS["gasfile"] = lambda name: _gas0(name) + OVR
REF = {}     # RTG13's committed BASE cells at full precision (its cache_jobs JSON)
for fs in ("0.034", "0.0615"):
    J = json.load(open(os.path.join(os.path.dirname(RT), "cache_jobs", f"BASE_{fs}.json")))
    for ft in NS["FEET2"]: REF[(fs, ft)] = {h: J["cells"][ft][h]["G-OUT-M3"]["Z"] for h in NS["HH"]}
LOG = []
def P(s): print(s, flush=True); LOG.append(s)
want = sys.argv[1:] or [f"{t}_{fs}" for t in ("CTRL", "TIE") for fs in ("0.034", "0.0615")]
res = {}
for j in want:
    t, fs = j.split("_"); gas = "BASE"
    if "-" in t: t, gas = t.split("-")          # e.g. TIE-GASP_0.034: RTG13's gas-scale carrier jobs under the tie
    os.environ["XKP1_X"] = XS[t]; t0 = time.time()
    f = os.path.join(NS["CJ"], f"{j}.json")
    if os.path.exists(f): O = json.load(open(f))
    else:
        R = NS["run"](fs, "fs", NS["gasfile"](gas), NS["SH"])
        O = dict(X=float(XS[t]), gas=NS["GASX"][gas], fs=fs, cells={ft: NS["cellsf"](R, ft) for ft in NS["FEET2"]},
                 xcop={ft: {k_: R["footings"][ft][k_] for k_ in ("mean", "rms")} for ft in NS["FEET2"]})
        json.dump(O, open(f, "w"), default=float)
    res[j] = O
    for ft in NS["FEET2"]:
        c = O["cells"][ft]; ref = REF.get((fs, ft), {})
        s = " ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} (pred {c[h]['G-OUT-M3']['pred']:.4f}; RTG13 BASE {ref.get(h, float('nan')):+.3f},"
                     f" dZ {c[h]['G-OUT-M3']['Z'] - ref.get(h, float('nan')):+.3f})" for h in NS["HH"])
        P(f"{j} X {float(XS[t]):.4f} {ft}: {s} [{time.time() - t0:.0f} s]")
ok = all(abs(res[j]["cells"][ft][h]["G-OUT-M3"]["Z"] - REF[(res[j]["fs"], ft)][h]) < 1e-6
         for j in res if j.startswith("CTRL") for ft in NS["FEET2"] for h in NS["HH"])
P(f"CONTROL (native share reproduces RTG13 BASE to 1e-6): {'PASS' if ok else 'FAIL'}")
json.dump(dict(log=LOG, control_pass=ok, native_share=NAT), open(os.path.join(HERE, "xkp1_g13a.json"), "w"), indent=1)
sys.exit(0 if ok else 1)
