"""OFC2 step 1: the missing forward runs of row P. WGH1's scorer needs the speeds with the push over those without at mu_K 6.3 and 10; it stopped at 3.5.
MGP1's own replay (mgp1_lib.run, project, widths), WGH1's settings: 3.8 Gyr, step 0.004, directions 5 and 5 to 16, weight 0.876 +- 0.127.
OFC2_PAIRS = a folder with MGP1's truepairs.npz for the true sky area (2,680 square degrees, MSS1's masses); it lies outside git, its hash is printed.
3.5 is run again and must agree with what WGH1 stored. This reads no speed of a real pair. python3 -B ofc2_pairs_runs.py -> ofc2_pairs_runs.out, .json
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
import os, sys, json, hashlib, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
os.environ["MGP1_SCRATCH"] = os.environ["OFC2_PAIRS"]; sys.path.insert(0, os.path.join(UP, "MGP1_many_galaxy_pairs"))
import numpy as np
from mgp1_lib import truepairs, run, project, widths, FT
T8, AL, SD = 3.8, 0.876, range(13); ROWS = {"main": {}, "held 3": dict(held=3.), "lag 0.5 Gyr": dict(ton=.5), "back first": dict(back=True), "halos times alpha": dict(al=AL)}; NEW = (3.5, 6.3, 10)
T0 = truepairs(); print("truepairs.npz sha256", hashlib.sha256(open(os.path.join(os.environ["OFC2_PAIRS"], "truepairs.npz"), "rb").read()).hexdigest(), "pairs", len(T0["M1"]))
START = {}
def speeds(foot, nm, mu):
    o = dict(ROWS[nm]); b, al = o.pop("back", False), o.pop("al", 1.); k = (b, al)
    if k not in START:
        T = dict(T0, M1=T0["M1"]*al, M2=T0["M2"]*al, Rv1=T0["Rv1"]*al**(1/3), Rv2=T0["Rv2"]*al**(1/3)); START[k] = run(T, T8, dt=.004, back=True) if b else T
    q = run(START[k], T8, mu=mu, foot=foot, dt=.004, **o); return np.array([widths(project(q, seed=5 if s == 0 else 4+s))[0][0] for s in SD])
Z = np.log(np.load(os.path.join(REPO, "_external_data", "wgh1", "score.npz"))["p"]); out = {}; L = []; w = 0; base = {}; held = {}
for i, f in enumerate(FT):
    for j, nm in enumerate(ROWS):
        k = "back" if nm == "back first" else "alpha" if nm == "halos times alpha" else "plain"
        if k not in base: base[k] = np.log(speeds(f, nm if k != "plain" else "main", None))
        for m in NEW:
            if nm == "held 3" and m in held: v = held[m]                       # a stated held share does not know the footing
            else: v = np.log(speeds(f, nm, m))-base[k]
            if nm == "held 3": held[m] = v
            out[f"{f}|{nm}|{m}"] = v.tolist(); s = ""
            if m == 3.5 and j < 4: d = float(np.abs(v-(Z[i, j, 6]-Z[i, j, 0])).max()); w = max(w, d); s = f"  largest difference from WGH1's stored value {d:.1e}"
            L.append(f"{f:9s} {nm:18s} mu_K {m:4}: speed with the push over without, four rings, published draw " + " ".join(f"{x:.3f}" for x in np.exp(v[0])) + s); print(L[-1], flush=True)
ok = w < 1e-6; L.append(("PASS" if ok else "FAIL")+f": 3.5 per Mpc comes back as WGH1 stored it, largest difference in ln p {w:.1e}"); print(L[-1])
print("information only; adopts nothing; changes no gate word")
json.dump(out, open(HERE+"/ofc2_pairs_runs.json", "w")); sys.exit(not ok)
