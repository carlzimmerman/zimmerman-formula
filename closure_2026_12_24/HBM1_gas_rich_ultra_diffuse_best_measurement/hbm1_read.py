"""Print every finished run: 2.5, 50 and 97.5 per cent of each parameter."""
import json, glob, os, hbm1_lib as L
for f in sorted(glob.glob(os.path.join(L.REPO, "_external_data", "hbm1", "run_*.json"))):
    r = json.load(open(f)); print(r["lab"], " ".join(f"{k} {v[2]:+.3f}[{v[0]:+.3f},{v[4]:+.3f}]" for k, v in r["post"].items()), "drift", round(r["diag"]["drift"], 2))
