import sys, numpy as np, json
sys.argv = ["sbc.py", "--catalog", sys.argv[1], "--run", "dr4", "--pm", sys.argv[2]]
import sbc
# 1) the script's own frame for the far stars
D = sbc.load(sbc.opt("--catalog"))
ids = [3426477801549061504, 3420667402287247232, 3417754894769666304, 3417599730487412608, 3416381849559992448, 3331015457545715456]
pm = {}
import csv
for r in csv.DictReader(open(sbc.opt("--pm"))): pm[int(r["source_id"])] = r
for s in ids:
    i = int(np.where(D["sid"] == s)[0][0]); r = pm[s]
    for tag, a, b in (("DR3", D["pmra"][i], D["pmdec"][i]), ("DR4", float(r["pmra"]), float(r["pmdec"]))):
        R, phi, z, vR, vphi, vz = sbc.to_cyl(np.array([D["ra"][i]]), np.array([D["dec"][i]]), np.array([D["plx"][i]]), np.array([a]), np.array([b]), np.array([D["rv"][i]]))
        print(f"astropy frame (script's to_cyl): id {s} {tag}: R {R[0]:.2f} vz {vz[0]:+.4f} vR {vR[0]:+.1f} vphi {vphi[0]:+.1f}")
# 2) the bootstrap: how many resamples have a finite scale length
hs = []
orig = sbc.curve
def wrap(*a, **k):
    out = orig(*a, **k); hs.append(out[2]); return out
sbc.curve = wrap
sbc.HERE = "."
sbc.main()
hb = np.array(hs[1:])
print(f"bootstrap resamples: {len(hb)}; scale length finite in {np.isfinite(hb).sum()} (values {np.round(hb[np.isfinite(hb)], 1).tolist()}); infinite in {np.isinf(hb).sum()}")
