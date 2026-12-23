"""SUP2 check (g): rows on disk against the server's own count, ten random cells of NSIDE 64 (seed 7) drawn from the finished blocks. python3 -B sup2_counts.py -> sup2_counts.out. Counts only, no shapes read for signal."""
import os, sys, time, urllib.request, urllib.parse; sys.dont_write_bytecode = True; sys.argv = ["x", "1", "16"]; import numpy as np, sup2_fetch as F; from healpy import ang2pix
fs = sorted(f for f in os.listdir(F.RAW) if f.endswith(".npy") and ".tmp" not in f); rng = np.random.default_rng(7); OUT = []; bad = 0
def P(s): print(s, flush=True); OUT.append(s)
def count(c):
    q = f"SELECT count(*) AS n FROM delve_dr3.decade_shear WHERE nest4096 BETWEEN {c * 4096} AND {c * 4096 + 4095} AND {F.CUT}"
    for k in range(40):
        for u, h in ((F.URL + "?" + urllib.parse.urlencode(dict(sql=q, ofmt="csv")) + "&async=False", {"X-DL-AuthToken": "anonymous.0.0.anon_access"}), ("https://datalab.noirlab.edu/tap/sync?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)), {})):
            try:
                r = urllib.request.urlopen(urllib.request.Request(u, headers=h), timeout=120).read().decode().split()
                if r[0].strip('"').lower() in ("n", "count"): return int(r[1])
            except Exception: pass
        time.sleep(10)
for f in rng.choice(fs, 10, replace=False):
    a, z = map(int, f[:-4].split("_")); c = int(rng.integers(a, z + 1)); d = np.load(os.path.join(F.RAW, f)); n = int((ang2pix(64, d[:, 0] / 1e5, d[:, 1] / 1e5, nest=True, lonlat=True) == c).sum()); s = count(c); ok = s is not None and abs(n - s) <= max(2, .001 * s); bad += not ok; P(f"cell {c}: on disk {n}, server {s} {'ok' if ok else 'DIFFERS'}")
P(f"check (g): {'PASS' if not bad else 'FAIL'} ({10 - bad} of 10; a source within rounding of a cell's edge may change sides)"); open(os.path.join(F.HERE, "sup2_counts.out"), "w").write("\n".join(OUT) + "\n")
