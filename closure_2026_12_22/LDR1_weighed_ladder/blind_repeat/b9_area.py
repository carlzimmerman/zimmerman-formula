"""area of the catalogue: points thrown on the sky, counts of targets inside a small disc; a point is inside the field if the disc holds at least a fifth of the typical count"""
from b_common import *
from scipy.spatial import cKDTree
c = read_desi(); u = unit(c["RA"], c["DEC"]); T = cKDTree(u); rng = np.random.default_rng(2); n = 200000; lo = np.sin(np.radians(c["DEC"].min() - .5)); hi = np.sin(np.radians(min(c["DEC"].max() + .5, 90.))); s = rng.uniform(lo, hi, n); p = unit(rng.uniform(0, 360, n), np.degrees(np.arcsin(s))); full = 41252.96 * (hi - lo) / 2; out = []
for r in (.08, .12, .18):
    k = T.query_ball_point(p, chord(r * 3600), return_length=True); m = np.median(k[k > 0]); a = [np.mean(k >= f * m) * full for f in (.1, .2, .4)]; t = f"disc {r:.2f} deg: typical count {m:.0f} ({m/np.pi/r/r:.0f} per sq deg), area with at least 0.1, 0.2, 0.4 of it: " + " ".join(f"{x:.0f}" for x in a) + f"; total over mean density inside {len(u)/(k[k >= .2*m].mean()/np.pi/r/r):.0f} sq deg"; print(t, flush=True); out.append(t)
open(os.path.join(CACHE, "b9_area.txt"), "w").write("\n".join(out) + "\n")
