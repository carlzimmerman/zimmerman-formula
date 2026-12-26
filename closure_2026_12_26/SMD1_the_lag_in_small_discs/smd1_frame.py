"""SMD1, after the fact: how far the WALLABY distances move when the speed is taken in the frame of the Local Group (Karachentsev & Makarov 1996: 316 km/s towards l 93, b -4). No slope is computed.
python3 -B smd1_frame.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"""
import csv, os, math
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); L = H + "/"; X = os.path.join(H, "..", "..", "..", "_external_data", "wallaby_dr2") + "/"
csv.field_size_limit(10**9)
S = {r["name"]: r for r in csv.DictReader(open(X + "wallaby_dr2_source_catalogue.csv"))}; D = {r["name"]: r for r in csv.DictReader(open(L + "smd1_discs.csv"))}; T = list(csv.DictReader(open(L + "smd1_targets.csv")))
def lb(a, d):
    a, d = np.radians(a), np.radians(d); p, q, l0 = np.radians(192.85948), np.radians(27.12825), np.radians(122.93192)
    b = np.arcsin(np.sin(d) * np.sin(q) + np.cos(d) * np.cos(q) * np.cos(a - p)); l = l0 - np.arctan2(np.cos(d) * np.sin(a - p), np.sin(d) * np.cos(q) - np.cos(d) * np.sin(q) * np.cos(a - p)); return l, b
R = []
for t in T:
    if t["name"] not in D: continue
    s, d = S[t["name"]], D[t["name"]]; z = 1420.40575177e6 / float(s["freq"]) - 1; v = 299792.458 * z; l, b = lb(float(t["ra"]), float(t["dec"])); l2, b2 = np.radians(93.), np.radians(-4.)
    c = 316 * (np.sin(b) * np.sin(b2) + np.cos(b) * np.cos(b2) * np.cos(l - l2)); R.append((float(d["D"]), v, c, float(d["log_m"]), float(d["log_gas_over_stars"]), t["name"][8:], float(s["dist_h"])))
R.sort(); print("table distance over (Sun-frame speed / 70): %.3f to %.3f" % (min(r[0] / (r[1] / 70) for r in R), max(r[0] / (r[1] / 70) for r in R)))
print("name D_used v_sun LG_shift D_LG=v_LG/70 shift_of_miss log_m gas_share")
for r in R[:22]: print("%s %.1f %.0f %+.0f %.1f %+.3f %.2f %+.2f" % (r[5], r[0], r[1], r[2], (r[1] + r[2]) / 70, -.5 * math.log10((r[1] + r[2]) / 70 / r[0]), r[3], r[4]))
sh = np.array([-.5 * math.log10((r[1] + r[2]) / 70 / r[0]) for r in R]); m = np.array([r[3] for r in R])
print("middle shift of the miss: discs below 5e9 suns %+.3f (%d), above %+.3f (%d)" % (np.median(sh[m < 9.699]), (m < 9.699).sum(), np.median(sh[m >= 9.699]), (m >= 9.699).sum()))
