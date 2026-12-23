"""OPC1, AFTER THE FACT: optical discs that KMP1's radio samples also hold against those they do not, and a cut on the speed error.
python3 -B -W ignore opc1_after_new.py -> opc1_after_new.out"""
from opc1_after import *; from scipy.spatial import cKDTree; import opc1_sky as Q; Q.L_.clear()
def unit(a, b): a, b = np.radians(a), np.radians(b); return np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]
f = np.load(X + "/opc1/radio.npz"); p = unit(T0["ra"], T0["dec"]); used, voted = np.zeros(len(p), bool), np.zeros(len(p), bool)
for s in ("fashi", "alfalfa"):
    U = unit(f[s + "_ra"], f[s + "_dec"]); T = cKDTree(U)
    for i, L in enumerate(T.query_ball_point(p, 90 / 206265)):
        L = [j for j in L if abs(f[s + "_D"][j] / T0["D"][i] - 1) < .15]; used[i] |= bool(L); voted[i] |= any(f[s + "_use"][j] for j in L)
say("optical discs", len(p), "; also in the radio samples (90 arcsec, 15 per cent in distance)", int(used.sum()), "; of these voting there", int(voted.sum()))
go("as read"); go("not in the radio samples", keep=~used); go("in the radio samples", keep=used)
q = T0["eV"] / T0["V"]; say("relative speed error, tenths:", np.percentile(q, [10, 25, 50, 75, 90]).round(3).tolist())
for c in (.05, .1, .15): go(f"speed error below {c:.2f}", keep=q < c)
go("speed error 0.10 and up", keep=q >= .1); go("new, speed error below 0.10", keep=~used & (q < .1))
open(HERE + "/opc1_after_new.out", "w").write("\n".join(Q.L_) + "\n")
