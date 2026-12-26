"""CIR1, after the reading, no vote: the sum of cir1_recoil.py (a big galaxy that resists being moved only with its stars and cold gas) once more, with TNG300's centres moving as their cores do, and split by speed: does it put its extra where the real sky has it, in the pairs with both companions faster than 300 km/s?
python3 -B cir1_recoil_speed.py um|tng AXIS | all"""
import sys; A_ = sys.argv[1:]; sys.argv = [sys.argv[0], "0"] if A_[0] != "all" else [sys.argv[0], "x"]
import json, os
from cir1_lib import *; import cir1_sky as B
gas = lambda m: np.interp(m, (9.5, 10, 10.5, 11, 11.5), (-.17, -.54, -.80, -1.15, -1.4)); mb = lambda m: 10 ** m * (1 + 10 ** gas(m)); NM = ("as simulated", "stars and cold gas", "with 3 times its stars in hot gas"); BANDS = ((0, 90, 35, 300), (0, 90, 300, 1000), (0, 90, 35, 150), (0, 90, 150, 300))
def core_box():
    s = open("cir1_core_way.py").read().split("BB = {")[0]; g = {"__name__": "x", "__file__": os.path.abspath("cir1_core_way.py")}; exec(s, g); pos, listed, core, m, Mh, up, L, H, asc, *_ = g["sky_box"]("z 0.18"); return pos, core, m, Mh, up, L, H, asc
if A_[0] != "all":
    w, ax = A_[0], int(A_[1]); rng = np.random.default_rng(100 + ax)
    if w == "um": pos, vel, m, Mh, up, _, L, H, asc = B.box("um")
    else: pos, vel, m, Mh, up, L, H, asc = core_box()
    k = m > 9.65; pos, vel, m, Mh, up = (q[k] for q in (pos, vel, m, Mh, up)); oth = [q for q in range(3) if q != ax]; XY = pos[:, oth] % L; Sz = pos[:, ax] * H + vel[:, ax] + rng.normal(0, 12, len(m)); LV = L * H; Q = dict(XY=XY, Sz=Sz, m=m, Mh=Mh, up=up, lost=np.zeros(len(m), bool), L=L, LV=LV, asc=asc, rng=rng)
    wrap = lambda d: (d + L / 2) % L - L / 2; o = np.argsort(up, kind="stable"); us = up[o]; b0, b1 = np.searchsorted(us, up, "left"), np.searchsorted(us, up, "right"); sv = [0 * Sz, 0 * Sz, 0 * Sz]
    for i in np.where((m > 11) & (m < 11.5))[0]:
        l = o[b0[i]:b1[i]]; l = l[l != i]; dv = (Sz[l] - Sz[i] + LV / 2) % LV - LV / 2; q = (np.abs(dv) < 1500) & (np.hypot(*wrap(XY[l] - XY[i]).T) * asc < 1.5); l, dv = l[q], dv[q]
        if len(l) == 0: continue
        eH = Mh[l] / (Mh[i] + (Mh[l].sum() if w != "um" else 0)); g = mb(m[l]); sv[1][i] = -((g / (mb(m[i]) + g.sum()) - eH) * dv).sum(); sv[2][i] = -((g / (mb(m[i]) + 3 * 10 ** m[i] + g.sum()) - eH) * dv).sum()
    r = {}
    for nm, s in zip(NM, sv): Q["Sz"] = Sz + s; r[nm] = B.claim_b(Q, RB)
    np.savez(os.path.join(S, "recoil_%s_%d.npz" % (w, ax)), **r); print(w, ax, "done", flush=True)
else:
    for w, t in (("um", "UniverseMachine"), ("tng", "TNG300 z 0.18, cores")):
        for nm in NM:
            v = [np.load(os.path.join(S, "recoil_%s_%d.npz" % (w, a)))[nm] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); lo = np.minimum(abs(T[:, 2]), abs(T[:, 3])); y = T[:, 2] * T[:, 3] > 0; h = T[:, 1] < 90
            print("%-22s %-34s all %.3f+-%.3f |" % (t, nm, *share(T[:, 0], None, y, h, nb=150)[:2]), " | ".join("%s %.3f+-%.3f (%.2f of pairs)" % (n, *share(T[:, 0], None, y, h & (lo >= c) & (lo < d), nb=150)[:2], (h & (lo >= c) & (lo < d)).sum() / h.sum()) for n, (_, _, c, d) in zip(("slower one below 300", "both above 300", "35-150", "150-300"), BANDS)), flush=True)
    print("the real sky (cir1_core_way.out): all 0.592+-0.013 | slower one below 300 0.556+-0.011 | both above 300 0.773+-0.024 (0.17 of pairs)"); print(END)
