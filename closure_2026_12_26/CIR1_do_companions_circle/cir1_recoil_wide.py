"""CIR1, after the reading, no vote: the sum of cir1_recoil_speed.py for the lone galaxies of the wide form. If a big galaxy resisted being moved only with its stars and cold gas, how many pairs of its companions at right angles would move against each other? Same two simulated skies (TNG300's centres by their cores).
python3 -B cir1_recoil_wide.py um|tng AXIS | all"""
import sys; A_ = sys.argv[1:]; sys.argv = [sys.argv[0], "0"] if A_[0] != "all" else [sys.argv[0], "x"]
import json, os
from cir1_lib import *; import cir1_sky as B
gas = lambda m: np.interp(m, (8.6, 9., 9.5, 10, 10.5, 11, 11.5), (.4, .15, -.17, -.54, -.80, -1.15, -1.4)); mb = lambda m: 10 ** m * (1 + 10 ** gas(m)); NM = ("as simulated", "stars and cold gas", "stars alone", "stars and cold gas, half the turn"); MB = ((10, 10.6), (10.6, 10.9), (10.9, 11.2), (11.2, 11.6))
def core_box():
    s = open(os.path.join(HERE, "cir1_core_way.py")).read().split("BB = {")[0]; g = {"__name__": "x", "__file__": os.path.join(HERE, "cir1_core_way.py")}; exec(s, g); pos, listed, core, m, Mh, up, L, H, asc, *_ = g["sky_box"]("z 0.18"); return pos, core, m, Mh, up, L, H, asc
if A_[0] != "all":
    w, ax = A_[0], int(A_[1]); rng = np.random.default_rng(100 + ax)
    if w == "um": pos, vel, m, Mh, up, _, L, H, asc = B.box("um")
    else: pos, vel, m, Mh, up, L, H, asc = core_box()
    k = m > 8.6; pos, vel, m, Mh, up = (q[k] for q in (pos, vel, m, Mh, up)); oth = [q for q in range(3) if q != ax]; XY = pos[:, oth] % L; Sz = pos[:, ax] * H + vel[:, ax] + rng.normal(0, 12, len(m)); LV = L * H; Q = dict(XY=XY, Sz=Sz, m=m, Mh=Mh, up=up, lost=np.zeros(len(m), bool), L=L, LV=LV, asc=asc, rng=rng); c = CUT["wide"]
    wrap = lambda d: (d + L / 2) % L - L / 2; o = np.argsort(up, kind="stable"); us = up[o]; b0, b1 = np.searchsorted(us, up, "left"), np.searchsorted(us, up, "right"); sv = [0 * Sz for _ in NM]
    for i in np.where((m > c["m"][0]) & (m < c["m"][1]))[0]:
        l = o[b0[i]:b1[i]]; l = l[l != i]
        if len(l) == 0: continue
        dv = (Sz[l] - Sz[i] + LV / 2) % LV - LV / 2; q = (np.abs(dv) < 1500) & (np.hypot(*wrap(XY[l] - XY[i]).T) * asc < 1.5) & (m[l] < m[i]); l, dv = l[q], dv[q]
        if len(l) == 0: continue
        eH = Mh[l] / (Mh[i] + (Mh[l].sum() if w != "um" else 0)); g = mb(m[l]); s_ = 10 ** m[l]; sv[1][i] = -((g / (mb(m[i]) + g.sum()) - eH) * dv).sum(); sv[2][i] = -((s_ / (10 ** m[i] + s_.sum()) - eH) * dv).sum(); sv[3][i] = .5 * sv[1][i]
    r = {}
    for nm, s in zip(NM, sv): Q["Sz"] = Sz + s; r[nm] = B.claim_a(Q, c)
    np.savez(os.path.join(S, "recoilw_%s_%d.npz" % (w, ax)), **r); print(w, ax, "done", flush=True)
else:
    from cir1 import table_a
    print("share of pairs moving against each other at 60 to 120 degrees, by star mass of the big galaxy: " + " | ".join("%.1f-%.1f" % b for b in MB)); J = {}
    def row(nm, T, p=None): v = [share(T[:, 0], p, T[:, 2] < 0, (T[:, 1] >= 60) & (T[:, 1] < 120) & (T[:, 3] >= a) & (T[:, 3] < b), nb=150)[:2] for a, b in MB]; print("%-64s" % nm, " | ".join("%.3f+-%.3f" % x for x in v), flush=True); return np.array(v)
    W = table_a("wide"); R0 = row("the real sky, all pairs", W, W[:, 5])
    for w, t in (("um", "UniverseMachine"), ("tng", "TNG300 z 0.18, cores")):
        for nm in NM:
            v = [np.load(os.path.join(S, "recoilw_%s_%d.npz" % (w, a)))[nm] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); r = row("%s, %s" % (t, nm), T); d = (R0[:, 0] - r[:, 0]) / np.hypot(R0[:, 1], r[:, 1]); wt = 1 / (R0[:, 1] ** 2 + r[:, 1] ** 2); print("%-64s chi-square of the four %.1f; the real sky less this %+.3f+-%.3f" % ("", (d ** 2).sum(), ((R0[:, 0] - r[:, 0]) * wt).sum() / wt.sum(), wt.sum() ** -.5))
    print(END)
