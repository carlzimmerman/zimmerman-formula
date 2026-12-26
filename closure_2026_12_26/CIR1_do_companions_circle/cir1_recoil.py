"""CIR1, a row for information: what would claim B's number be if a galaxy resisted being moved only with its stars and cold gas (no heavy halo of its own)? The host's own motion in each simulated sky is changed by
the pull-back its companions would give it: v_host' = v_host - g * SUM (e_S - e_H) (v_i - v_host), e = the companion's share of all inertia in the group (H halo mass, S stars and cold gas), g = 1 or 0.6 (how much of a full turn the host has time to answer).
python3 -B cir1_recoil.py um|tng AXIS"""
from cir1_lib import *; import cir1_sky as B
gas = lambda m: np.interp(m, (9.5, 10, 10.5, 11, 11.5), (-.17, -.54, -.80, -1.15, -1.4)); mb = lambda m: 10 ** m * (1 + 10 ** gas(m))
w, ax = sys.argv[1], int(sys.argv[2]); Q = B.sky(w, ax, lim=9.65); XY, Sz, m, L, LV, asc, up, Mh = (Q[k] for k in ("XY", "Sz", "m", "L", "LV", "asc", "up", "Mh")); wrap = lambda d: (d + L / 2) % L - L / 2; o = np.argsort(up, kind="stable"); us = up[o]; sv = {"halo mass": 0 * Sz, "stars and cold gas, g 1": 0 * Sz, "stars and cold gas, g 0.6": 0 * Sz, "stars, cold gas and 3 times the host's stars in hot gas, g 1": 0 * Sz}
b0, b1 = np.searchsorted(us, up, "left"), np.searchsorted(us, up, "right"); hosts = np.where((m > 11) & (m < 11.5))[0]
for i in hosts:
    l = o[b0[i]:b1[i]]; l = l[l != i]; dv = (Sz[l] - Sz[i] + LV / 2) % LV - LV / 2; q = (np.abs(dv) < 1500) & (np.hypot(*wrap(XY[l] - XY[i]).T) * asc < 1.5); l, dv = l[q], dv[q]
    if len(l) == 0: continue
    eH = Mh[l] / (Mh[i] + (Mh[l].sum() if w != "um" else 0)); g = mb(m[l]); eS = g / (mb(m[i]) + g.sum()); eG = g / (mb(m[i]) + 3 * 10 ** m[i] + g.sum()); sv["stars and cold gas, g 1"][i] = -((eS - eH) * dv).sum(); sv["stars and cold gas, g 0.6"][i] = .6 * sv["stars and cold gas, g 1"][i]; sv["stars, cold gas and 3 times the host's stars in hot gas, g 1"][i] = -((eG - eH) * dv).sum()
for nm, s in sv.items():
    Q["Sz"] = Sz + s; T = B.claim_b(Q, RB); a, y = T[:, 1], T[:, 2] * T[:, 3] > 0; print("%-4s %d %-62s systems %d | same way: 0-90 %.3f, 0-40 %.3f, 60-120 %.3f, 90-180 %.3f | middle of |speed| %.0f" % (w, ax, nm, len(T), y[a < 90].mean(), y[a < 40].mean(), y[(a > 60) & (a < 120)].mean(), y[a > 90].mean(), np.median(np.abs(T[:, 2:4]))), flush=True)
