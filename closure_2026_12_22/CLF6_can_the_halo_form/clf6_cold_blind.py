"""CLF6 A2: the cold rule on the end states of the blind second program (one moment each; reported, no word), summed over each halo between two radii, because one moment has too few shells for local slopes (tried first: scatter as large as the effect).
Sum over shells of m k r, from the speeds alone: sum m (v_r^2 + v_t^2) - [r^3 4 pi P] at the two ends. From the pull found: sum m r (g_b - a0 X^2/(1-X)). Both over sum m r g_b. python3 -B clf6_cold_blind.py -> .out"""
import numpy as np, os
H = os.path.dirname(os.path.abspath(__file__)); X_ = H + "/../../_external_data/clf6_blind/"; G, K2 = 4.30091e-6, 9.5606e5; A0 = {"can": 9.3603e-11, "alt": 1.1312e-10}; out = []; rows = []
def P(s): print(s); out.append(s)
P("run | shells used | k/g_b from the speeds | k/g_b from the forces (pull less push) | k/g_b if the stiffness were off | flux added by the stiffness, over g_b | speed scatter, km/s, radial and turning | law's flat speed")
for f, mu, e, pre in (("can", 6.3, 60.2, "can"), ("can", 10, 44.8, "can10"), ("alt", 6.3, 58.2, "alt"), ("alt", 10, 43.3, "alt10")):
    for tag in ("main", "j0.02", "mbz2", "th0.5", "none"):
        nm = f"{f}_{mu:g}" + ("_none" if tag == "none" else "") if tag in ("main", "none") else f"{pre}_{tag}"
        if tag == "none" or not os.path.exists(X_ + nm + ".prof.sh"): continue
        s = np.loadtxt(X_ + nm + ".prof.sh"); d = np.loadtxt(X_ + nm + ".prof"); r, vr2, vt2, m = s[:, 0], s[:, 1] ** 2 * K2, (s[:, 2] / s[:, 0]) ** 2 * K2, s[:, 3]; a0 = A0[f] * 3.0857e19 / 1e6; I = lambda c, x: np.interp(np.log(x), np.log(d[:, 0]), d[:, c]); z = []
        for r1, r2 in [(a, b) for a in np.geomspace(7, 11, 7) for b in np.geomspace(.6 * e, .85 * e, 7)]:       # the two ends are moved over 49 choices, to average the noise of the end terms
            i = (r > r1) & (r < r2); q = lambda R: (m * vr2)[np.abs(np.log(r / R)) < .2].sum() / .4; gb = G * I(4, r[i]) / r[i] ** 2; Xx = G * I(1, r[i]) / r[i] ** 2 / a0; den = (m[i] * r[i] * gb).sum(); z.append((((m * (vr2 + vt2))[i].sum() - q(r2) + q(r1)) / den, (m[i] * r[i] * (gb - a0 * Xx ** 2 / (1 - Xx))).sum() / den, i.sum(), (m[i] * r[i] * (gb + a0 * Xx - a0 * I(2, r[i]))).sum() / den, (m[i] * r[i] * a0 * (I(2, r[i]) / (1 + I(2, r[i])) - Xx)).sum() / den))
        z = np.array(z); i = (r > 9) & (r < .8 * e); vf = (G * 2e10 * a0) ** .25; rows.append((tag, z[:, 0].mean(), z[:, 3].mean())); P(f"{f} {mu:g} {tag}: {z[:, 2].mean():.0f} | {z[:, 0].mean():.2f} (ends moved: {z[:, 0].std():.2f}) | {z[:, 3].mean():.2f} | {z[:, 1].mean():.2f} | {z[:, 4].mean():+.2f} | {np.sqrt((m*vr2)[i].sum()/m[i].sum()):.0f}, {np.sqrt((m*vt2)[i].sum()/m[i].sum()):.0f} | {vf:.0f}")
a = np.array([(x[1], x[2]) for x in rows]); P(f"all {len(a)} halos: speeds less forces, mean {np.mean(a[:,0]-a[:,1]):+.2f}, scatter {np.std(a[:,0]-a[:,1]):.2f}; correlation {np.corrcoef(a.T)[0,1]:.2f}")
open(H + "/clf6_cold_blind.out", "w").write("\n".join(out) + "\n")
