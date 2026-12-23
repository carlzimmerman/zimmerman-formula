"""SND2: the same map-making in two simulated universes, where true distances are known. Which distances are closer to the truth, and what slope would discs that obey one scale exactly show?
Columns for cz / H0, the map (150 km/s), the map (300 km/s): slope made by distances alone, a true -0.10, scatter of log distance, trend of true over used distance with y; last: true ratio on the ratio of the map (300). python3 -B -W ignore snd2_mock.py um|tng <first sky> <last sky> -> _external_data/snd2/mock_<name>_<first>.npz"""
import sys, os; NM, FIRST, LAST = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); HERE = os.path.dirname(os.path.abspath(__file__)); O1 = os.path.join(HERE, "..", "OPC1_optical_discs_in_crowds"); sys.path.insert(0, O1); src = open(O1 + "/opc1_halos.py").read(); keep = HERE; sys.argv = ["x", NM]; __file__ = O1 + "/opc1_halos.py"; exec(compile(src[:src.index("for fr, dens, mix")].split('if __name__')[0], "h", "exec")); HERE = keep; hh = float(h)
sys.path.insert(0, HERE); import snd2_map as S; import numpy as np, pandas as pd; from scipy.spatial import cKDTree
real = pd.read_csv(X + "/kmp3/fresh.csv"); LL = float(LL); raw = np.mod(pos.astype(float), LL); ms_ = mo; H0 = 100 * hh; nb = int(1.3e-3 * LL ** 3); lim = np.sort(mo)[-nb]; big = mo > lim; MK = 3.27 - 2.5 * (mo - np.log10(.6)); half = LL / 2; ed = np.histogram2d(real.lms, real.D, bins=[np.arange(8.4, 11.61, .2), np.arange(20, 121, 10)])[0]; res = []
def fit(e, y, m, D, w): z = lambda v: (v - v.mean()) / v.std(); l = z(np.log10(D)); j = np.floor((m - 8) / .25).astype(int); Xx = np.stack([(j == q) * 1. for q in np.unique(j)] + [(j == q) * (m - m[j == q].mean()) for q in np.unique(j) if (j == q).sum() > 60] + [l, l * l, l ** 3], 1); return np.linalg.lstsq(np.c_[y, Xx] * w[:, None] ** .5, e * w ** .5, rcond=None)[0][0]
for it in range(FIRST, LAST):
    rng = np.random.default_rng(100 + it); c = rng.random(3) * LL; f = lambda k: (raw[k] - c + LL / 2) % LL - LL / 2; al = np.arange(len(mo)); p = f(al); d = np.linalg.norm(p, axis=1); u = p / np.maximum(d, 1e-3)[:, None]; cz = d * H0 + (vel * u).sum(1); K = MK + 5 * np.log10(np.maximum(d, .01)) + 25; deep = u[:, 0] > 0; k = (d > 2) & (d < half - 1) & (cz > 100) & (K < np.where(deep, 12.5, 11.5)); R = (half - 2) * hh; M = S.Map(u[k], cz[k], K[k], deep[k], np.ones(k.sum()), vext=np.zeros(3) + 1e-9, R1=R, R2=R, steps=9)
    # strength and outside flow from the true motions of big galaxies inside, three passes (the published map took its own from real distances)
    q_ = np.flatnonzero(big & (d > 5) & (d < min(half - 10, 125))); Xq = p[q_] * hh; bb, V = .43, np.zeros(3)
    for ps in range(3):
        vm = np.stack([M.at(M.v[i], Xq) for i in range(3)], 1); vt = vel[q_]; A = np.zeros((3 * len(q_), 4)); A[:, 0] = vm.T.ravel()
        for i in range(3): A[i * len(q_):(i + 1) * len(q_), 1 + i] = 1
        t_ = vt.T.ravel(); go = np.ones(len(t_), bool)
        for _ in range(4): sol = np.linalg.lstsq(A[go], t_[go], rcond=None)[0]; e_ = t_ - A @ sol; go = abs(e_) < 3 * 1.4826 * np.median(abs(e_))
        bb, V = sol[0], sol[1:]
        if ps < 2: M = S.Map(u[k], cz[k], K[k], deep[k], np.ones(k.sum()), beta=bb, vext=V, R1=R, R2=R, steps=7)
    print(NM, it, f"strength {bb:.3f}, outside flow {np.linalg.norm(V):.0f} km/s, spread left {1.4826 * np.median(abs(e_)):.0f} of {1.4826 * np.median(abs(t_)):.0f}", flush=True)
    kb = big & (d > 3) & (d < half); T = cKDTree(u[kb] * (cz[kb] / H0)[:, None]); czd = cz / H0; g = np.flatnonzero(sf & (mo > 8.4) & (mo < 11.6) & (d > 14) & (d < min(half - 9, 128)) & (czd > 20 * .7 / hh) & (czd < min(half - 12, 120 * .7 / hh))); g = g[rng.random(len(g)) < min(1, 60000 / len(g))]; n = T.query_ball_point(u[g] * czd[g][:, None], 8., return_length=True).astype(float) - big[g]
    out = {}
    M.beta, M.vext = bb, V; out[.36] = 10 ** M.distance(u[g], cz[g]) / hh; out[.43] = 10 ** M.distance(u[g], cz[g], sig=300.) / hh
    i, j = np.clip(np.floor((mo[g] - 8.4) / .2).astype(int), 0, 15), np.clip(np.floor((czd[g] * hh / .7 - 20) / 10).astype(int), 0, 9); have = np.histogram2d(mo[g], czd[g] * hh / .7, bins=[np.arange(8.4, 11.61, .2), np.arange(20, 121, 10)])[0]; w = (ed / np.maximum(have, 1))[i, j]; q = np.polyfit(czd[g], n, 2, w=w ** .5); y = np.log10(1 + np.maximum(n, 0) / np.maximum(np.polyval(q, czd[g]), .1)); lt = np.log10(d[g]); row = []; e_true = -.1 * y
    for D in (czd[g], out[.36], out[.43]):
        dl = np.log10(D) - lt; mm = mo[g] + 2 * dl; row += [fit(-2.3 * dl, y, mm, czd[g], w), fit(-2.3 * dl + e_true, y, mm, czd[g], w), 1.4826 * np.median(abs(dl - np.median(dl))), np.linalg.lstsq(np.c_[y, np.ones(len(y))] * w[:, None] ** .5, -dl * w ** .5, rcond=None)[0][0]]
    x, t = np.log10(out[.43] / czd[g]), lt - np.log10(czd[g]); row += [np.linalg.lstsq(np.c_[x, np.ones(len(x))] * w[:, None] ** .5, t * w ** .5, rcond=None)[0][0]]; res.append(row); print(NM, it, " ".join(f"{v:+.4f}" for v in row), flush=True)
np.savez(X + f"/snd2/mock_{NM}_{FIRST}.npz", r=np.array(res))
