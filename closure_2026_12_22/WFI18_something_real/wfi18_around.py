"""WFI18 part C, surroundings: lone hosts split at the median number of measured galaxies at 1 to 3 Mpc and 1500 km/s, sky and box alike. A screened force gives light over simulated 1 in the crowded half and 0.75 in the empty one. python3 -W ignore -B wfi18_around.py power | real  (power reads counts and the cross shear only)
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import sys; A_ = sys.argv[1:]; sys.argv = [sys.argv[0], "x", "x"]
from wfi18_lib import *; from wfi7_sim import remap, scales, BOX, KP, VH; from scipy.stats import norm
OUT = []; f2 = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x))
def P_(s=""): print(s, flush=True); OUT.append(s)
DLM = .3                                                                                                            # neighbours down to 0.3 dex below the lower edge of the host's class
def halves(n, grp, g):
    """True for the crowded half inside each group; equal counts are split by lot"""
    o = np.zeros(len(n), bool); x = n + g.random(len(n)) * .5
    for q in np.unique(grp): u = grp == q; o[u] = x[u] > np.median(x[u])
    return o
def skycounts(c, s):
    ms = (c["fl"] == 0) | (c["fl"] == -1); n = np.zeros(s.n, int)
    for i in range(NC):
        sp = np.flatnonzero(ms & (c["lm"] > EB[i] - DLM) & (c["z"] > .03) & (c["z"] < .32)); T = cKDTree(uv(c["ra"][sp], c["de"][sp])); k = np.flatnonzero(s.kl == i); DA = DC(s.z[k]) / (1 + s.z[k]); u = uv(s.ra[k], s.de[k])
        for a in range(0, len(k), 4000):
            q = slice(a, a + 4000); big, small = T.query_ball_point(u[q], 3 / DA[q], workers=2), T.query_ball_point(u[q], 1 / DA[q], workers=2)
            for t, (y, x) in enumerate(zip(big, small), a): v = lambda w: (np.abs(C * (c["z"][sp[np.array(w, int)]] - s.z[k[t]]) / (1 + s.z[k[t]])) < 1500).sum() if len(w) else 0; n[k[t]] = v(y) - v(x)
    return n
def boxcounts(sim, c):
    g = pickle.load(open(os.path.join(STORE, "um.pkl"), "rb"))[0]; x = np.log10(g["obs_sm"].astype(float)); a = np.sort(x)[::-1]; sc = scales(c, a, AREA); F = np.load(os.path.join(STORE, "sim_2720.npz")); P, V = g["pos"][:, :3].astype(float), g["pos"][:, 3:].astype(float); out = []; r = np.random.default_rng(3)
    for i in range(NC):
        lm = remap(x, sc[i]); q = []
        for ax in range(3):
            o = [y for y in range(3) if y != ax]; S = np.flatnonzero((lm > EB[i] - DLM) & (r.random(len(x)) < MEAS)); H = F[f"{i}{ax}_id"]; T = cKDTree(P[S][:, o] % BOX, boxsize=BOX); z = (P[:, ax] + V[:, ax] / VH) % BOX; m = np.zeros(len(H), int)
            for a_ in range(0, len(H), 4000):
                h = H[a_:a_ + 4000]; X = P[h][:, o] % BOX
                for t, (b, s_) in enumerate(zip(T.query_ball_point(X, 3000 / KP, workers=2), T.query_ball_point(X, 1000 / KP, workers=2)), a_):
                    def v(w): d = z[S[np.array(w, int)]] - z[H[t]]; d -= BOX * np.round(d / BOX); return int((np.abs(d * VH) < 1500).sum()) if len(w) else 0
                    m[t] = v(b) - v(s_)
            q.append(m)
        out.append(np.concatenate(q))
    return out
if __name__ == "__main__":
    np.seterr(all="ignore"); mode = A_[0]; comp = 1 if mode == "power" else 0; c = cat(); sim = Sim(); p = os.path.join(ST18, "around.pkl"); g = np.random.default_rng(11); S = {n: Sky(n) for n in ("kids", "new")}
    if not os.path.exists(p): pickle.dump(dict(box=boxcounts(sim, c), **{n: skycounts(c, s) for n, s in S.items()}), open(p, "wb"), 4)
    N = pickle.load(open(p, "rb")); hb = [halves(N["box"][i], np.clip(((D["lm"] - EB[i]) / .1 + 1e-6).astype(int), 0, 9), g) for i, D in enumerate(sim.C)]; dl, el, al, ea = [], [], [], []
    for n, s in S.items():
        zq = np.zeros(s.n, int)
        for i in range(NC): k = s.kl == i; zq[k] = np.searchsorted(np.quantile(s.z[k], (.25, .5, .75)), s.z[k])
        hs = halves(N[n], s.kl * 100 + zq * 10 + np.clip(((s.lm - np.array(EB)[s.kl]) / .1 + 1e-6).astype(int), 0, 9), g); A = {}
        for i in range(NC):
            for cr in (True, False):
                k = np.flatnonzero((s.kl == i) & (hs == cr)); y = s.y(k, redraws(s, k, 500 + 10 * i + cr), comp); v = s.var(k); T = sim.halo(i, sim.weights(i, s.lm[k], s.W[k], (hb[i] == cr).astype(float))); w = 1 / v; w[IN:] = 0; A[i, cr] = (y * w * T).sum(1) / (w * T * T).sum(); A[i, cr, "T"] = T
        d = np.mean([A[i, True] - A[i, False] for i in range(NC)], 0); v, e = spread(d); dl.append(v); el.append(e); by = " ".join("%+.2f+-%.2f" % spread(A[i, True] - A[i, False]) for i in range(NC)); P_(f"[{n}] neighbours at 1 to 3 Mpc, median by class: sky {f2([np.median(N[n][s.kl == i]) for i in range(NC)], 0)}, box {f2([np.median(q) for q in N['box']], 0)}; simulated signal crowded over empty at 60 to 300 kpc {f2([(A[i, True, 'T'][:IN] / A[i, False, 'T'][:IN]).mean() for i in range(NC)])}, at 300 to 1000 {f2([(A[i, True, 'T'][IN:] / A[i, False, 'T'][IN:]).mean() for i in range(NC)])}")
        if mode == "real": P_(f"   light over simulated, crowded half " + " ".join("%.2f+-%.2f" % spread(A[i, True]) for i in range(NC)) + "; empty half " + " ".join("%.2f+-%.2f" % spread(A[i, False]) for i in range(NC)) + f"; crowded less empty by class {by}, mean {v:+.3f} +- {e:.3f}")
    w = 1 / np.array(el) ** 2; e = w.sum() ** -.5; v = (w * dl).sum() / w.sum(); pw = norm.sf(3 - .25 / e)
    if mode == "power": P_(f"error of crowded less empty, both skies: {e:.3f} (cross shear); a screened force (+0.25) would be seen at 3 errors in {pw:.2f} of skies: {'READ' if pw >= .5 else 'NOT READ'}")
    else: assert "READ" in open(os.path.join(HERE, "wfi18_around_power.out")).read() and "NOT READ" not in open(os.path.join(HERE, "wfi18_around_power.out")).read(); P_(f"both skies: crowded less empty {v:+.3f} +- {e:.3f}: {'THE SAME IN BOTH' if abs(v) < 3 * e else 'MORE LIGHT IN CROWDED PLACES' if v > 0 else 'LESS LIGHT IN CROWDED PLACES'}; from the screened force's +0.25 it lies {abs(v - .25) / e:.1f} errors")
    open(os.path.join(HERE, f"wfi18_around_{mode}.out"), "w").write("\n".join(OUT) + "\n")
