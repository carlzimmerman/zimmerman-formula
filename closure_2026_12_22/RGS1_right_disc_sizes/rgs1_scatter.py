"""RGS1: how far do chance errors alone pull SYN14's A below 1? SDA1's method (sda1_scatter.py) with SYN14's reach and halo. The tables are the truth; a made-up observer sees them with errors, averages the other draws, and A is the slope of the true bend on the observer's forecast. Reads no measured warp.
python3 -B rgs1_scatter.py pull <part> <parts> ; bend <h> ; join <parts>. Canonical, n 8, SDA1's 400 discs, 8 draws, its errors, and 0.2 dex in the halo's mass."""
import sys, os; HERE = os.path.dirname(os.path.abspath(__file__)); job = sys.argv[1]; SM, SO, SR, MISS, SH_ = 0.3, 0.2, 0.1, 0.3, 0.2; NR = 10
if job == "pull":
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "SDA1_straight_discs_aqual")); from sda1_neigh import *; import time
    pick = np.sort(np.random.default_rng(2).choice(len(own), 400, replace=False)); k_, K_ = int(sys.argv[2]), int(sys.argv[3]); idx = pick[k_::K_]; D = np.zeros((len(idx), 2, ND, 3)); t0 = time.time()
    for a, i in enumerate(idx):
        M1, X, m, bg, rot, *_ = draws(i); rng = np.random.default_rng([77, int(i)])
        if len(m) == 0: continue
        fm = 10 ** (SM * rng.normal(size=len(m))); see = rng.random(len(m)) >= MISS
        for d in range(ND):
            r = np.linalg.norm(X[d], axis=1) < 6.0
            if r.any(): D[a, 0, d] = sp.pull(M1, X[d][r], m[r], [("canonical", 8)], rot=rot[d])[0]
            r = r & see
            if r.any(): D[a, 1, d] = sp.pull(M1, X[d][r], (m * fm)[r], [("canonical", 8)], rot=rot[d])[0]
    os.makedirs(os.environ["RGS1_SCRATCH"] + "/sc", exist_ok=True); np.savez(os.environ["RGS1_SCRATCH"] + f"/sc/p_{k_}.npz", idx=idx, D=D); print(f"part {k_}: {time.time()-t0:.0f} s"); sys.exit(0)
from rgs1_lib import *
if job == "bend":
    h = float(sys.argv[2]); k = KAP[h]; L = Lane("canonical"); np = L.np; idx = np.sort(np.random.default_rng(2).choice(L.n, 400, replace=False)); b = L.b14(); b["WV"] = L.wv(k); L.live2.__func__; sys.argv = ["x", "canonical"]; os.environ["SYN14R_OUT"] = SC + "/old"; sys.path.insert(0, S14 + "/repeat"); import live as Z; Q = dict(np.load(SC + "/old/stiff.npz")); PR = Z.project(1.0, L=3 * k)[0]; Rd, M, MH, R2, rs = L.Rd(k), L.Mb, L.M200, L.R200, L.rs; rng = np.random.default_rng(9); o = np.zeros((NR + 1, 400, 2, 3))
    for r in range(NR + 1):
        f = 10 ** (rng.normal(size=(3, 400)) * np.array([SO, SR, SH_])[:, None]) if r else np.ones((3, 400))
        for a, i in enumerate(idx):
            m, d, Mh, c = M[i] * f[0, a], Rd[i] * f[1, a], MH[i] * f[2, a], f[2, a] ** (1 / 3); q = L.GMk * m / d ** 2 / L.a0; Z.Rd[i], Z.Mbar[i], Z.M200[i], Z.R200[i], Z.rs[i] = d * 1e-3, m, Mh, R2[i] * c * 1e-3, rs[i] * c * 1e-3
            for j, g in enumerate((0.5, 1.0)): x = [b["bend"](q, m, d, Mh, R2[i] * c, rs[i] * c, g, md)[0] for md in ("rigid", "live")]; t = Z.bends(i, g, "canonical", Q, PR, False)[:2]; o[r, a, j] = x + [x[0] * t[1] / t[0]]
    np.savez(SC + f"/sc/b_{h}.npz", o=o * L.ob[idx][None, :, None, None], top=L.top(k)[idx], idx=idx); print(f"height {h}: {np.isfinite(o).mean():.4f} finite"); sys.exit(0)
import numpy as np
Z = [np.load(SC + f"/sc/p_{k}.npz") for k in range(int(sys.argv[2]))]; j = np.argsort(np.concatenate([z["idx"] for z in Z])); idx = np.concatenate([z["idx"] for z in Z])[j]; D = np.concatenate([z["D"] for z in Z])[j]; O = open(HERE + "/rgs1_scatter.out", "w"); ND = D.shape[2]; lo = []
def P(*a): print(*a); print(*a, file=O)
P(f"Errors put in: neighbours' masses {SM} dex each, {MISS:.0%} of them missing, the disc's own mass {SO} dex, its size {SR} dex, its halo's mass {SH_} dex; 400 discs, {ND} draws, canonical, n 8"); tr, ob = D[:, 0], D[:, 1]
for h in HS:
    B = np.load(SC + f"/sc/b_{h}.npz"); assert (B["idx"] == idx).all(); held = np.median(np.linalg.norm(tr, axis=2), 1) < 0.5 * B["top"]
    for g, gn in enumerate((0.5, 1.0)):
        for m, mn in enumerate(("rigid", "live", "live2")):
            b = B["o"][:, :, g, m]; ok = held & np.isfinite(b).all(0)
            def lam(obs, bs):
                t = np.array([tr[:, d, 0] * b[0] for d in range(ND)])[:, ok]; a = c = 0
                for x in bs: f = np.array([np.delete(obs[:, :, 0], d, 1).mean(1) * x for d in range(ND)])[:, ok]; a, c = a + (t * f).sum(0), c + (f * f).sum(0)
                u = np.random.default_rng(3).integers(0, len(a), (500, len(a))); return a.sum() / c.sum(), np.std(a[u].sum(1) / c[u].sum(1))
            v = [lam(tr, b[:1]), lam(ob, b[:1]), lam(ob, b[1:])]; lo.append((v[2][0], v[2][1])); P(f"height {h} slope {gn} {mn:5s}, {ok.sum()} discs: a true A of 1 is found as: depths alone {v[0][0]:.2f} +- {v[0][1]:.2f}; + neighbours' masses, missing galaxies {v[1][0]:.2f} +- {v[1][1]:.2f}; + own mass, size and halo {v[2][0]:.2f} +- {v[2][1]:.2f}")
m = min(lo); P(f"FACTOR {m[0]:.2f} (the smallest of the {len(lo)} cases, +- {m[1]:.2f}; largest {max(lo)[0]:.2f})")
