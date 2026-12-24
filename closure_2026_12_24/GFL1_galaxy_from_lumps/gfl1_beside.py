"""GFL1, said beside, no vote, from the stored ends of the runs:
  1. how flat the cold part is: axis ratios b/a and c/a of the points inside an ellipsoid of the volume of a ball of 30, 60, 100 kpc (inertia tensor weighed by 1 / radius squared, turned and reshaped until it stays);
  2. how far the stand-in push is from a true gradient: the push on a grid, split by Fourier into a gradient and the rest; root mean square of the rest over that of the whole, inside R;
  3. whether lumps that fell in after redshift 1 still hold together: lumps of 3e9 Msun of cold charge or more at redshift 1 that lie outside 155 kpc then; their densest tenth, followed; held together if half of it lies within 5 kpc of its middle place today.
  python3 -W ignore -B gfl1_beside.py  -> gfl1_beside.out
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
from gfl1 import *
OUT = []
def say(s): print(s, flush=True); OUT.append(s)
def flat(y, m, r):
    A, q = np.eye(3), np.ones(3)
    for _ in range(60):
        u = y @ A; e = np.sqrt(((u / q) ** 2).sum(1)); k = (e < r) & (e > 1e-6)
        if k.sum() < 200: return (float("nan"),) * 2
        I = (y[k].T * (m[k] / e[k] ** 2)) @ y[k]; w, A = np.linalg.eigh(I); w, A = w[::-1], A[:, ::-1]; p = np.sqrt(w); p = p / p.prod() ** (1 / 3); d = abs(p / q - 1).max(); q = p
        if d < 1e-3: break
    return float(q[1] / q[0]), float(q[2] / q[0])
def grad_share(y, m, calm, f, n=64):
    """push on a grid of side 4 R round the galaxy (it is nothing beyond the edge)"""
    R = EDGE[f, MB]; L = 4 * R; u = (np.arange(n) + .5) * L / n - L / 2; g = np.stack(np.meshgrid(u, u, u, indexing="ij"), -1).reshape(-1, 3); Z = L3.Points(m, calm, np.ones(len(m))); Z.place(y, np.zeros(3)); a = G * Z.sums(g, np.ones(len(g)), 1.5)[0][:, 3:] + G * 4 * math.pi / 3 * T.RCOLD * g; q = np.sqrt((a * a).sum(1)) + 1e-30; h = -(A0[f] * L3.push(q / A0[f], Y0 / (1 + Y0), ETA) / q)[:, None] * a; r = np.sqrt((g * g).sum(1)); h[r > 1.9 * R] = 0.
    k = 2 * math.pi * np.fft.fftfreq(n, L / n); K = np.stack(np.meshgrid(k, k, k, indexing="ij"), -1); k2 = (K ** 2).sum(-1); k2[0, 0, 0] = 1; H = np.fft.fftn(h.reshape(n, n, n, 3), axes=(0, 1, 2)); lo = K * ((K * H).sum(-1) / k2)[..., None]; lo[0, 0, 0] = H[0, 0, 0]; rest = h - np.fft.ifftn(lo, axes=(0, 1, 2)).real.reshape(-1, 3); w = r < R; return float(np.sqrt((rest[w] ** 2).sum() / (h[w] ** 2).sum()))
def held(z, b, m):
    x1, x0 = z["z1.00"].astype(float), z["x"][z["fine"]].astype(float); L = lumps(x1, m, 1., 3e9); big = np.median(x1[L[0][1]], 0); n = k = 0
    for M, w in L[1:]:
        c = np.median(x1[w], 0)
        if np.linalg.norm(c - big) < 155 or np.median(np.sqrt(((x0[w] - b) ** 2).sum(1))) > 155: continue
        d, _ = cKDTree(x1[w]).query(x1[w], min(9, len(w))); t = w[np.argsort(d[:, -1])[:max(10, len(w) // 10)]]; p = x0[t]; mid = p[np.argmin([np.median(np.sqrt(((p - a) ** 2).sum(1))) for a in p])]; far = np.linalg.norm(mid - b) > 10; n += 1; k += bool(np.median(np.sqrt(((p - mid) ** 2).sum(1))) < 5 and far)
    return k, n
if __name__ == "__main__":
    g_ = json.load(open(BIG + "/starts.json"))["good"][:3]; say("round test: a ball of points reads b/a, c/a %.2f %.2f" % flat(np.random.default_rng(1).normal(size=(20000, 3)) * 40, np.ones(20000), 60.))
    for f, row in (("canonical", "nopush"), ("canonical", "main"), ("alt", "main")):
        say("\n%s, %s" % (("no push (control)" if row == "nopush" else f), "b/a and c/a of the cold part at 30, 60, 100 kpc; share of the push that is no gradient; lumps still held together of those that fell in after redshift 1"))
        for s in g_:
            z = np.load(path(f, s, row)[:-5] + "_end.npz"); o = json.load(open(path(f, s, row))); b = np.array(o["body"][0]); y, m = z["x"].astype(float) - b, z["m"].astype(float); say("  start %d: %s; %s; %d of %d" % (s, ", ".join("%.2f %.2f" % flat(y, m, r) for r in (30., 60., 100.)), "%.3f" % grad_share(y, m, z["calm"], f) if row == "main" else "no push", *held(z, b, o["point"])))
    say("\n" + END); open(HERE + "/gfl1_beside.out", "w").write("\n".join(OUT) + "\n")
