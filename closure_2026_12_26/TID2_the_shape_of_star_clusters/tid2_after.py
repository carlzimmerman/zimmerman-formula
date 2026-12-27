"""TID2, looks that came AFTER the reading (no vote): all clusters laid on top of one another, the flattening ring by ring, and plain counts.
python3 -B -W ignore tid2_after.py stars <real | tide | law | flat, each also with -edge> <number> -> _external_data/tid2/after_<kind>_<number>.npz  (real: only after tid2_read.py has written its result)
python3 -B -W ignore tid2_after.py sum -> tid2_after.out, tid2_after.json"""
import json; from tid2_lib import *
RING = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, 1.0001]); GRID = np.linspace(-1.05, 1.05, 85)
def made(c, H, kind, seed):
    """stars of one made-up sky, cluster by cluster: the same choices as fake() of tid2_read.py (one made-up star for every listed star, at about its distance from the middle)"""
    from tid2_ask import library
    edge = kind.endswith("-edge"); kind = kind.split("-")[0]; g = np.random.default_rng([99, seed]); lab = "newton" if kind == "tide" else "canonical"; T, S = library(lab, .0342), library(lab, .1)
    for i, r in enumerate(c.itertuples()):
        L = S if g.random() < np.clip(np.log(r.sq) / np.log(3.14), 0, 1) else T; age = 10 ** (r.age - 6); rho = H[r.id]; J, w = L.match(np.median(rho), r.M, age, r.faint, need=10, g=g); V = side(r.l, r.b, r.distance_50)
        for j in J[:12]:
            p, q = pool(L, [j], V, r.faint, age)
            if len(p) >= min(r.n, 25): break
        if len(p) < 15: continue
        q = q * (g.choice([-1, 1])) * (.82 if kind == "flat" else 1.); x = np.hypot(p, q)
        if edge: h = x > .4; e = np.clip((p[h].var() / q[h].var()) ** .25, .7, 1.6) if h.sum() > 9 else 1.; x = np.hypot(p / e, q * e)
        o = np.argsort(x); s = np.clip(np.searchsorted(x[o], rho) + g.integers(-2, 2, len(rho)), 0, len(o) - 1); yield i, p[o[s]], q[o[s]]
def real(c, m):
    assert os.path.exists(os.path.join(HERE, "tid2_read.json")), "the reading comes first"; l, b = where(m.ra.values, m.dec.values); G = m.groupby("id").indices
    for i, r in enumerate(c.itertuples()): j = G[r.id]; F0, F = frame(np.float64(r.l), np.float64(r.b)), frame(l[j], b[j])[:, 0]; h = F @ F0[0]; yield i, r.distance_50 * (F @ F0[1]) / h / r.RJ, r.distance_50 * (F @ F0[2]) / h / r.RJ
def middle(p, q):
    """the mean place of the stars within half a tidal radius of it. (shape() takes the median along l and along b; that puts a star exactly on each axis and would draw a cross into the picture)"""
    a, b = np.median(p), np.median(q)
    for _ in range(12): k = (p - a) ** 2 + (q - b) ** 2 < .25; a, b = p[k].mean(), q[k].mean()
    return a, b
def stars(kind, seed):
    c, m = clusters(); H = radii(m); vote = ~c.seen664.values; Q = np.full((len(c), 9), np.nan); S, K = np.zeros((len(c), len(RING) - 1)), np.zeros((len(c), len(RING) - 1)); A = np.zeros((2, 84, 84))
    for i, p, q in (real(c, m) if kind == "real" else made(c, H, kind, seed)):
        Q[i] = shape(p, q); k = p * p + q * q < 1; p, q = p[k], q[k]; a, b = middle(p, q); p, q = p - a, q - b; r2 = np.maximum(p * p + q * q, 1e-12); j = np.clip(np.searchsorted(RING, np.sqrt(r2), side="right") - 1, 0, len(RING) - 2); np.add.at(S[i], j, (p * p - q * q) / r2); np.add.at(K[i], j, 1)
        if vote[i]: h = np.histogram2d(p, q, [GRID, GRID])[0]; A[0] += h / len(p); A[1] += h
    np.savez(os.path.join(BIG2, "after_%s_%s.npz" % (kind, seed)), id=c.id.values, Q=Q, S=S, K=K, A=A); print(kind, seed, "clusters", int(np.isfinite(Q[:, 0]).sum()))
def total():
    c, m = clusters(); H = radii(m); vote = ~c.seen664.values; out, J = [], {}; say = lambda s: (print(s), out.append(s)); sets = {}
    for f in sorted(glob.glob(os.path.join(BIG2, "after_*_*.npz"))): sets.setdefault(os.path.basename(f)[6:-4].rsplit("_", 1)[0], []).append(np.load(f))
    half = np.array([np.median(H[i]) for i in c.id]); g = np.random.default_rng(4); idx = np.flatnonzero(vote); B = [g.choice(idx, len(idx)) for _ in range(400)]; V = np.sin(c.f.values) ** 2
    say("%d clusters that vote; made-up skies: %s" % (len(idx), {k: len(v) for k, v in sets.items()}))
    for lab, z in sets.items():
        ring = lambda i: sum(a["S"][i].sum(0) for a in z) / np.maximum(sum(a["K"][i].sum(0) for a in z), 1); r = ring(idx); e = np.std([ring(b) for b in B], 0); J.setdefault("rings", {})[lab] = [r.tolist(), e.tolist()]; say("%-10s mean cos 2a in rings of %s tidal radii: %s" % (lab, RING.round(1).tolist(), " ".join("%.3f+-%.3f" % (a, b) for a, b in zip(r, e))))
    for lab, z in sets.items():
        P = np.stack([np.where(np.isfinite(a["Q"][:, 0]), a["Q"][:, 0] > 0, np.nan) for a in z]); sh = lambda k: (float(np.nanmean(P[:, k])), int(np.nansum(P[0, k])), int(np.isfinite(P[0, k]).sum())); J.setdefault("counts", {})[lab] = {}
        for nm, k in (("all that vote", vote), ("the thinner half of the disc", vote & (c.sq.values <= np.median(c.sq[vote]))), ("the denser half", vote & (c.sq.values > np.median(c.sq[vote]))), ("the more compact half", vote & (half <= np.median(half[vote]))), ("the wider half", vote & (half > np.median(half[vote]))), ("100 stars or more", vote & (c.n.values >= 100)), ("seen from the side (l within 30 degrees of the line)", vote & (V < .25)), ("seen end on (more than 60)", vote & (V > .75))): s = sh(k); J["counts"][lab][nm] = s; say("%-10s drawn out along the disc: %.3f (first sky %d of %d), %s" % (lab, *s, nm))
    for lab, z in sets.items():
        A = sum(a["A"][0] for a in z) / len(z); A = A + A[::-1] + A[:, ::-1] + A[::-1, ::-1]; x = .5 * (GRID[1:] + GRID[:-1]); X, Y = np.meshgrid(x, x, indexing="ij"); R = np.hypot(X, Y); w = A * (R < 1); J.setdefault("stack", {})[lab] = [float(np.sqrt((w * X * X).sum() / (w * Y * Y).sum()))]; say("%-10s all laid on top of one another: spread along the disc over spread across it %.3f" % (lab, J["stack"][lab][0])); np.save(os.path.join(BIG2, "stack_%s.npy" % lab), A)
    from tid2_lib import askedof, noise, mean
    N, NE, L, LE = [askedof(a, c, H) for a in ("base", "edge", "law", "lawedge")]; Q = sets["real"][0]["Q"][:, 0]; v = noise(N, c.n.values); ok = vote & np.isfinite(N[:, 0]) & np.isfinite(L[:, 0]); fold = np.degrees(np.arcsin(np.abs(np.sin(c.f.values))))
    for lab, x, e in (("angle between the l direction and the line to the centre", fold, np.arange(0, 91, 15.)), ("squeeze", c.sq.values, np.quantile(c.sq[ok], np.linspace(0, 1, 7))), ("half-star radius", half, np.quantile(half[ok], np.linspace(0, 1, 7)))):
        for a, b in zip(e[:-1], e[1:]): q = ok & (x >= a) & (x <= b); r = mean(Q[q], v[q], also=(N[q, 0], NE[q, 0], L[q, 0], LE[q, 0])); r = [float(y[0]) for y in r]; J.setdefault("bins", {}).setdefault(lab, []).append([float(np.median(x[q])), int(q.sum()), *r]); say("%s %.2f to %.2f, %d clusters: mean Q %.4f +- %.4f; Newton %.4f (thin edge lost: %.4f), the law %.4f (%.4f)" % (lab, a, b, q.sum(), *r))
    open(os.path.join(HERE, "tid2_after.out"), "w").write("\n".join(out) + "\n"); json.dump(J, open(os.path.join(HERE, "tid2_after.json"), "w"), indent=1)
if __name__ == "__main__": stars(sys.argv[2], int(sys.argv[3])) if sys.argv[1] == "stars" else total()
