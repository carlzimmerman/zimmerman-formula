"""TID2, attempts to break the reading, all AFTER it (no vote). python3 -B -W ignore tid2_attack.py -> tid2_attack.out, tid2_attack.json
Is it the sky's other frames (Gaia's scans, the grid of right ascension)? the dense band of the Milky Way? one part of the sky? is the pattern better than chance? does the axis turn with the place of the cluster?"""
import json; from tid2_lib import *
OUT, J = [], {}; say = lambda s: (print(s, flush=True), OUT.append(s))
c, m = clusters(); H = radii(m); N, NE, L, LE = [askedof(a, c, H) for a in ("base", "edge", "law", "lawedge")]; z = np.load(os.path.join(BIG2, "real_shapes.npz")); O = z["all"]; Q, T = O[:, 0], O[:, 1]; k = ~c.seen664.values & np.isfinite(N[:, 0]) & np.isfinite(L[:, 0]) & np.isfinite(Q); v = noise(N, c.n.values); D = N[:, 0] - L[:, 0]
def fit(y, X, q=k, n=300, seed=1):
    """robust weighted fit of y on the columns of X with errors from drawing clusters again"""
    X = np.asarray(X, float); q = q & np.isfinite(X).all(1); f = Fit(y[q], np.ones(q.sum()), np.zeros(q.sum()), v[q], k=False); f.X = X[q]
    for _ in range(25): b, r = f.fit(); f.t2 = np.clip(f.t2 * np.mean(np.clip(r * r / (f.v + f.t2), 0, 9)) / .985, 1e-5, .2)
    return f.read(n, seed)
one = np.ones(len(c)); y = Q - L[:, 0]
b, e = fit(y, np.c_[D, one]); say("as read: F %.3f +- %.3f, constant %+.3f +- %.3f; clusters %d" % (b[0], e[0], b[1], e[1], k.sum())); J["as read"] = [*map(float, (*b, *e))]
# ---- the mean axis
qm, qe = fit(Q, one[:, None]); tm, te = fit(T, one[:, None]); ax = .5 * np.degrees(np.arctan2(tm[0], qm[0])); axe = .5 * np.degrees(te[0] / qm[0]); say("mean long axis: %+.2f +- %.2f degrees from the plane of the disc" % (ax, axe)); J["axis"] = [float(ax), float(axe)]
# ---- other frames of the sky: the directions of growing right ascension and of growing ecliptic longitude, as angles from the l direction
G = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]]); eps = np.radians(23.4392911); EC = np.array([[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]]); l, bb = np.radians(c.l.values), np.radians(c.b.values); u = np.stack([np.cos(bb) * np.cos(l), np.cos(bb) * np.sin(l), np.sin(bb)], 1); el = np.stack([-np.sin(l), np.cos(l), 0 * l], 1); eb = np.cross(u, el)
def angle(pole): a = np.cross(pole, u); return np.arctan2((a * eb).sum(1), (a * el).sum(1))        # direction of growing longitude about this pole, from the l direction towards b
FR = {"the grid of right ascension": angle(G[:, 2]), "the ecliptic, to which Gaia's scans are tied": angle(G @ EC[2])}
for a, x in FR.items():
    C, S = np.cos(2 * x), np.sin(2 * x); b, e = fit(y, np.c_[D, one, C, S]); b2, e2 = fit(T, np.c_[S, C]); qf, qfe = fit(Q * C + T * S, one[:, None]); say("a free stretch along or across %s: F %.3f +- %.3f; stretch from Q %+.4f +- %.4f, from the tilt T %+.4f +- %.4f; mean shape measured from that frame's own axis %.4f +- %.4f (from the disc %.4f)" % (a, b[0], e[0], b[2], e[2], b2[0], e2[0], qf[0], qfe[0], qm[0])); J["frame " + a] = [float(b[0]), float(e[0]), float(b[2]), float(e[2]), float(b2[0]), float(e2[0]), float(qf[0]), float(qfe[0])]
# ---- by the part of the sky
say("by galactic longitude (eight parts): mean shape, asked, law; long axis from the plane; F without that part")
for i in range(8):
    q = k & (np.floor(((c.l.values + 22.5) % 360) / 45) == i); a, ae = fit(Q, one[:, None], q); w = 1 / (v[q] + .003); t, tee = fit(T, one[:, None], q); g, ge = fit(y, D[:, None], k & ~q); g2, g2e = fit(y, np.c_[D, one], k & ~q); r = [float(x) for x in (a[0], ae[0], (w * N[q, 0]).sum() / w.sum(), (w * L[q, 0]).sum() / w.sum(), .5 * np.degrees(np.arctan2(t[0], a[0])), .5 * np.degrees(tee[0] / a[0]), g[0], ge[0], g2[0], g2e[0])]; J.setdefault("longitude", []).append(r); say("   l = %3d, %4d clusters: %.3f +- %.3f, %.3f, %.3f; axis %+5.1f +- %.1f; without it F %.3f +- %.3f, constant free %.3f +- %.3f" % (45 * i, q.sum(), *r))
say("by height on the sky:")
for lo, hi in ((0, 2), (2, 5), (5, 10), (10, 90)):
    q = k & (abs(c.b.values) >= lo) & (abs(c.b.values) < hi); a, ae = fit(Q, one[:, None], q); w = 1 / (v[q] + .003); g, ge = fit(y, D[:, None], q); r = [float(x) for x in (a[0], ae[0], (w * N[q, 0]).sum() / w.sum(), (w * L[q, 0]).sum() / w.sum(), g[0], ge[0])]; J.setdefault("height", []).append([lo, hi, int(q.sum()), *r]); say("   |b| from %2d to %2d degrees, %4d clusters: %.3f +- %.3f, asked %.3f, law %.3f; F %.3f +- %.3f" % (lo, hi, q.sum(), *r))
# ---- the dense band: free terms in height on the sky and in dust
b, e = fit(y, np.c_[D, one, np.exp(-abs(c.b.values) / 3), np.nan_to_num(c.AV.values)]); say("free terms for the height on the sky and for dust: F %.3f +- %.3f; terms %+.4f +- %.4f, %+.4f +- %.4f a magnitude" % (b[0], e[0], b[2], e[2], b[3], e[3])); J["band"] = [*map(float, (*b, *e))]
b, e = fit(y, np.c_[D, one, np.log(c.sq.values)]); say("a free term in the squeeze itself (what is left is size, mass, age and direction): F %.3f +- %.3f, term %+.4f +- %.4f" % (b[0], e[0], b[2], e[2])); J["free squeeze"] = [*map(float, (*b, *e))]
# ---- mixed skies: each cluster is given another one's asked shape
g = np.random.default_rng(5); idx = np.flatnonzero(k); s = []
for _ in range(400): p = D.copy(); p[idx] = D[g.permutation(idx)]; f = Fit(y[k], np.ones(k.sum()), np.zeros(k.sum()), v[k], k=False); f.X = np.c_[p[k], one[k]]; f.t2 = .008; s.append(f.fit()[0][0])
say("400 mixed skies, F with the constant free: mean %+.3f, scatter %.3f, highest %+.3f; the real order of the clusters %.3f" % (np.mean(s), np.std(s), np.max(s), J["as read"][0])); J["mixed"] = [float(np.mean(s)), float(np.std(s)), float(np.max(s))]
# ---- does the axis turn with the cluster's place? f: true angle at the cluster; f0: as if the line to the centre ran the same way everywhere
f, f0 = c.f.values, np.arctan2(-np.cos(l), np.sin(l)); 
for lab, q in (("all", k), ("beyond 2 kpc", k & (c.distance_50.values > 2000)), ("beyond 3 kpc", k & (c.distance_50.values > 3000))):
    r = []
    for x in (f, f0): h = Fit(Q[q], np.ones(q.sum()), np.zeros(q.sum()), v[q], k=False); h.X = np.c_[one, np.cos(2 * x), np.sin(2 * x), np.log(c.sq.values), H_ := np.array([np.median(H[i]) for i in c.id])][q]; h.t2 = .008; b, w = h.fit(); chi = np.minimum(w * w / (h.v + h.t2), 9).sum(); bb_, ee_ = fit(Q, np.c_[one, np.cos(2 * x), np.sin(2 * x), np.log(c.sq.values), H_], q); r.append((chi, bb_[1], ee_[1], bb_[2], ee_[2]))
    say("pattern with direction, %s (%d): true angle at the cluster %+.4f +- %.4f (slant %+.4f +- %.4f), one direction for all %+.4f +- %.4f (%+.4f +- %.4f); misfit the second less the first %+.1f" % (lab, q.sum(), *r[0][1:], *r[1][1:], r[1][0] - r[0][0])); J["turning " + lab] = [[float(x) for x in a] for a in r]
# ---- both ways of losing stars mixed, so that the contrast between outer and inner ring comes out as seen
n = c.n.values.astype(float); t = [mean((O[:, 6] - O[:, 4])[k], 2.5 / n[k], also=((N[:, 6] - N[:, 4])[k], (NE[:, 6] - NE[:, 4])[k]))]; a_, x_, y_ = float(t[0][0][0]), float(t[0][2][0]), float(t[0][3][0]); w = np.clip((a_ - x_) / (y_ - x_), 0, 1); Nm, Lm = N[:, 0] + w * (NE - N)[:, 0], L[:, 0] + w * (LE - L)[:, 0]; b, e = fit(Q - Lm, (Nm - Lm)[:, None]); b2, e2 = fit(Q - Lm, np.c_[Nm - Lm, one]); q0 = mean(Q[k], v[k], also=(Nm[k], Lm[k])); say("both ways of losing stars mixed (share of the thin edge %.2f): F %.3f +- %.3f; constant free %.3f +- %.3f (constant %+.3f +- %.3f); mean Q %.4f, asked %.4f, law %.4f" % (w, b[0], e[0], b2[0], e2[0], b2[1], e2[1], q0[0][0], q0[2][0], q0[3][0])); J["mixed loss"] = [float(x) for x in (w, b[0], e[0], b2[0], e2[0], b2[1], e2[1], q0[0][0], q0[2][0], q0[3][0])]
# ---- the pull asked for, with the table for half the mass added
la = [.5, .7, 1, 1.4, 2, 4, 8]; tg = ["L05", "lighter", "base", "heavier", "L2", "L4", "L8"]
if glob.glob(os.path.join(BIG2, "ask_L05_*.npz")):
    A = [askedof(a, c, H)[:, 0] for a in tg]
    for lab, sh in (("lists lose stars far out", 0 * D), ("the thin edge", (NE - N)[:, 0]), ("both, as the rings say", w * (NE - N)[:, 0])): r = mean(Q[k], v[k], also=[(a + sh)[k] for a in A]); x = np.array([a[0] for a in r[2:]]); s = [float(np.exp(np.interp(-u_, -x, np.log(la)))) for u_ in (r[0][0], r[0][0] + 2 * r[1][0], r[0][0] - 2 * r[1][0])]; say("pull asked for, %s: asked %s at %s times Newton's; seen %.4f +- %.4f -> %.2f (two errors %.2f to %.2f)" % (lab, x.round(3).tolist(), la, r[0][0], r[1][0], *s)); J["pull, " + lab] = s
open(os.path.join(HERE, "tid2_attack.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE, "tid2_attack.json"), "w"), indent=1)
