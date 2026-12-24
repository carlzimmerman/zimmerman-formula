"""Second program: my own sign of a double. Colours only, no speed is read.
1. x = colour minus the middle colour at that brightness. 2. For stars of like brightness a robust line gives x of a star from its partner's x (with a bend, and with the partner's brightness). r = what is left.
3. width = the own scatter of r, from the 200 stars most alike in both brightnesses and in apparent brightness. t = r / width.
4. Mirror: stars whose partner looks normal are counted on the red side and on the blue side at equal distance. What is too many on the red side are doubles. That gives p, the chance that a star with this r hides another.
python3 -B sign.py  -> sign.out, arrays in the outside folder"""
from base import *
from scipy.spatial import cKDTree
P = {l: pairs(l) for l in ALL6}; X = line(P); n = {l: len(P[l]["M"]) for l in ALL6}; cat = lambda f: np.concatenate([f(P[l]) for l in ALL6], 1); M, G, C = cat(lambda p: p["MG"]), cat(lambda p: p["G"]), cat(lambda p: p["C"]); x = C - np.interp(M, *X); N = M.shape[1]; lab = np.concatenate([np.full(n[l], i) for i, l in enumerate(ALL6)])
# each star once: (star, partner)
ms, mp, gs, gp, xs, xp = np.r_[M[0], M[1]], np.r_[M[1], M[0]], np.r_[G[0], G[1]], np.r_[G[1], G[0]], np.r_[x[0], x[1]], np.r_[x[1], x[0]]; good = np.isfinite(xs + xp); other = np.r_[np.arange(N) + N, np.arange(N)]


def l1(A, y, n=40):
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    for _ in range(n): w = 1 / np.maximum(abs(y - A @ b), .003); b = np.linalg.solve((A.T * w) @ A, (A.T * w) @ y)
    return b


def des(m0, i): d = (ms[i] - m0); e = np.clip(mp[i] - ms[i], -3, 3); u = np.clip(xp[i], -.4, .4); return np.stack([np.ones(len(i)), d, e, e * e, u, u * u, u * e, u * d], 1)


r, wid = np.full(2 * N, np.nan), np.full(2 * N, .02); keep = good.copy(); cen = np.arange(1., 12.6, .25)
F = np.stack([ms / .35, mp / .7, gs / 1.5], 1); idx = np.flatnonzero(good); T = cKDTree(F[idx]); nb = T.query(F[idx], k=200)[1]
for it in range(5):
    num, den, sl = np.zeros(2 * N), np.zeros(2 * N), np.zeros(2 * N)
    for m0 in cen:
        h = .3 if 3.5 < m0 < 11 else .8; i = np.flatnonzero(keep & (abs(ms - m0) < h))
        if len(i) < 150: continue
        b = l1(des(m0, i), xs[i]); j = np.flatnonzero(good & (abs(ms - m0) < .25)); q = 1 - abs(ms[j] - m0) / .25; num[j] += q * (des(m0, j) @ b); den[j] += q; u, e = np.clip(xp[j], -.4, .4), np.clip(mp[j] - ms[j], -3, 3); sl[j] += q * (b[4] + 2 * b[5] * u + b[6] * e + b[7] * (ms[j] - m0))
    r = np.where(den > 0, xs - num / np.where(den > 0, den, 1), np.nan); y = r[idx][nb]; a, m, b = np.nanquantile(y, [.25, .5, .75], axis=1); s = np.minimum(b - m, m - a) / .6745; wid[idx] = np.clip(s, .006, .2); r[idx] -= m; keep = good & (abs(r) < 4 * wid) & (abs(r[other]) < 4 * wid[other])
r = np.where(np.isfinite(r), r, 0.); sl = np.clip(sl / np.where(den > 0, den, 1), 0, 1.5); t = r / wid; print("stars %d; left out of the line %.3f" % (good.sum(), 1 - keep.sum() / good.sum()))
# 4. the mirror, by brightness. partner normal: |x partner| below 1.5 of the quarter width of x at that brightness
qw = np.interp(mp, cen, [np.subtract(*np.nanquantile(xp[(abs(mp - m0) < .4)], [.75, .25])) / 1.35 if (abs(mp - m0) < .4).sum() > 50 else .1 for m0 in cen]); norm = good & (abs(xp) < 1.5 * qw) & (t[other] < 3)
BM = [(0, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 10), (10, 13)]; rb = np.r_[np.arange(0, .1, .01), np.arange(.1, .3, .02), np.arange(.3, .62, .05)]
Pd = np.zeros(2 * N); LG = np.linspace(0, .6, 121); LK = np.zeros(2 * N, np.int16); LT = [np.exp(-.5 * (LG / .02) ** 2)]; print("\nhow many stars (partner normal) stand out by r: red side / blue side\n%-9s" % "r from" + " ".join("%7.2f" % v for v in rb[:-1:2]))
H = {}
for lo, hi in BM:
    # chance as a function of r and width: count in t, separately for each brightness bin; a double's r is set by light, not by the width, so the curve is made on r with the stars' own widths in three groups
    k = good & (ms >= lo) & (ms < hi); w3 = np.quantile(wid[k & norm], [0, 1 / 3, 2 / 3, 1]); w3[0], w3[-1] = 0, 9; red = np.histogram(r[k & norm], rb)[0]; blu = np.histogram(-r[k & norm], rb)[0]; H["%g-%g" % (lo, hi)] = (red, blu, int((k & norm).sum()))
    print("MG %-6s" % ("%g-%g" % (lo, hi)) + " ".join("%4d/%-3d" % (red[i:i + 2].sum(), blu[i:i + 2].sum()) for i in range(0, len(rb) - 1, 2)), " n", int((k & norm).sum()), "width %.4f" % np.median(wid[k]))
    for a, b in zip(w3, w3[1:]):
        kk = k & (wid > a) & (wid <= b); s = np.sort(r[kk & norm]); g = np.linspace(0, .6, 121); hh = np.maximum(.006, .35 * np.median(wid[kk])) * (1 + g / .1)                     # kernel grows outwards
        f = lambda v: np.array([(np.exp(-.5 * ((s - z) / h) ** 2)).sum() for z, h in zip(v, hh)]); R, B = f(g), f(-g); p = np.clip(1 - (B + .3) / (R + .3), 0, 1); p = np.maximum.accumulate(np.where(R + B < 1.5, 0, p)); LK[kk] = len(LT); LT.append((B + .3) / hh / ((B + .3) / hh).max()); Pd[kk] = np.where(r[kk] > 0, np.interp(r[kk], g, p), 0)
Pd[~good] = 0; Pd = np.where((t < 2), np.minimum(Pd, .05) * 0, Pd)                                # below two widths nothing is claimed
p1, p2 = Pd[:N], Pd[N:]; pp = 1 - (1 - p1) * (1 - p2); print("\nlist            pairs   share p>0.2   p>0.5   p>0.8  mean p | of the weak (canonical), of the strong: share p>0.2")
for i, l in enumerate(ALL6): k = lab == i; y = P[l]["gN"] / A0["canonical"]; q = pp[k]; print("%-16s %6d  %.3f         %.3f   %.3f   %.3f  | %.3f %.3f" % (NAME[l], k.sum(), (q > .2).mean(), (q > .5).mean(), (q > .8).mean(), q.mean(), (q[y < 1] > .2).mean() if (y < 1).any() else np.nan, (q[y > 4] > .2).mean()))
print("\nshare of stars that show as doubles (mean p), by brightness:", {"%g-%g" % b: round(float(Pd[good & (ms >= b[0]) & (ms < b[1])].mean()), 3) for b in BM})
k = good & (xs > .1); print("stars more than 0.1 too red: %d; p > 0.8 %.2f, p < 0.2 %.2f; by brightness p>0.8:" % (k.sum(), (Pd[k] > .8).mean(), (Pd[k] < .2).mean()), {"%g-%g" % b: round(float((Pd[k & (ms >= b[0]) & (ms < b[1])] > .8).mean()), 2) for b in BM})
o = 0; out = {}
for l in ALL6: s = slice(o, o + n[l]); out.update({l + "|p": np.stack([p1[s], p2[s]]), l + "|r": np.stack([r[:N][s], r[N:][s]]), l + "|w": np.stack([wid[:N][s], wid[N:][s]]), l + "|x": x[:, s], l + "|b": np.stack([sl[:N][s], sl[N:][s]]), l + "|k": np.stack([LK[:N][s], LK[N:][s]])}); o += n[l]
q = good[:N] & (pp < .2) & np.isfinite(x).all(0); print("the two residuals of a pair go together (rank), pairs that do not show:", [round(float(np.corrcoef(np.argsort(np.argsort(t[:N][q & (abs(M[0] - M[1]) >= a) & (abs(M[0] - M[1]) < b)])), np.argsort(np.argsort(t[N:][q & (abs(M[0] - M[1]) >= a) & (abs(M[0] - M[1]) < b)])))[0, 1]), 2) for a, b in ((0, .5), (.5, 1), (1, 2), (2, 9))])
np.savez(os.path.join(TMP, "sign.npz"), line=np.array(X), LG=LG, LT=np.array(LT), **out)
