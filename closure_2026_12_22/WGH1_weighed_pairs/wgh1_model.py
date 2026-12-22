"""WGH1 step 2: the lensing round both members of MGP1's simulated pairs, four recipes (section 4). No shear. python3 -B wgh1_model.py -> model.npz (outside git), wgh1_model.out"""
from wgh1_core import *; nf = lambda x: np.log1p(x) - x / (1 + x); LR = np.geomspace(4, 1300, 48); PH = (np.arange(20) + .5) * np.pi / 20; cM = lambda M: 9 * (M / 1e12) ** -.1; c9 = lambda M: np.full(len(M), 9.); nb = len(RC)
def sg(x): x = np.maximum(x, 1e-4); y = np.where(np.abs(x - 1) < 1e-4, 1.0001, x); s = np.sqrt(np.abs(y * y - 1)); return (1 - np.where(y < 1, np.arccosh(1 / np.minimum(y, 1)), np.arccos(1 / np.maximum(y, 1))) / s) / (y * y - 1)
def halo(M, Rv, s, cc):
    """NFW, centre s kpc off the axis: excess surface density at RC, Msun/pc^2"""
    rs = Rv / cc; A = M / (2 * np.pi * rs ** 2 * nf(cc)); out = np.zeros((len(M), nb)); dl = np.diff(np.log(LR))
    for a in range(0, len(M), 4000):
        k = slice(a, a + 4000); r = np.sqrt(np.maximum(LR[None, :, None] ** 2 + s[k, None, None] ** 2 - 2 * LR[None, :, None] * s[k, None, None] * np.cos(PH), 1)); S = sg(r / rs[k, None, None]).mean(2) * A[k, None]; f = S * LR ** 2; c0 = S[:, :1] * LR[0] ** 2 / 2; D = 2 * np.concatenate([c0, c0 + np.cumsum(.5 * (f[:, 1:] + f[:, :-1]) * dl, 1)], 1) / LR ** 2 - S
        for i, x in enumerate(RC): j = np.searchsorted(LR, x) - 1; w = np.log(x / LR[j]) / np.log(LR[j + 1] / LR[j]); out[k, i] = (1 - w) * D[:, j] + w * D[:, j + 1]
    return out / 1e6
S = sim(); g = simbase(); P_, M, Rv, cen, lm = g["P"].astype(float) % BOX, g["M"].astype(float), g["Rv"].astype(float), g["cen"], g["lm"].astype(float); wr = lambda x: x - BOX * np.round(x / BOX); host = np.arange(len(lm)); CE, st = np.flatnonzero(cen), np.flatnonzero(~cen); hv = CE[M[CE] > 10 ** 11.8]; dd, jj = cKDTree(P_[hv], boxsize=BOX).query(P_[st], k=8, distance_upper_bound=2500 / K2); j2 = np.where(jj < len(hv), jj, 0); f = np.where(jj < len(hv), dd * K2 / Rv[hv[j2]], 99.); b = f.argmin(1); ok = f[np.arange(len(st)), b] < 1.5; host[st[ok]] = hv[j2[np.arange(len(st)), b]][ok]
a, b = S["a"], S["b"]; d = wr(P_[b] - P_[a]) * K2; RR = np.array([np.hypot(*np.delete(d, x, 1).T) for x in range(3)]); ax = np.abs(RR - S["R"]).argmin(0); assert np.abs(RR - S["R"]).min(0).max() < .01; star = lambda i: 10 ** lm[i][:, None] / np.pi / RC ** 2 / 1e6; keep = np.array([[y for y in range(3) if y != x] for x in range(3)])[ax]
def off(x, y): v = wr(P_[x] - P_[y]); t = np.arange(len(x)); return np.hypot(v[t, keep[:, 0]], v[t, keep[:, 1]]) * K2
def around(i, j, cf, sub, nbr):
    hi, hj = host[i], host[j]; same, si, sj = hi == hj, hi != i, hj != j; z0 = np.zeros(len(i)); own = lambda s, k, h: np.where(s, np.minimum(M[k], .5 * M[h]), 0) * sub
    T = halo(M[hi] - own(si, i, hi) - own(same & sj, j, hi), Rv[hi], off(i, hi), cf(M[hi])) + halo(np.where(same, 1e-3, M[hj] - own(sj, j, hj)), Rv[hj], off(i, hj), cf(M[hj])) + star(i)
    if sub: T += halo(np.where(si, M[i], 1e-3), Rv[i], z0, cf(M[i])) + halo(np.where(sj, M[j], 1e-3), Rv[j], S["R"], cf(M[j]))
    if nbr:
        for x in range(3):
            e = [y for y in range(3) if y != x]; t = np.flatnonzero(ax == x); q = cKDTree(P_[CE][:, e], boxsize=BOX).query_ball_point(P_[i[t]][:, e], 2000 / K2, workers=4); m = np.array([len(v) for v in q]); I = np.repeat(t, m); J = CE[np.concatenate([np.array(v, int) for v in q])]; k = (J != hi[I]) & (J != hj[I]) & (np.abs(wr(P_[J, x] - P_[i[I], x])) * K2 < 15000); I, J = I[k], J[k]; v = halo(M[J], Rv[J], np.hypot(*wr(P_[J][:, e] - P_[i[I]][:, e]).T) * K2, cf(M[J])); T += np.array([np.bincount(I, v[:, r], len(i)) for r in range(nb)]).T
    return T
own = lambda i, j: halo(M[i], Rv[i], np.zeros(len(i)), c9(M[i])) + halo(M[j], Rv[j], S["R"], c9(M[j])) + star(i); F = {"main": lambda i, j: around(i, j, cM, True, True), "concentration 9": lambda i, j: around(i, j, c9, True, True), "hosts only": lambda i, j: around(i, j, cM, False, True), "own mass": own}; T = np.array([F[k](a, b) + F[k](b, a) for k in RECIPES]) / 2; L = [f"{len(a)} simulated pairs, satellites with a host {ok.mean():.3f}; mean signal per member in Msun/pc^2 at {np.round(RC).tolist()} kpc"] + [f"{k:16s} " + " ".join(f"{x:5.1f}" for x in t.mean(0)) for k, t in zip(RECIPES, T)]
np.savez(OUTD + "/model.npz", T=T, R=S["R"], l1=S["l1"], l2=S["l2"], red=S["red"]); print("\n".join(L)); open(HERE + "/wgh1_model.out", "w").write("\n".join(L) + "\n")
