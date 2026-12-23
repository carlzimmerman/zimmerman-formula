"""Company: light bending of all OTHER halos round equally lone galaxies of the simulated universe, per bin and ring. -> _external_data/clf5_blind/company.npz
All other central halos within 2 Mpc on the sky and 15 Mpc in depth, NFW cut at the virial radius, concentration 9 (M/1e12)^-0.1, plus stars as points."""
from b_common import *
from scipy.spatial import cKDTree
BOX = 250.; a_, h_ = .842842, .678; K2 = 1e3 * a_ / h_; HK = 100 * h_ * np.sqrt(.307 / a_ ** 3 + .693) / 1e3       # kpc per box unit; km/s per kpc
g = np.load(SIM); P, V, lm, M, Rv, cen = (g[k] for k in ("P", "V", "lm", "M", "Rv", "cen")); P = P.astype(float) % BOX; V = V.astype(float); n = len(lm); hosts = np.flatnonzero(cen)
s = cen & (np.abs(np.log10(M) - 12) < .1); KV = np.median(Rv[s] / M[s] ** (1 / 3.)); print(f"box of {n:,} galaxies; virial radius = {KV * 1e4:.1f} kpc (M/1e12)^(1/3); spread {np.std(Rv[s] / M[s] ** (1 / 3.)) / KV:.4f}")
Z = np.load(os.path.join(W, "lens.npz")); MB = np.arange(10.3, 11.501, .05)
grid = np.linspace(0, 1, 2001)
def draw(M, rng, k):
    """k projected radii in units of the virial radius for each halo, NFW"""
    c = 9 * (M / 1e12) ** -.1; f = lambda x: np.log1p(x) - x / (1 + x); u = (np.arange(k)[None] + rng.random((len(M), k))) / k * f(c)[:, None]; x = np.sqrt(2 * u) + u
    for _ in range(12): x = np.maximum(x - (f(x) - u) * (1 + x) ** 2 / np.maximum(x, 1e-9), 1e-9)
    mu = rng.uniform(-1, 1, x.shape); return x / c[:, None] * np.sqrt(1 - mu ** 2)
def ringsum(sp, w):
    """per ring, exact ring average for point masses w at distances sp (kpc), Msun/pc^2, summed over the last axis"""
    out = np.zeros(sp.shape[:-1] + (len(ED) - 1,))
    for j, (a, b) in enumerate(zip(ED[:-1], ED[1:])): out[..., j] = np.sum(w * (np.where(sp < b, 2 * np.log(b / np.clip(sp, a, None)), 0) - ((sp > a) & (sp < b))), -1) / (np.pi * (b * b - a * a)) / 1e6
    return out
def main(depth=15e3, iso=.4, isou=.4, seed=1, np_=64, cap=2500, reach=2000.):
    rng = np.random.default_rng(seed); ms = rng.random(n) < .81; T_, L_, B_, SAT, MH, OWN = [], [], [], [], [], []; cnt = np.zeros(4)
    for ax in range(3):
        e = [k for k in range(3) if k != ax]; X = P[:, e] * K2; zs = ((P[:, ax] * K2 + (V[:, ax] + rng.normal(0, 10, n)) / HK) % (BOX * K2)); zr = P[:, ax] * K2; BK = BOX * K2; X = np.minimum(X, BK * (1 - 1e-9)); d1 = lambda d: d - BK * np.round(d / BK)
        big = np.flatnonzero(lm > 9.7); T = cKDTree(X[big], boxsize=BK); TH = cKDTree(X[hosts], boxsize=BK)
        for b in range(4):
            c = np.flatnonzero(ms & (lm >= BINS[b]) & (lm < BINS[b + 1])); c = rng.permutation(c)[:cap * 3]; keep = np.zeros(len(c), bool)
            for q0 in range(0, len(c), 1000):
                for t, (k, nb) in enumerate(zip(c[q0:q0 + 1000], T.query_ball_point(X[c[q0:q0 + 1000]], 1000.))):
                    j = big[np.array(nb)]; j = j[j != k]; dv = d1(zs[j] - zs[k]) * HK; R = np.hypot(*d1(X[j] - X[k]).T); keep[q0 + t] = not (np.any(ms[j] & (np.abs(dv) < 1500) & (lm[j] > lm[k] - iso)) or np.any(~ms[j] & (R < 300) & (lm[j] > lm[k] - isou)))
            # unmeasured galaxies: at any depth, as in the sky
            cnt[b] += keep.mean() / 3; c = c[keep][:cap]; res = np.zeros((len(c), len(ED) - 1))
            for q0 in range(0, len(c), 500):
                cc = c[q0:q0 + 500]; nb = TH.query_ball_point(X[cc], reach); m = np.array([len(x) for x in nb]); I = np.repeat(np.arange(len(cc)), m); J = hosts[np.concatenate(nb).astype(int)]; k = (J != cc[I]) & (np.abs(d1(zr[J] - zr[cc[I]])) < depth); I, J = I[k], J[k]; D = np.hypot(*d1(X[J] - X[cc[I]]).T); r = draw(M[J].astype(float), rng, np_) * Rv[J][:, None]; ph = rng.uniform(0, 2 * np.pi, r.shape); sp = np.sqrt(np.maximum(D[:, None] ** 2 + r ** 2 + 2 * D[:, None] * r * np.cos(ph), 1e-6)); y = ringsum(sp, (M[J] / np_)[:, None].astype(float)) + ringsum(D[:, None], (10 ** lm[J])[:, None])
                np.add.at(res, q0 + I, y)
            T_.append(res); L_.append(lm[c]); B_.append(np.full(len(c), b)); SAT.append(~cen[c]); MH.append(M[c])
    T_, L_, B_, SAT, MH = map(np.concatenate, (T_, L_, B_, SAT, MH)); C, E, mh, sat = np.zeros((4, len(ED) - 1)), np.zeros((4, len(ED) - 1)), np.zeros(4), np.zeros(4)
    for b in range(4):
        k = B_ == b; d = np.histogram(Z["lm"], MB)[0].astype(float); s_ = np.histogram(L_[k], MB)[0]; w = np.divide(d, s_, out=np.zeros(len(d)), where=s_ > 0)[np.clip(((L_[k] - 10.3) / .05).astype(int), 0, len(d) - 1)]; w /= w.sum(); C[b] = w @ T_[k]; E[b] = np.sqrt(w ** 2 @ (T_[k] - C[b]) ** 2); mh[b] = np.exp(w @ np.log(MH[k])); sat[b] = w @ SAT[k]
        print(f"bin {b}: lone share {cnt[b]:.3f}, used {k.sum():,}, satellites {sat[b]:.3f}, geometric mean own halo {mh[b]:.2e}; company " + " ".join(f"{x:.2f}" for x in C[b]) + "  noise " + " ".join(f"{x:.2f}" for x in E[b]), flush=True)
    return C, E, mh, dict(T=T_, L=L_, B=B_, SAT=SAT, MH=MH)
if __name__ == "__main__":
    o = {}
    for nm, kw in (("main", {}), ("lone06", dict(iso=.6, isou=.6)), ("depth30", dict(depth=30e3, seed=2))): print(nm); C, E, mh, t = main(**kw); o.update({nm: C, nm + "_e": E, nm + "_mh": mh})
    np.savez(os.path.join(W, "company.npz"), KV=KV, **o)
