"""SUR1: what in the surroundings does a0 follow? Discs, distances, clean-up as RFS1 (10,728 radio discs). Read by a joint robust fit that gives back all of a planted change (ALS1's audit of 24 December), not by the old pull-in.
Variables at each disc, from SND2's map (smoothed over 4 Mpc/h): dm = matter overdensity = light x 0.43 / 0.516;
 E = log10(local over mean expansion rate) = log10(1 + 0.258 (1 - (1 + dm)^(2/3))), never below 0.3 of the mean;   T = 0.5 log10(0.3 (1 + dm) + 0.7), local total density;
 P = depth of the well made by large scales, (1000 km/s)^2, with the outside flow's own slope, zero = the mean of the map."""
import os, sys; ME = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(ME, "..", "..", "closure_2026_12_23", "RFS1_speed_through_the_cosmos")); from rfs1_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); OUT.clear(); F_ = .516
_k, _kz = 2 * np.pi * np.fft.fftfreq(S.N, S.H), 2 * np.pi * np.fft.rfftfreq(S.N, S.H); K2 = _k[:, None, None] ** 2 + _k[None, :, None] ** 2 + _kz[None, None] ** 2; K2[0, 0, 0] = 1; DK = np.fft.rfftn(MP.d); CHI = np.fft.irfftn(DK / K2 * 100, s=(S.N,) * 3).astype(np.float32)
def smooth(R): return np.fft.irfftn(DK * np.exp(-.5 * K2 * max(R * R - 16., 0)), s=(S.N,) * 3).astype(np.float32)
EOf = lambda dm: np.log10(np.maximum(1 + F_ / 2 * (1 - (1 + dm) ** (2 / 3)), .3)); TOf = lambda dm: .5 * np.log10(.3 * (1 + dm) + .7)
def dens(u, D, F=None): X = u * (np.asarray(D) * .7)[:, None]; return np.maximum(MP.at(MP.d if F is None else F, X) * MP.beta / F_, -.9)
def depth(u, D): X = u * (np.asarray(D) * .7)[:, None]; return 87.3 * (MP.beta * MP.at(CHI, X) + X @ MP.vext) / 1e6
def fill(Q, R=None):
    F = None if R is None else smooth(R)
    for q in Q: q.dm = dens(q.u, q.D, F); q.E, q.T, q.P_ = EOf(q.dm), TOf(q.dm), depth(q.u, q.D)
    return Q
class Joint:
    """miss of log speed = S (m + sum of c_i r_i) + own terms and levels of each set; pull-in by weights inside the one fit (1.5 spreads)"""
    def __init__(s, Q, regs, use=None, e=None):
        s.t = []; s.pos = []
        for i, q in enumerate(Q):
            k = np.ones(len(q.e), bool) if use is None else use(q); Z = np.c_[q.S, q.P.X, L.dummies(q.g)][k]; n = np.sqrt((Z ** 2).sum(0)); m = (q.P.e if e is None else e[i])[k]; s.t.append((np.c_[m, np.stack(regs(q), 1)[k] * q.S[k][:, None]], Z[:, n > 1e-9] / n[n > 1e-9], (1 / q.sp)[k])); s.pos.append(q.pos[k])
        s.pos = np.concatenate(s.pos); s.fit()
    def fit(s, it=12):
        h = [np.ones(len(w)) for _, _, w in s.t]
        for _ in range(it):
            V = [];
            for (Y, Z, w), hh in zip(s.t, h): a = w * np.sqrt(hh); V.append((Y - Z @ np.linalg.lstsq(Z * a[:, None], Y * a[:, None], rcond=1e-10)[0], a, w))
            A = np.concatenate([v * a[:, None] for v, a, _ in V]); s.b = np.linalg.lstsq(A[:, 1:], A[:, 0], rcond=None)[0]; h = [np.minimum(1, 1.5 / np.maximum(np.abs((v[:, 0] - v[:, 1:] @ s.b) * w), 1e-9)) for v, a, w in V]
        s.A = A; return s.b
    def cubes(s, side, nb=400, seed=3):
        rng = np.random.default_rng(seed); p = s.A.shape[1] - 1; R, E = s.A[:, 1:], s.A[:, 0]; o = []
        for _ in range(4): c = cubes_(s.pos, side, rng); m = c.max() + 1; a = np.stack([np.bincount(c, R[:, i] * R[:, j], m) for i in range(p) for j in range(p)], 1).reshape(m, p, p); r = np.stack([np.bincount(c, R[:, i] * E, m) for i in range(p)], 1); w = rng.multinomial(m, np.full(m, 1 / m), nb // 4).astype(float); o.append(np.linalg.solve(np.einsum("ij,jkl->ikl", w, a), (w @ r)[:, :, None])[:, :, 0])
        return np.concatenate(o).std(0)
def dealt(q, rng, k=None):
    """misses with the set's own terms out, dealt out again among like discs"""
    Z = np.c_[q.S, q.P.X, L.dummies(q.g)]; n = np.sqrt((Z ** 2).sum(0)); Z = Z[:, n > 1e-9] / n[n > 1e-9]; w = 1 / q.sp; r = q.P.e - Z @ np.linalg.lstsq(Z * w[:, None], q.P.e * w, rcond=1e-10)[0]; z = r * w; o = z.copy(); g = q.g if k is None else q.g * 2 + k; return z[L.perm(np.unique(g, return_inverse=True)[1], rng)] / w
def save(name): open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")
