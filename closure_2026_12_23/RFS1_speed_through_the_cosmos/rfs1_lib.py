"""RFS1: does the law's scale know a galaxy's speed through the cosmic rest frame?
Discs: the five sets of SND2's A1 (three fresh, two old), distances from the stream map that supernovae back. Speed: the same map's full three-part velocity at each disc's place, in the frame of the cosmic background. x = (speed / 600 km/s)^2.
Fit: miss of log speed / error = S / error x [m + q y + b x + ...] + each set's own terms and levels. b = change of log10 a0 for each unit of x; beta = 10^b - 1 = change of a0 between rest and 600 km/s."""
import os, sys; HERE_ = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE_, os.path.join(HERE_, "..", "SND2_discs_on_tested_distances")]; from snd2_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); OUT.clear(); W0 = 600.
def vel(u, D):
    """map velocity (km/s, J2000 axes, background frame) at distance D in Mpc for h = 0.7"""
    X = u * (np.asarray(D) * .7)[:, None]; return np.stack([MP.beta * MP.at(MP.v[i], X) + MP.vext[i] for i in range(3)], 1)
class Set: pass
def sets(ft="canonical", how="W20", mode="map", lo=20, hi=120, cut=3., extra=(), sig=300.):
    F, O = fresh(), old(); src = {"one": (F["one"], "one"), "edge": (F["edge"], "edge"), "cf4": (F["cf4"], "cf4"), "oldF": (O["F"].reset_index(drop=True), "F"), "oldA": (O["A"].reset_index(drop=True), "A")}; o = []
    for tag, (d, s) in src.items():
        D0 = np.asarray(cmb(d.ra, d.dec, d.cz)) / 70; D = np.maximum(D0 * 10 ** (mapratio(d.ra, d.dec, D0 * 70, sig=sig) if mode == "map" else 0.), 5.); dl = 2 * np.log10(D / d.D.values); x = d.copy(); x["D"] = D; x["lms"] += dl; x["lmhi"] += dl; x["mb"], x["x"] = L.mbx(x.lms, x.lmhi); Y = crowd(d.ra, d.dec, D0, d.cz.values, arcmin=1., dv=300.); k = np.asarray((D0 >= lo) & (D0 <= hi) & (x.mb >= 9) & (x.mb <= 11.5)); x = x[k].reset_index(drop=True)
        q = Set(); q.tag, q.P, q.y = tag, prep(x, s, ft, how=how, cut=cut, extra=extra), Y[k]; q.e, q.sp, q.S, q.g = q.P.u_, q.P.s, q.P.S, q.P.g; q.u = B.unit(x.ra, x.dec); q.D = x.D.values; q.pos = q.u * q.D[:, None]; q.v = vel(q.u, q.D); q.x = (q.v ** 2).sum(1) / W0 ** 2; q.d = x; o.append(q)
    return o
def out_of(Z, V): n = np.sqrt((Z ** 2).sum(0)); Z = Z[:, n > 1e-9] / n[n > 1e-9]; return V - Z @ np.linalg.lstsq(Z, V, rcond=1e-10)[0]
def table_(Q, regs, e=None, use=None):
    """regs(q) -> list of columns in units of log10 a0; each set's own terms, mean response and levels are taken out of everything first"""
    E, R, C = [], [], []
    for i, q in enumerate(Q):
        k = np.ones(len(q.e), bool) if use is None else use(q); t = (q.S / q.sp)[k]; A = np.stack([t * np.asarray(c)[k] for c in regs(q)], 1); m = (q.e if e is None else e[i])[k]; Z = np.c_[t, q.P.X[k] / q.sp[k][:, None], L.dummies(q.g[k])]; r = out_of(Z, np.c_[m, A]); E.append(r[:, 0]); R.append(r[:, 1:]); C.append(q.pos[k])
    return np.concatenate(E), np.concatenate(R), np.concatenate(C)
def solve(E, R): return np.linalg.lstsq(R, E, rcond=None)[0]
def cubes_(pos, side, rng): c = np.floor(pos / side + rng.random(3)).astype(int); return np.unique(c, axis=0, return_inverse=True)[1].ravel()
def fit(Q, regs, e=None, use=None, nb=400, side=40., seed=3):
    """best values; error = the larger of whole cubes drawn again and of misses dealt out again among like discs (same set, side of the sky, tenth of distance)"""
    E, R, X = table_(Q, regs, e, use); b = solve(E, R); rng = np.random.default_rng(seed); BB = []
    for _ in range(4):
        c = cubes_(X, side, rng); m = c.max() + 1; p = R.shape[1]; A = np.stack([np.bincount(c, R[:, i] * R[:, j], m) for i in range(p) for j in range(p)], 1).reshape(m, p, p); r = np.stack([np.bincount(c, R[:, i] * E, m) for i in range(p)], 1); w = rng.multinomial(m, np.full(m, 1 / m), nb // 4).astype(float); BB.append(np.linalg.solve(np.einsum("ij,jkl->ikl", w, A), (w @ r)[:, :, None])[:, :, 0])
    BB = np.concatenate(BB); SH = []
    for _ in range(nb // 2): SH.append(solve(*table_(Q, regs, [q.e[L.perm(q.g, rng)] for q in Q] if use is None else [shuffled(q, use(q), rng) for q in Q], use)[:2]))
    SH = np.array(SH); return dict(b=b, err=np.maximum(BB.std(0), SH.std(0)), cubes=BB.std(0), shuffle=SH.std(0), cov=np.cov(BB.T), n=len(E))
def shuffled(q, k, rng): o = q.e.copy(); i = np.flatnonzero(k); o[i] = q.e[i][L.perm(np.unique(q.g[i], return_inverse=True)[1], rng)]; return o
main = lambda q: [q.x, q.y]
def beta(b): return 10 ** np.asarray(b) - 1
def save(name): open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")
