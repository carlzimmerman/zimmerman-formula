"""FLW1: discs and supernovae as gauges of streams. A disc put at cz / 70 when it is truly farther has too little mass, so it turns faster than the law asks: miss = s x log10(true distance x 70 / cz), s = how the law's own speed goes with distance.
One pooled regression: the misses of five sets of radio discs (KMP3W's three fresh ones, KMP1B's two old ones; W20), each with its own clean-up terms, error steps, side of the sky x tenth of distance levels and crowding term, on s x (each map's log ratio) and on a free outside flow (three terms, one for each axis)."""
import os, sys; HERE_ = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE_, os.path.join(HERE_, "..", "SND1_supernova_distances_in_crowds")]; from snd1_lib import *; import flw1_map as M; HERE = HERE_; OUT.clear(); PS = M.PS; TAG = ["one", "edge", "cf4", "oldF", "oldA"]; G_ = M.Grid()
def maps(): return {p: (lambda z: (z["U"], z["d"]))(np.load(M.PF + f"/map_{p}.npz")) for p in PS}
class Set: pass
def discs(ft="canonical", how="W20", keep=None, cut=3.):
    """each set at cz / 70 with everything but the streams ready; the misses sit in .e (in units of their error)"""
    F, O = fresh(), old(); src = {"one": (F["one"], "one"), "edge": (F["edge"], "edge"), "cf4": (F["cf4"], "cf4"), "oldF": (O["F"].reset_index(drop=True), "F"), "oldA": (O["A"].reset_index(drop=True), "A")}; o = []
    for tag, (d, s) in src.items():
        D0 = np.asarray(cmb(d.ra, d.dec, d.cz)) / 70; dl = 2 * np.log10(np.maximum(D0, 5) / d.D.values); x = d.copy(); x["D"] = np.maximum(D0, 5.); x["lms"] += dl; x["lmhi"] += dl; x["mb"], x["x"] = L.mbx(x.lms, x.lmhi); k = np.asarray((D0 >= 20) & (D0 <= 120) & (x.mb >= 9) & (x.mb <= 11.5)); k = k if keep is None else k & np.asarray(keep(d, D0, tag)); x = x[k].reset_index(drop=True); p = prep(x, s, ft, how=how, cut=cut); q = Set(); q.tag, q.P, q.e, q.sp = tag, p, p.u_, p.s; up = x.copy(); up["lms"] += .02; up["lmhi"] += .02; q.resp = (L.forecast(up.assign(mb=L.mbx(up.lms, up.lmhi)[0], x=L.mbx(up.lms, up.lmhi)[1]), "A" if s == "A" else "F", FT[ft])[0] - p.ll) / .01; q.u = B.unit(x.ra, x.dec); q.cz = 70 * x.D.values; q.y = crowd(x.ra, x.dec, x.D.values, x.cz.values, arcmin=1., dv=300.); q.pos = q.u * x.D.values[:, None]; t = p.S / p.s; q.Z = np.c_[t * q.y, t, p.X / p.s[:, None], L.dummies(p.g)]; o.append(q)
    return o
def attach(sets, mp, g=G_):
    for q in sets: q.r = {p: M.ratio(g, U, d, q.u, q.cz) for p, (U, d) in mp.items()}
def out_of(Z, V, w=None):
    Z = Z if w is None else Z * w[:, None]; n = np.sqrt((Z ** 2).sum(0)); Z = Z[:, n > 1e-9] / n[n > 1e-9]; return V - Z @ np.linalg.lstsq(Z, V, rcond=1e-10)[0]
def table_(sets, e=None):
    """misses and regressors with each set's own terms taken out: columns = one for each p, then the outside flow x, y, z (per 100 km/s)"""
    E, R, C = [], [], []
    for i, q in enumerate(sets):
        f = q.resp / q.sp; A = np.c_[np.stack([f * q.r[p] for p in PS], 1), -(f / q.cz * 100 / np.log(10))[:, None] * q.u]; m = q.e if e is None else e[i]; res = out_of(q.Z, np.c_[m, A]); E.append(res[:, 0]); R.append(res[:, 1:]); C.append(q.pos)
    return np.concatenate(E), np.concatenate(R), np.concatenate(C)
def normal(E, R, c=None):
    """sums for each cube (or one for all), so that every fit after is a small matrix"""
    A = np.c_[E, R]; 
    if c is None: return A.T @ A
    m = c.max() + 1; return np.stack([[np.bincount(c, A[:, i] * A[:, j], m) for j in range(A.shape[1])] for i in range(A.shape[1])]).transpose(2, 0, 1)
FLOW = [1 + len(PS) + i for i in range(3)]
def fits(N, flow=True):
    """from the sums: amplitude b and chi-square for each p, best p, and (p = 1, p = 0.5) fitted together"""
    fl = FLOW if flow else []; o = {}; b, c2 = [], []
    for i in range(len(PS)): k = [1 + i] + fl; s = np.linalg.solve(N[np.ix_(k, k)], N[k, 0]); b.append(s[0]); c2.append(N[0, 0] - s @ N[k, 0])
    k = [1 + PS.index(1.), 1 + PS.index(.5)] + fl; s = np.linalg.solve(N[np.ix_(k, k)], N[k, 0]); c2 = np.array(c2); k0 = fl; base = N[0, 0] - (np.linalg.solve(N[np.ix_(k0, k0)], N[k0, 0]) @ N[k0, 0] if fl else 0); pf = np.linspace(PS[0] - .5, PS[-1] + .5, 401); cf = np.polyval(np.polyfit(PS, c2, 3), pf); inside = (pf >= PS[0]) & (pf <= PS[-1]); best = pf[inside][np.argmin(cf[inside])]; return dict(b=np.array(b), c2=c2, base=base, p=best, pair=s[:2], flow=s[2:])
def cubes_(pos, side=40., rng=None): rng = np.random.default_rng(3) if rng is None else rng; c = np.floor(pos / side + rng.random(3)).astype(int); return np.unique(c, axis=0, return_inverse=True)[1].ravel()
def errors(E, R, pos, nb=400, side=40., flow=True, seed=3):
    rng = np.random.default_rng(seed); P, PR, B1, DC = [], [], [], []
    for t in range(4):
        N = normal(E, R, cubes_(pos, side, rng)); m = len(N)
        for _ in range(nb // 4): f = fits(np.einsum("i,ijk->jk", rng.multinomial(m, np.full(m, 1 / m)).astype(float), N), flow); P.append(f["p"]); PR.append(f["pair"]); B1.append(f["b"]); DC.append(f["c2"][PS.index(.5)] - f["c2"][PS.index(1.)])
    return dict(p=np.array(P), pair=np.array(PR), b=np.array(B1), dc=np.array(DC))
def save(name): open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")
