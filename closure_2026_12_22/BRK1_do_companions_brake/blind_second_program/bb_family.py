"""BRK1 blind: N(mass ratio, distance, host mass) for all strengths of braking, for one choice of tides and loss. Written to big files. No sky here.
Worlds: halo braking K (total constant) with the host's stars braking at the constant A0; then 'none' (nothing brakes), 'stars' (K = 0, stars at A0), 'stars10' (K = 0, stars at 10 A0)."""
from bb_model import *
from bb_model import _z
A0 = .53                                                                                      # set by known answer 1 (bb_known1.out: tracked satellites, arrivals as published, tides 0.9)
WORLDS = [(k, A0) for k in KG] + [(0., 0.), (0., 10 * A0)]                                 # KG[0] = 0 is 'stars only'
VAR = dict(main=dict(alpha=.9), tide_half=dict(alpha=.45), tide_more=dict(alpha=1.35), lost_006=dict(alpha=.9, lost=.006), lost_05=dict(alpha=.9, lost=.05))


def one(a):
    v, g, N, seed = a; A = arrive(g, 10 ** g, N, seed); h = [hist(A, run(A, 10 ** g, K, S, **VAR[v])[0], 10 ** g) for K, S in WORLDS]
    return [y[0] for y in h], [y[1] for y in h]


def big(n=60000, seeds=(1, 2)):
    """the main orbits again with other random arrivals, three times as many as in 'main', then averaged with 'main': less Monte Carlo noise (repair after the first sky fit, whose curve in f showed steps of about 5 in -2 ln L)"""
    def make():
        from multiprocessing import get_context
        lib(); T, w = 40000 * family("main")[0], 40000
        for sd in seeds:
            with get_context("fork").Pool(2) as p: r = p.map(one, [("main", g, n, sd) for g in GRID_M], chunksize=1)
            T = T + n * np.array([x[0] for x in r]).swapaxes(0, 1); w += n
        return T / w, 0 * T
    return L.cached("fam_big", make)


def family(v, N=None):
    if v == "big": return big()
    if v == "times": return times()
    def make():
        from multiprocessing import get_context
        n = N or (40000 if v == "main" else 20000); lib()
        with get_context("fork").Pool(2) as p: r = p.map(one, [(v, g, n, 0) for g in GRID_M], chunksize=1)
        return np.array([x[0] for x in r]).swapaxes(0, 1), np.array([x[1] for x in r]).swapaxes(0, 1)      # world, host mass, mass ratio, distance
    return L.cached("fam_" + v, make)


def times(n=200000):
    """the same table without any orbit of mine: published merging times (Boylan-Kolchin, Ma & Quataert 2008) divided by f; no dependence on distance, no stripping, stars do not brake"""
    def make():
        T = []
        for g in GRID_M:
            M0 = 10 ** g; A = arrive(g, M0, n); M = np.interp(A["z"], _z, grow(M0)); c = np.clip(cvir(M, A["z"]), 2.5, 30); Rv = rvir(M, A["z"]); rs = Rv / c; m0 = M / mu(c); phi = lambda r: -G * m0 * np.log1p(r / rs) / r; V2 = lambda r: G * m0 * mu(r / rs) / r
            E = .5 * (A["vr"] ** 2 + A["vt"] ** 2) + phi(A["r"]); lo, hi = .001 * Rv, 6 * Rv
            for _ in range(50): r = np.sqrt(lo * hi); k = .5 * V2(r) + phi(r) < E; lo, hi = np.where(k, r, lo), np.where(k, hi, r)
            et = np.clip(A["r"] * A["vt"] / (r * np.sqrt(V2(r))), 0, 1); q = A["m"] / M; tm = .216 * q ** -1.3 / np.log(1 + 1 / q) * np.exp(1.9 * et) * np.minimum(r / Rv, 2.) * np.sqrt(Rv ** 3 / (G * M)) * TU
            T.append([np.repeat(np.histogram(A["lmu"][k], MUE, weights=A["w"][k])[0][:, None], len(XE) - 1, 1) for K, S in WORLDS for k in [A["t"] * K / A0 < tm]])
        T = np.array(T).swapaxes(0, 1); return T, 0 * T
    return L.cached("fam_times", make)


if __name__ == "__main__":
    for v in sys.argv[1:] or VAR: t = time.time(); T, e = family(v); print(v, T.shape, f"{time.time() - t:.0f} s", flush=True)
