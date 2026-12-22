#!/usr/bin/env python3
"""GOC1: annulus means of the pressure map around every selected cluster, at random empty places, and at places 1 to 3 degrees away.
    python3 goc1_extract.py  -> cache/y_<kind>.npz     (about 10 s, 6 workers)      Adopts nothing."""
from goc1_lib import *; from multiprocessing import Pool; import time
C = catalogue(); I = select(C, zlo=.034); os.makedirs(os.path.join(HERE, "cache"), exist_ok=True); big = np.where((C["th"] > 0) & (C["pc"] < .5) & np.isfinite(C["th"]))[0]
def one(a):
    kind, i = a; ra, de, th = C["ra"][i], C["de"][i], C["th"][i]; m = _M["ComptonY_deproj_cib_1.0_10.7" if kind == "dust" else "ComptonY"]
    if kind in ("real", "dust"): return annuli(m, ra, de, th)
    if kind == "masked":
        j = big[big != i]; d = np.hypot(((C["ra"][j] - ra + 180) % 360 - 180) * math.cos(math.radians(de)), C["de"][j] - de) * 60; j = j[(d < 9 * th) & (d > .5 * th)]; return annuli(m, ra, de, th, (C["ra"][j], C["de"][j], C["th"][j]))
    rs = np.random.default_rng([20261221, 7 if kind == "random" else 8, int(i)])
    for _ in range(30):
        k = I[rs.integers(len(I))] if kind == "random" else i; ang, sep = rs.uniform(0, 2 * np.pi), rs.uniform(2, 5) if kind == "random" else rs.uniform(1, 3); d2 = C["de"][k] + sep * math.sin(ang); r2 = (C["ra"][k] + sep * math.cos(ang) / math.cos(math.radians(C["de"][k]))) % 360
        if -61 < d2 < 3:
            r = annuli(m, r2, d2, th)
            if r is not None and r[1].min() >= .9: return r
    return None
def init(): global _M; _M = {k: YMap(k) for k in ("ComptonY", "ComptonY_deproj_cib_1.0_10.7")}
if __name__ == "__main__":
    t = time.time()
    with Pool(6, init) as p:
        for kind in sys.argv[1:] or ("real", "dust", "masked", "random", "moved"):
            r = p.map(one, [(kind, int(i)) for i in I], chunksize=20); ok = np.array([x is not None and x[1].min() >= .9 and np.isfinite(x[2]) for x in r]); np.savez_compressed(os.path.join(HERE, "cache", f"y_{kind}.npz"), i=I[ok], y=np.array([x[0] for x, o in zip(r, ok) if o]), rms=np.array([x[2] for x, o in zip(r, ok) if o])); print(f"{kind}: {ok.sum()} of {len(I)} places, {time.time() - t:.0f} s", flush=True)
