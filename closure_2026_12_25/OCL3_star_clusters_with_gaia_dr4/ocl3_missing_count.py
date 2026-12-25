"""OCL3 check: the count of AFTER_1_missing_stars.md"""
import glob; from ocl3_missing_fetch import *
U, s = sample(); f = pq.read_table(os.path.join(BIG, "members.parquet"), columns=["source_id", "id"], filters=[("id", "in", [int(i) for i in U.id])]).to_pandas(); LI = {i: set(x.source_id) for i, x in f.groupby("id")}; G = dict(tuple(s.groupby("id"))); ED = np.array([0, .3, .6, .9, 1.2, 1.5, 2, 2.5, 3, 4, 5]); T = []; import pandas as pd
for r in U.itertuples():
    p = os.path.join(OD, f"{r.id}.csv")
    if not os.path.exists(p): continue
    q = pd.read_csv(p, dtype=dict(source_id="int64")); w = G[r.id]; a, d = w.pmra.median(), w.pmdec.median(); F = K * r.distance_50 / 1e3; v = F * np.hypot(q.pmra - a, q.pmdec - d); e = F * np.hypot(q.pmra_error, q.pmdec_error) / 2 ** .5
    x = np.radians; cs = np.sin(x(q.dec)) * np.sin(x(r.dec)) + np.cos(x(q.dec)) * np.cos(x(r.dec)) * np.cos(x(q.ra - r.ra)); rho = np.arccos(np.clip(cs, -1, 1)) * r.distance_50; L = q.source_id.isin(LI[r.id]); k = e < .15; inn, ring = k & (rho < r.R), k & (rho > 1.5 * r.RJ) & (rho < 2.5 * r.RJ); sc = r.R ** 2 / (4 * r.RJ ** 2)
    h = lambda u: np.histogram(v[u], ED)[0].astype(float); T.append(np.stack([h(inn & L), h(inn & ~L), sc * h(ring & ~L)]))
T = np.array(T); n = len(T); lo, hi = ED[1:] <= 2.5, ED[:-1] >= 3
def X(ix): t = T[ix].sum(0); l = t[0, lo].sum(); return (t[1] - t[2])[lo].sum() / l, (t[1] - t[2])[hi].sum() * 6.25 / 16 / l
g = np.random.default_rng(8); B = np.array([X(g.integers(0, n, n)) for _ in range(1000)]); x, y = X(np.arange(n)); d, dy = B.std(0); t = T.sum(0)
print(f"{n} clusters, listed stars inside the half-star radius {t[0, lo].sum():.0f}"); print("speed km/s   listed  not listed  field  above field"); [print(f"{a:.1f}-{b:.1f}  {p[0]:9.0f} {p[1]:9.0f} {p[2]:9.1f} {p[1] - p[2]:9.1f}") for a, b, p in zip(ED[:-1], ED[1:], t.T)]
print(f"X = {x:.3f} +- {d:.3f} missing stars per listed one (the law needs about 5; with a quarter of the mass about 2) | control at 3 to 5 km/s {y:+.3f} +- {dy:.3f}"); print("CANNOT TELL (control)" if abs(y) > .3 else "THE MISSING STARS ARE NOT THERE" if x + 3 * d < 1 else "THEY MAY BE THERE" if x > 2 else "CANNOT TELL")
