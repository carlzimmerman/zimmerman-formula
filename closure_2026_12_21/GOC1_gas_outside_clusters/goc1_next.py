#!/usr/bin/env python3
"""GOC1, planning only: how well would the same question be answered on the South Pole Telescope's public pressure map (SPT-3G D1, arXiv:2602.11279, not on disk)? Mocks on empty-sky noise of the ACT map made smaller; no cluster is read.
    python3 goc1_next.py -> goc1_next.out (about 40 s, 6 workers)"""
import goc1_nonneg as N; from goc1_nonneg import *
FIELD = (C["ra"] > 310) | (C["ra"] < 52.5); FIELD &= (C["de"] > -70) & (C["de"] < -42)
def sample():
    b = (C["Mg"] > 0) & (C["M5"] > .5e14) & (C["M5"] <= 2.5e14) & (C["pc"] < .1) & (C["z"] > .04) & (C["z"] < .35) & (C["th"] > 2.5) & FIELD; return np.where(b)[0]
def one(a):
    """mock stack of light and middle clusters (I: SPT's field, or GOC1's own as the known answer): truth (inside, outside), 40 % scatter from cluster to cluster, map noise divided by f; far shell and neighbours as GOC1 reads them"""
    ins, out, f, seed, own = a; rs = np.random.default_rng([5, seed]); I = OWN if own else sample(); i0, y0, r0 = PL
    k = np.array([rs.choice(np.argsort(abs(np.log(C["th"][i0] / C["th"][i])))[:60]) for i in I]); n = (y0[k] - M0) * rs.choice([-1., 1.], len(I))[:, None] / f; rm = r0[k] / f      # noise of an empty place of like size, away from the faded edges
    c5 = c500(1.6e14, .13); s = np.array([ins] * 3 + [out, .5])
    T = np.zeros((len(I), NB)); S1 = Stack(C, I, T, np.ones(len(I)))
    H = np.zeros_like(T)
    for j in range(len(I)): X = S1.design(slice(j, j + 1), c5=c5); T[j] = s @ X[:5]; H[j] = NEI * X[5]
    T = T * rs.lognormal(-.08, .4, len(I))[:, None] + H + n / C["A"][I][:, None]; w = (C["A"][I] * C["th"][I] / rm) ** 2; S = Stack(C, I, T, w); o = run(S, 0.0, n=120, seed=seed); d = o["q"][1] - o["fx"]; return d, (o["b"][:, 1] - o["fxb"]).std(), o["q"][1], o["fx"]
def init(pl, own, m0, nei): global PL, OWN, M0, NEI; PL, OWN, M0, NEI = pl, own, m0, nei
if __name__ == "__main__":
    OUT.clear(); I = sample(); P(f"SPT-3G field (RA 310 to 52.5, Dec -70 to -42): {len(I)} light and middle clusters of the same catalogue, {(C['de'][I] <= -61).sum()} of them south of Dec -61 and so not used in GOC1")
    with Pool(6) as p: S_, ra, de = tree(p)
    bl = S_ < 1e-7; ii, jj = np.where(bl); BP = xyz(ra[jj], de[ii]); near = cKDTree(xyz(*np.meshgrid(ra, de))[~bl].reshape(-1, 3)); BP = BP[near.query(BP)[0] < math.radians(.4)]
    with Pool(6, initw, (BP,)) as p: r = p.map(empty, IS, chunksize=20); keep = np.zeros(len(C["ra"]), bool); keep[IS] = p.map(onplace, IS, chunksize=40)
    g = [k for k, x in enumerate(r) if x is not None and np.isfinite(x[2]) and C["M5"][IS[k]] < 2.5e14]; pl = (IS[g], np.array([r[k][0] for k in g]), np.array([r[k][2] for k in g])); m0 = float(np.average(pl[1].mean(1), weights=pl[2] ** -2.))
    S = stack("real", "light", lohi=(.5e14, 2.5e14)); q = keep[S.i]; Q = Stack(C, S.i[q], S.T[q], S.w[q]); o = run(Q, -2.81e-7, n=200); eR = (o["b"][:, 1] - o["fxb"]).std(); a = fit(Q, n=100)["a"]; nei = max(float(a[5]), 0.0)
    P(f"Mocks: noise of {len(g)} empty places, more than 90 arcmin from blank areas; neighbours' term as fitted in the light and middle stack")
    with Pool(6, init, (pl, Q.i, m0, nei)) as p:
        r = np.array(p.map(one, [(.41, .76, 1, s, True) for s in range(24)])); cal = max(1.0, eR / r[:, 0].std(), eR / np.median(r[:, 1])); P(f"  Known answer, GOC1's own {len(Q.i)} clusters at the ACT map's noise: scatter {r[:, 0].std():.3f}, quoted {np.median(r[:, 1]):.3f}; the real stack's error is {eR:.3f}. Errors below are multiplied by {cal:.2f}")
        for lab, ins, out in (("gas as GOC1 reads it (0.41 inside, 0.76 outside)", .41, .76), ("the rise of heavy clusters (0.41 inside, 0.52 outside)", .41, .52), ("never had it (0.41 everywhere)", .41, .41)):
            for f in (1.5, 2, 3): r = np.array(p.map(one, [(ins, out, f, s, False) for s in range(24)])); e = cal * r[:, 0].std(); P(f"  {lab}, noise {f} times lower: outer share minus X-ray gas inside {r[:, 0].mean():+.3f} +- {e:.3f}: {r[:, 0].mean() / e:.1f} sigma")
    P("ACT DR6 has roughly 3 times SPT-3G D1's white noise (5 and 4 microK arcmin at 95 and 150 GHz); sizes of 5 to 10 arcmin see less of that gain, so 1.5 to 3 is run. SPT's scan filter (m below about 220) is not in these mocks and has to go through the model."); open(os.path.join(HERE, "goc1_next.out"), "w").write("\n".join(OUT) + "\n")
