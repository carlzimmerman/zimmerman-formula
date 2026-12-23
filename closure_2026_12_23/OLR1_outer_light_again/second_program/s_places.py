"""OLR1 second program, step 1: empty places that passed the lenses' own rule on unread targets. Positions only, no shear.
python3 -W ignore -B s_places.py LANE KIND   LANE = clf5b (CLF5's blind program), clf5 (CLF5's stored sums, read by KWH2B), kwh2b (DECADE); KIND = rule | plain | rule2 (a second draw of rule, to see how much the draw alone moves things)
Each lens gets 40 places 0.4 to 1.2 degrees away, on the sky from which that lane drew its random points, with 20 or more DESI targets within 0.25 degrees, in the lens's own patch where the patch has room.
rule: no DESI target of unread redshift, down to one magnitude fainter than the lens, within 300 kpc of the place at the lens's redshift. -> second_work/places_LANE_KIND.npz
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from s_common import *
from multiprocessing import Pool
LANE, KIND = sys.argv[1], sys.argv[2]; NP = 40; T0 = time.time(); OUT = []
def P(s): print(s, flush=True); OUT.append(s)
c = catalogue(); X = uv(c["ra"], c["de"]); un = np.flatnonzero(~c["ms"]); TU = cKDTree(X[un]); TA = cKDTree(X); XU, AU = X[un], c["ap"][un]
S = lane(LANE, c); n = len(S["z"]); u = uv(S["ra"], S["de"]); RAD = S["rad"]                       # RAD: chord of 300 kpc at the lens
R25 = 2 * np.sin(np.radians(.25) / 2)
def dimmest(x, rad, ap):
    """the lane's own way: magnitudes by which the brightest unread target inside the circle is fainter than the lens"""
    o = np.full(len(x), 99.)
    for i, v in enumerate(TU.query_ball_point(x, rad)):
        if v: o[i] = AU[np.array(v)].min() - ap[i]
    return o
def one(i):
    rng = np.random.default_rng([4127, dict(clf5b=1, clf5=2, kwh2b=3)[LANE], dict(rule=1, plain=2, rule2=3)[KIND], i]); got, inn = [], []; m = tried = passed = 0
    if KIND.startswith("rule"): v = np.array(TU.query_ball_point(u[i], 2 * np.sin(np.radians(1.21) / 2) + RAD[i]), int); v = v[AU[v] - S["ap"][i] <= 1]; L = XU[v]
    for turn in range(60):
        home = turn < 30; k = 200 if turn < 4 else 1000; ct = 1 - rng.random(k) * (np.cos(np.radians(.4)) - np.cos(np.radians(1.2))) - (1 - np.cos(np.radians(.4))); st = np.sqrt(1 - ct ** 2); f = rng.random(k) * 2 * np.pi; d1 = np.radians(S["de"][i]); sd = np.sin(d1) * ct + np.cos(d1) * st * np.cos(f)
        r, d = (S["ra"][i] + np.degrees(np.arctan2(np.sin(f) * st * np.cos(d1), ct - np.sin(d1) * sd))) % 360, np.degrees(np.arcsin(sd)); g = S["on"](r, d); h = S["patch"](r, d) == S["pt"][i]; g &= h if home else ~h; r, d, h = r[g], d[g], h[g]; x = uv(r, d)
        if len(r): q = TA.query(x, 20, distance_upper_bound=R25)[0][:, -1] < 9; r, d, h, x = r[q], d[q], h[q], x[q]
        tried += len(r)
        if KIND.startswith("rule") and len(r) and len(L): q = (2 - 2 * x @ L.T).min(1) > RAD[i] ** 2; r, d, h = r[q], d[q], h[q]
        passed += len(r); got.append(np.c_[r, d]); inn.append(h); m += len(r)
        if m >= NP: break
    return np.concatenate(got)[:NP], np.concatenate(inn)[:NP], tried, passed
if __name__ == "__main__":
    if KIND.startswith("rule"): a = dimmest(u, RAD, S["ap"]); P(f"{LANE}: {n:,} lenses; the copy of the rule keeps {(a > 1).sum():,} of them")
    P(f"patches made again: {len(np.unique(S['pt']))}; share of lenses whose patch comes back {np.mean(S['patch'](S['ra'], S['de']) == S['pt']):.4f}; lenses on the sky the places may use {S['on'](S['ra'], S['de']).mean():.3f}")
    with Pool(4) as p: Q = p.map(one, range(n), chunksize=200)
    m = np.array([len(q[0]) for q in Q]); Y = np.zeros((n, NP, 2)); I = np.zeros((n, NP), bool)
    for i, q in enumerate(Q):
        if m[i]: j = np.arange(NP) % m[i]; Y[i], I[i] = q[0][j], q[1][j]                          # a lens short of places uses those it has again
        else: Y[i] = np.nan
    t, w = np.array([q[2] for q in Q]), np.array([q[3] for q in Q]); full = m == NP
    P(f"{KIND}: lenses with all {NP} places {full.sum():,}, short {(~full).sum()} (none at all {(m == 0).sum()}), that is 1 in {n / max((~full).sum(), 1):.0f}; places outside the lens's patch {1 - I[m > 0].mean():.4f}, lenses with any {(~I[m > 0]).any(1).sum():,}")
    b = np.digitize(S["lm"], [10.7, 11., 11.2])
    if KIND.startswith("rule"): P("share of places on good sky that pass, per mass bin: " + " ".join(f"{w[b == x].sum() / t[b == x].sum():.3f}" for x in range(4)) + "; smallest for one lens %.4f" % (w / np.maximum(t, 1)).min())
    # own checks by another way: distances, sky, rule
    g = np.flatnonzero(m > 0); rng = np.random.default_rng(1); g = rng.choice(g, 4000); k = rng.integers(0, NP, 4000); x = uv(Y[g, k, 0], Y[g, k, 1]); s = np.degrees(2 * np.arcsin(np.sqrt(((x - u[g]) ** 2).sum(1)) / 2)); q = np.array(TA.query_ball_point(x, R25, return_length=True)); a = dimmest(x, RAD[g], S["ap"][g])
    P(f"4,000 places looked at again with the lane's own search: {s.min():.3f} to {s.max():.3f} degrees away; on the sky {S['on'](Y[g, k, 0], Y[g, k, 1]).mean():.4f}; DESI targets within 0.25 degrees {q.min()} to {q.max()}, median {np.median(q):.0f}, below 100 {np.mean(q < 100):.3f}; pass the rule {np.mean(a > 1):.4f}")
    np.savez(os.path.join(WORK, f"places_{LANE}_{KIND}.npz"), X=Y, inn=I, m=m, share=w / np.maximum(t, 1)); P(f"{time.time() - T0:.0f} s")
    open(os.path.join(HERE, f"s_places_{LANE}_{KIND}.out"), "w").write("\n".join(OUT) + "\n")
