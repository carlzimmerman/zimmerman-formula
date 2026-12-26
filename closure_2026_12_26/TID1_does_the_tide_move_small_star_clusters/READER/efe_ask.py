# The independent reader's own program, as the reader left it but for the paths.
import os; ROOT_=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..')
"""AFTER THE READING, exploratory, no word rests on it. What a pull lam times Newton's would ask of the stream, inside the same listed radius. python3 -B -W ignore after_pull_ask.py L2 <part> 4 lam=2 -> _external_data/tid1/flow_L2_<part>.npz"""
"""TID1, the flow: what Newton and the tide ask of every real cluster (its place, size, tidal radius, mass, age, mean motion; no star's motion opened). python3 -B -W ignore tid1_flow_ask.py <tag> <part> <parts> [births=..] [size=..] [mass=..] -> _external_data/tid1/flow_<tag>_<part>.npz"""
import sys; import os; LANE=os.path.join(ROOT_,'closure_2026_12_26','TID1_does_the_tide_move_small_star_clusters'); sys.path.insert(0,LANE); from tid1_flow import *
tag, w, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); O = dict(suf="", births="all", mass="1", size="1", seed="0", lam="1"); O.update(a.split("=") for a in sys.argv[4:]); mass, size = float(O["mass"]), float(O["size"]); BI = dict(all=None, virial=lambda b: b[2] == 1, open=lambda b: b[2] > 1, small=lambda b: b[1] < .35, wide=lambda b: b[1] > .35)[O["births"]]
c, m = flowload(); use, U = pick(c, m, dmax=3000.); ml, mu = faint(c, m, use); ml, mu = dict(zip(c.id, ml)), dict(zip(c.id, mu)); U = U[np.isfinite(U.radial_velocity)&(U.age>8)&(U.distance_50<2000)].sort_values("id").reset_index(drop=True); L = Library(O["suf"], BI, tmin=15.); R = []
if w == 0: print(f"{len(L.t)} made-up clusters-at-an-age; {len(U)} real clusters with a line-of-sight speed", flush=True)
for r in U.iloc[w::W].itertuples():
    g = np.random.default_rng(int(r.id) + int(O['seed'])); S = side(r.l, r.b, r.distance_50); V = bulk(r.l, r.b, r.distance_50, r.pl, r.pb, r.radial_velocity); lam = float(O["lam"]); RK = r.RJ; RJ = r.RJ * lam ** (1 / 3); J, wide = match(L, r.R / RJ, r.M, 10 ** (r.age - 6)); J = g.permutation(J)[:60]
    if wide > 3: R.append(np.r_[r.id, np.zeros(8), np.zeros(4), 0, wide, 0]); continue
    X, Y, H = [], [], []
    for h, j in enumerate(J):
        x, v, _ = stars(L, j, S, RJ, r.M * lam, min(mu[r.id], .8), min(ml[r.id], .8)); k = np.hypot(x @ S[1], x @ S[2]) < RK; x, v = x[k], v[k]
        if len(x) > 5: X.append(x - np.median(x, 0)); Y.append(v - np.median(v, 0)); H.append(np.full(len(x), h))
    X, Y, H = np.concatenate(X), np.concatenate(Y), np.concatenate(H); f = lambda k, V=V, rv=r.radial_velocity: slopes(*sky(L, 0, r, S, V, g, 0, 0, extra=(X[k], Y[k], None)), r.l, r.b, r.distance_50, rv, V)[0]; a = np.ones(len(X), bool); G, F = f(a), f(a, np.zeros(3), 0.); z = np.array([f(H % 4 == q) for q in range(4)]); R.append(np.r_[r.id, G, F, z.std(0) / 3 ** .5, len(X), wide, len(J)])        # G: all; F: the cluster's own motion set to zero, so that depth cannot show: the flow alone; then how well G is known, from four quarters of the made-up ones
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"flow_{tag}_{w}.npz"), R=np.array(R))
