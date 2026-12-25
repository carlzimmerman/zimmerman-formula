"""OCL2, after the reading: as ocl2_mock.py, but the small clusters hold another share of doubles than the big ones (SMALLSHARE in the environment).
made-up speeds on the real stars, errors, masses and sizes. python3 -B -W ignore ocl2_mock.py <largest error> <A put in> <true errors over quoted> <star-to-star offsets> <seed> [doubles recipe 0|1]
True errors 0: everything unknown is drawn at random (error growth 1 to 1.7, in half the cases only for the small errors and falling to 1 at 1.5 km/s; offsets 0 to 0.3 km/s; share and recipe of doubles)."""
import sys; from ocl2_lib import *
emax, At, kt, off, sd, rc = *map(float, sys.argv[1:5]), int(sys.argv[5]), int(sys.argv[6]) if len(sys.argv) > 6 else 1; C, m = table(), members(); S = stars(C, m); g = np.random.default_rng(sd); rnd = kt == 0; fall = rnd and g.random() < .5; share = g.uniform(.3, .65) if rnd else .5; kt = g.uniform(1, 1.7) if rnd else kt; off = g.uniform(0, .3) if rnd else off; rc = int(g.random() < .5) if rnd else rc; gr = lambda e: np.interp(e, [.3, 1.5], [kt, 1.]) if fall else kt
b, kp = doubles4(seed=50 + sd, **([{}, dict(med=4.8, wid=2.3, m1=1.2, qlo=.2, vis=1.8)][rc])); fd = share * kp / (share * kp + 1 - share)
fs_ = float(os.environ.get('SMALLSHARE', 'nan')); fsmall = fs_ * kp / (fs_ * kp + 1 - fs_) if fs_ == fs_ else fd
def made(small, At):
    U, J = choose(C, m, S, small, emax); M, R = C["MassJ"][U], C["r50Jpc"][U]; N, W = np.log10(spread(M, R)), np.log10(spread(M, R, A0["canonical"])); G = []
    for i, j in enumerate(J): n = len(j); s = 10 ** (N[i] + At * (W[i] - N[i]) + .12 * g.normal()); G.append((g.normal(0, s, n) + (g.random(n) < (fsmall if small is True else fd)) * b[g.integers(0, len(b), n)] + off * g.normal(0, 1, n) + gr(S["e"][j]) * S["e"][j] * g.normal(0, 1, n), S["e"][j]))
    return Line(G, N, W), sum(map(len, J))
B, nb = made("big", .35 if At < .9 else 1.); s_, ns = made(True, At); a = s_.read(60); s_.prior = B.says(); r = s_.read(60); bb = B.best()
say((f"share of doubles in small ones {fs_:.2f}, in big ones {share:.2f} | " if fs_ == fs_ else "") + f"errors below {emax:.1f}: small {len(s_.Q):3d} clusters {ns:4d} stars, big {len(B.Q)} {nb} | put in A {At:.2f}, errors x {kt:.1f}{' falling' if fall else ''}, offsets {off:.2f}, recipe {rc}, seed {sd} | alone {a['A']:+.2f} +- {a['e']:.2f} | with the big ones' word {r['A']:+.2f} +- {r['e']:.2f} doubles {r['f']:.2f} (in {fd:.2f}) errors x {r['k']:.2f} log ratio law/half {s_.ratio(.5, 1.):+.1f} | the big ones: put in {.35 if At < .9 else 1.:.2f}, read {bb['A']:+.2f} +- {bb['d']:.2f}")
