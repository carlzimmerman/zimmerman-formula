"""Known answer (e) of LINE_SWITCH.md: both solvers on the same still picture. Galaxy and cluster are program one's; what is lit is given: the whole zone, a ball of 40 kpc about the galaxy, the same ball with a lit trail behind it, and a ball pushed 20 kpc back. python3 still.py"""
import numpy as np, sys
sys.argv = ['x']; import rest_one as O, rest_two as W
class Share:      # program one's round bodies in program two's words: mass inside r, ordinary and cold
    def __init__(s, b): s.b = b
    def m(s, r, since=None): return [np.asarray(s.b.g(np.asarray(r, float), k)) * np.asarray(r, float)**2 / O.G for k in (0, 1)]
worst = 0
for f in O.A0:
    for x in (10.5, 11.):
        g = O.Galaxy(f, x, 'path'); b = g.at(1.); c = O.cluster(f, 14.25); R = np.array(O.RAD(x)); a0 = O.A0[f]
        for D in (3000., 1500.):
            for name, lit in (('whole zone', lambda p, y: np.hypot(p, y) < g.edge), ('ball of 40 kpc', lambda p, y: np.hypot(p, y) < 40), ('ball and trail', lambda p, y: (np.hypot(p, y) < 40) | ((p < 0) & (y < 40))), ('ball pushed back', lambda p, y: np.hypot(p + 20, y) < 40)):
                s = O.Sky(2 * g.edge, a0); P = O.Places(s, x, g.edge, 2, long=10.); P.q = lit(P.p[:, None], s.R[None]) * 1.; s.solve(P.cells(0.), b, c, D, 300, 1e-6); one = np.array([s.inward(r) for r in R])
                reach = 2 * g.edge; sh = W.Shells(.6, reach, 180, 60, 40); Q = W.Rest(x, g.edge, reach, 2, long=10.); Q.q = lit(Q.p[:, None], Q.y[None]) * 1.; (nb, nc), _ = W.pulls(Share(b), Share(c), None, sh.X, sh.Y, D); gc = W.polar(sh, nc); gN = [u + v for u, v in zip(W.polar(sh, nb), gc)]; B = sh.solve(gN, gc, *Q.seen(sh, 0., a0), np.zeros((2, 180, 60)), 1e-5, 500, a0); two = np.interp(np.log(R), np.log(sh.r), -((gN[0] + B[0]) * sh.w).sum(1) / 2); d = np.log10(two / one); worst = max(worst, np.abs(d).max()); print(f'{f:9s} 10^{x:g}, cluster at {D:.0f} kpc, lit: {name:16s} program one / ordinary matter alone ' + ' '.join(f'{u / b.g(np.array(r), 0):.2f}' for u, r in zip(one, R)) + ' | two against one, dex ' + ' '.join(f'{y:+.3f}' for y in d), flush=True)
print(f'worst {worst:.3f} dex (line: 0.02)')
