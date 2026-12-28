"""By hand, no vote: does the surface round a LONE galaxy close inside its own zone? python3 -W ignore nested_by_hand.py
The runs take every lone galaxy as alone in the world. A real one feels the tide of what lies around. Two cases for a galaxy and its cold matter as the runs leave it at z = 0:
(1) a neighbour of the same mass at 1, 2 and 3 Mpc: how far out is the neck between them, and what does the common surface behind it weigh? Over the step the law ends at the neck.
(2) a small companion inside the zone of a big one: both surfaces and the common one under the step: the neck costs nothing, because the law is on on both sides."""
import math, pathlib
import numpy as np
H = pathlib.Path(__file__).resolve().parent; W = H.parents[6] / '_external_data' / 'one_pull_settled_weigh'; G = 4.49850e-6; Z = np.load(W / 'more_smooth_main.npz')
def body(f, x):
    q = Z[f'{f} 5.41 {x:.3f} 0']; r = q[:, 0]; m = np.maximum.accumulate((q[:, 1] + q[:, 2]) * r * r / G); on = r[q[:, 4] > .5].max(); return r, m, on
def neck(a, b, D):
    """place of the lower point between and behind, in the frame that falls with a; b as a round lump at D"""
    r, m, _ = a; R, M, _ = b; f = lambda r, m, d: G * np.interp(np.log(d), np.log(r), m) / d**2; x = np.linspace(2., .95 * D, 20000); F = f(R, M, D); ga = f(r, m, x); front = ga - (f(R, M, D - x) - F); back = ga - (F - f(R, M, D + x)); g = lambda y: x[np.argmax(y < 0)] if (y < 0).any() else math.inf; return g(front), g(back)
if __name__ == '__main__':
    for f in ('canonical', 'alt'):
        for x in (10., 10.5, 11., 11.5):
            a = body(f, x); o = []
            for D in (1000., 2000., 3000.): u = min(neck(a, a, D)); o.append(f'{D / 1000:g} Mpc: {u:.0f} kpc' if math.isfinite(u) else f'{D / 1000:g} Mpc: none'); two = 2 * np.interp(math.log(min(u, a[0][-1])), np.log(a[0]), a[1])
            print(f'[{f}] 10^{x:g} Msun, own zone {a[2]:.0f} kpc: neck towards an equal neighbour at ' + ', '.join(o) + f'; both together weigh at least 10^{math.log10(two):.2f} there', flush=True)
        big, small = body(f, 11.), body(f, 9.5)
        for D in (100., 200., 300.): u = min(neck(small, big, D)); t = np.interp(math.log(D), np.log(big[0]), big[1]) + np.interp(math.log(u), np.log(small[0]), small[1]); print(f'[{f}] companion of 10^9.5 at {D:.0f} kpc from one of 1e11: its own surface ends at {u:.0f} kpc; common surface weighs 10^{math.log10(t):.2f}, ' + ('under the step: law on outside the neck too, no edge, no push there' if math.log10(t) < 12.32 else 'over the step'), flush=True)
