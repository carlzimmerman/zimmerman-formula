"""E and T of LINE_SMOOTH.md: ../heavies.py with M = all mass inside, the two actions mixed, and the push counted, because the hot gas feels it. python3 -W ignore heavies_smooth.py [<row> <row for heavier lumps>]
Push in a round lump: inward, e1 |ds/dlnM| / (ordinary + cold pull), e1 = A g_c - a0 A + a0^2 ln(1 + A/a0)."""
import math, pathlib, sys
import numpy as np
P = pathlib.Path(__file__).resolve().parent; sys.argv = ['x', *(sys.argv[1:] or ['smooth_main', 'smooth_heavy'])]; p_ = P.parent / 'heavies.py'; t_ = p_.read_text(); t_ = t_[:t_.index("if __name__ == '__main__':")]; LO, HI = 12.32, 12.72; PUSH = [True]
def R_(a, b, n=1):
    global t_
    assert t_.count(a) == n, (t_.count(a), a); t_ = t_.replace(a, b)
def step(lM, lo=LO, hi=HI): y = np.clip((lM - lo) / (hi - lo), 0, 1); return 1 - y * y * (3 - 2 * y), 6 * y * (1 - y) / ((hi - lo) * math.log(10))
def mixed(gb, gc, lM, on, a0):
    """pull with the push; lM reads the switch, on = matter settled there"""
    s, ds = step(lM); h = s * on; n = gb + (1 - h) * gc; b = a0 * (1 - h) - n; A = (-b + np.sqrt(b * b + 4 * n * a0)) / 2; e = A * gc - a0 * A + a0**2 * np.log1p(A / a0); return A + (e * ds * on / (gb + gc) if PUSH[0] else 0)
R_("np.interp(r, rr, q[:, 4] * q[:, 6])", "np.interp(r, rr, q[:, 4])"); R_("m / np.maximum(1 - a / 3, .03)**2", "m"); R_("pull(gb, gc, h, s.a0) * gc < TOP; return mc, h * lim", "pull(gb, gc, h, s.a0) * gc < TOP; return mc, 1. * lim * (G * m / r**3 > MARK)"); R_("LO, HI = 12.5, 13.28", "LO, HI = 12.32, 12.72"); R_("pull(G * Mb / r**2, G * mc / r**2, h, A0[f])", "mixed(G * Mb / r**2, G * mc / r**2, np.log10(Mb + mc), h, A0[f])"); R_("best = d, way, x, h", "best = d, way, x, h * step(np.log10(Mb + mc))[0]")
__file__ = str(p_); exec(compile(t_, str(p_), 'exec')); _m = [None]
def share(r, m, lo, hi): _m[0] = np.log10(m); return step(_m[0])[0]
Q.share = share; Q.pull = lambda gb, gc, h, a0, one: mixed(gb, gc, _m[0], 1., a0)
if __name__ == '__main__':
    for PUSH[0] in (True, False):
        print('== with the push (graded)' if PUSH[0] else '== without the push (told beside)')
        for f in A0:
            for name, L, halo in (('first reading, lumps of these runs', Runs(f), False), ('second reading, standard halo shape', Halo(f), True)):
                for star, tell in (('C', 'measured star weights'), ('K', 'light stars (Kroupa)'), ('S', 'heavy stars (Salpeter)')):
                    m, e, s, by, txt = ellipticals(f, L, star, halo); print(f'[{f}] E, {name}, {tell}: ln(measured/predicted) {m:+.2f} +- {e:.2f}, {s:.1f} errors -> {word(s)}; at 4 Re, 8 Re, last radius ' + ' '.join(f'{y:+.2f}' for y in by), flush=True)
                    if star == 'C': print('      ' + '; '.join(txt))
            o, lit, n = Q.measured(f, LO, HI, 1); print(f'[{f}] T: {K.line(o)}; law on at most {lit:.2f} in any cluster at the radii used, on at all in {n} of 20 groups at R2500', flush=True)
