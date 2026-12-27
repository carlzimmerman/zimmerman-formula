"""L of LINE_WEIGH.md, program two: ../../../light/second_light.py's own projection (Gauss, no density formed) on the runs of second_weigh.py; WLS1's printed light, rings as independent. python3 -W ignore second_light_weigh.py <row> ...
Each row twice: from the runs' own pull (this votes), and as the kick's page weighs it (measured star mass where the place is lit, all matter elsewhere)"""
import pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; P2 = H.parents[2] / 'light' / 'second_light.py'; W = H.parents[5] / '_external_data' / 'one_pull_settled_weigh'; rows = sys.argv[1:]; LM = np.arange(9., 12.01, .25); g_ = 4.30091e4
def table(n, own):
    """as second_light.py stores its runs: radius, mass the pull stands for, zone's end, lit"""
    z = np.load(W / f'two_{n}.npz'); o, said = {}, []
    for f in ('canonical', 'alt'):
        have = [x for x in LM if f'{f} {x:.2f} 0.2' in z]
        for x in LM:
            y, g = x, f
            if x not in have: g = {'canonical': 'alt', 'alt': 'canonical'}[f] if f'{ {"canonical": "alt", "alt": "canonical"}[f]} {x:.2f} 0.2' in z else f; y = x if g != f else min(have, key=lambda v: abs(v - x)); said.append(f'{f} {x:.2f} from {g} {y:.2f}')
            r, gb, gc, X, q, sw, kg = z[f'{g} {y:.2f} 0.2'].T; k = 10**((x - y) / 3); lit = q * sw; e = r[q > .5].max() if (q > .5).any() else 0.; o[f'{f} 5.41 {x:.2f}'] = np.column_stack([r * k, (gb + gc + (X if own else 0)) * r * r / g_ * k**3, np.full(len(r), 0. if own else e * k), lit])
    return o, said
for n in rows:
    if not (W / f'two_{n}.npz').exists(): continue
    for own in (True, False):
        D_, said = table(n, own); print(f'== {n}, ' + ("from the runs' own pull" if own else "as the kick's page weighs it") + (f' (no answer, filled: {", ".join(said)})' if said and own else ''), flush=True); t = P2.read_text()
        for a, b in (("D = np.load(H.parents[3] / '_external_data' / 'one_pull_light' / 'second_runs.npz')", 'D = D_'), ('for sh in (5.41, 29.):\n            U', 'for sh in (5.41,):\n            U'), ("def light(m, a0, re, r, M, on=1.):", "def light(m, a0, re, r, M, on=1., Q=None):"), ("np.where(x < re, i,", "np.where((x < re) & (True if Q is None else np.interp(x, r, Q) > .5), i,"), ("[0, 2], q[:, 0], q[:, 1])", "[0, 2], q[:, 0], q[:, 1], 1., q[:, 3])")): assert t.count(a) == 1, a; t = t.replace(a, b)
        av, sys.argv = sys.argv, ['x', 'read']; exec(compile(t, 'second_light', 'exec'), {'__name__': '__main__', '__file__': str(P2), 'D_': D_}); sys.argv = av
