"""Grades LINE_WEIGH.md: H1, H2, H3, C from the stored runs of both programs; L, E, T, Z1 to P read from the printed outputs beside this file. python3 -W ignore grade_weigh.py [short]"""
import math, pathlib, re, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; W = H.parents[5] / '_external_data' / 'one_pull_settled_weigh'; short = 'short' in sys.argv; sys.argv = ['x', 'none']; p = H.parents[1] / 'runs.py'; t = p.read_text(); __file__ = str(p); exec(compile(t[:t.index("def go(j):")].replace("T = pathlib.Path(tempfile.mkdtemp())", "T = None; None if True else 0").split("; [subprocess.run")[0] + "\n" + t[t.index("zg = lambda lm"):t.index("def go(j):")], str(p), 'exec'))
WHEN = {'early': 4., 'late': 1.}; ORDER = ['main', 'narrow', 'broad', 'before', 'v250', 'v350', 'early', 'late', 'fine', 'nopush', 'compact', 'compact_shells', 'compact_narrow', 'compact_before', 'compact_nopush', 'middling', 'mixed', 'compact_off', 'main_share', 'compact_share', 'mixed_share']; ACC1 = .977792
def get(prog, n, f, x):
    """mean and swing at 30 and 100 kpc, turn-round, most pull over the larger of the two, the push's step as a speed at z = 0.2 and 0; None if the run stopped"""
    q = W / (f'more_{n}.npz' if prog == 'one' else f'two_{n}.npz')
    if not q.exists(): return 'none'
    z = np.load(q); k = f'{f} 5.41 {x:.3f}' if prog == 'one' else f'{f} {x:.2f}'
    if k + ' sum' not in z: return None
    s = z[k + ' sum']
    if prog == 'one':
        st = []
        for e, a in (('02', .2), ('0', 0.)): y = z[f'{k} {e}']; on = np.flatnonzero(y[:, 4] > .5); w = (y[:, 0] > 10) & (y[:, 0] < (max(y[on[-1], 0], 11) if len(on) else 11)); st.append(math.sqrt(2 * np.ptp(y[w, 8])) * ACC1 if w.any() else 0.)
        return dict(m=s[:4], late=s[13], most=s[8], step=st)      # MEAN 6, PSH 2, S5 5, late
    return dict(m=s[:4], late=max(a / b - 1 for a, b in zip(s[6:9], bare(10**x, 5.41, WHEN.get(n) or zg(x)))), most=s[9], step=[v if v == v else 0. for v in s[10:12]])
def grade(prog, n, f):
    g = {x: get(prog, n, f, x) for x in (9.5, 9.75, 10., 10.25, 10.5, 10.75, 11., 11.5)}
    if any(v == 'none' for v in g.values()): return None
    A = [g[x] for x in (10., 11., 11.5)]; one = lambda a, i: a is not None and abs(a['m'][2 * i] - 1) < .1 and a['m'][2 * i + 1] < .3
    h1 = all(one(a, 0) for a in A) and one(A[1], 1); h2 = all(a is not None and a['late'] <= .1 for a in A[:2]); h3 = all(a is not None and a['most'] <= 1.1 for a in A); v = [np.mean(g[x]['step']) for x in list(g)[:7] if g[x] is not None]; c = float(np.mean(v)) if v else math.nan
    say = '; '.join(f'10^{x:g} ' + ('STOPS' if a is None else f'{a["m"][0]:.2f} +- {a["m"][1]:.2f}' + (f' and at 100 kpc {a["m"][2]:.2f} +- {a["m"][3]:.2f}' if x == 11 else '')) for x, a in zip((10., 11., 11.5), A)); late = ' '.join('stops' if a is None else f'{100 * a["late"]:+.0f}' for a in A[:2]); most = ' '.join('stops' if a is None else f'{a["most"]:.2f}' for a in A)
    return dict(H1='PASS' if h1 else 'FAIL', H2='PASS' if h2 else 'FAIL', H3='PASS' if h3 else 'FAIL', C='PASS' if c < 150 else 'STRAINED' if c <= 300 else 'FAIL'), f'pull at 30 kpc over the law\'s {say} | late by {late} per cent | most pull {most} | push {c:.0f} km/s over {len(v)} of 7 masses'
if __name__ == '__main__':
    for f in A0:
        print(f'== {f}')
        for n in ORDER:
            for prog in ('one', 'two'):
                r = grade(prog, n, f)
                if r: print(f'   {n:15s} {prog}: ' + ' '.join(f'{k} {v}' for k, v in r[0].items()) + ('' if short else ' | ' + r[1]), flush=True)
