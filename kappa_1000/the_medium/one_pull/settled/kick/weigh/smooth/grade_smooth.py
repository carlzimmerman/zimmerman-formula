"""Letters and word of LINE_SMOOTH.md, read by program from the stored runs and the outputs beside this file. python3 -W ignore grade_smooth.py > grade_smooth.out
Per lone galaxy: ../real/grade_real.py's own reading (H1, H2, H3, C) on the runs of this folder."""
import math, pathlib, re, sys
import numpy as np
HS = pathlib.Path(__file__).resolve().parent; p = HS.parent / 'real' / 'grade_real.py'; t = p.read_text(); t = t[:t.index("if __name__ == '__main__':")]
def R_(a, b, n=1):
    global t
    assert t.count(a) == n, (t.count(a), a); t = t.replace(a, b)
R_("more_real_{n}", "more_smooth_{n}"); R_("two_real_{n}", "two_smooth_{n}"); g = {'__name__': 'gr', '__file__': str(p)}; exec(compile(t, str(p), 'exec'), g); W, A0, SEVEN = g['W'], g['A0'], g['SEVEN']; rd = lambda n: (HS / n).read_text() if (HS / n).exists() else ''; OWN = ('lower', 'higher', 'half'); piece = lambda test, row: '\n'.join(p.split('\n', 1)[1] for p in rd('rows_rest.out').split('## ')[1:] if p.startswith(f'{test}, row {row}:'))       # rows that move the step have their own N, W, E, T (rows_rest.py)
ROWS = {'lower': 'step 0.2 lower', 'higher': 'step 0.2 higher', 'half': 'step half as wide', 'fine': 'twice the clock shells', 'grain': 'three times the cold shells'}; X4 = (10., 10.5, 11., 11.5); three = lambda v, a, b: None if v is None else 'PASS' if v <= a else 'STRAINED' if v <= b else 'FAIL'
def stars(prog, n, f, x):
    z = np.load(W / (f'more_smooth_{n}.npz' if prog == 'one' else f'two_smooth_{n}.npz')); k = f'{f} 5.41 {x:.3f} 0' if prog == 'one' else f'{f} {x:.2f} 0'
    if k not in z: return None
    q = z[k]; return float(np.interp(30, q[:, 0], q[:, 1] * q[:, 0]**2 / (4.49850e-6 if prog == 'one' else 4.30091e-6)) / 10**x)
def lost(prog, n, f):
    """galaxies without one pull, or without their stars"""
    o = {}
    for x in SEVEN:
        a = g['get'](prog, n, f, x)
        if a == 'none': return None
        b = g['bad'](a); s = stars(prog, n, f, x); b += [f'stars {s:.2f}'] if s is not None and s < .7 else []
        if b: o[x] = b
    return o
def light(prog, n, f):
    if prog == 'one': return next((re.search(r'-> (\w+)', l)[1] for l in rd(f'light_smooth_{f}.out').split('\n') if l.strip().startswith({'main': 'CLOCK THAT WEIGHS', 'wall': 'NO VOTE: cold', **ROWS}[n])), None)
    s = rd('second_light_smooth.out').split('\n')
    for i, l in enumerate(s):
        if l.startswith(f"== smooth_{n}, from the runs' own pull"): return next(re.search(r'-> (\w+)', x)[1] for x in s[i + 1:i + 3] if x.startswith(f))
def bunch(prog, f, n='main'):
    v = [float(re.search(r'whole (-?[\d.e+-]+)', l)[1]) for l in (piece(prog, n) if n in OWN else rd('bunch_' + prog + '.out')).split('\n') if l.startswith(f'[{f}] N, program {prog}')]; c = [float(re.search(r'old (-?[\d.e+-]+)', l)[1]) for l in rd('bunch_' + prog + '.out').split('\n') if l.startswith(f'[{f}] N, program {prog}')]; return max(v) if v else None, max(c) if c else None
def wall(f, n='main'):
    """greatest outward push inside an inward one, over the pull there"""
    o, on = [], False
    for l in (piece('wall', n) if n in OWN else rd('wall_by_hand.out')).split('\n'):
        if l.startswith('=='): on = f in l
        elif on and 'two actions mixed' in l: m = re.search(r'out ([-+][\d.]+) to', l); o.append(max(0., -float(m[1])))
    return max(o) if o else None
def heavy(prog, f, star='measured', n='main'):
    s = (piece('heavy', n) if n in OWN else rd('heavies_smooth.out')).split('== without')[0].split('\n'); return next((l.split('-> ')[1].split(';')[0] for l in s if l.startswith(f'[{f}] E, ' + ('first' if prog == 'one' else 'second')) and star in l.split(':')[0]), None), next((re.search(r'groups [\d.]+: (.*?);', l)[1] for l in s if l.startswith(f'[{f}] T:')), None)
sys.path[:0] = [str(HS.parents[1] / 'zones' / 'travel'), str(HS.parents[1] / 'zones'), str(HS.parents[1] / 'clusters')]; sys.argv = ['x', 'none']
import travel_sum as Q, rest_sum as S; D = S.D; _z = {}
def clusters(prog, f, r):
    k = prog, f, r
    if k in _z: return _z[k]
    p = {x: W / f'ns_{prog}_{f}_gal_smooth_main_{r}_{x:g}.npz' for x in X4}
    if not all(y.exists() for y in p.values()): return None
    z = {x: np.load(y) for x, y in p.items()}; E = D.O.ready(f); I = [D.place(q)[0] < 1 for q in E]; z3 = lambda n: float(np.concatenate([D.on(S.table(f, n), q)[i] for q, i in zip(E, I)]).mean()); m = np.mean([z[x]['n'][1:] for x in X4[1:]], 0); a, b = z3({x: z[x]['n'][1:] for x in X4}), z3({x: z[x]['pushed'] for x in X4}); s = .44 * max(q['n'][0] for q in z.values()); e2 = abs(m[0] - .005) / .03; e3, eh = [abs(S.READ - c * a) / S.ERR for c in (.75, .5)]; P = float(np.mean([z[x]['depth'] for x in X4[1:]])); hi, lo = max(z[x]['psi'].max() for x in X4), min(z[x]['psi'].min() for x in X4)
    _z[k] = dict(Z1=Q.safe(s), Z2=Q.word(e2), Z3=Q.word(e3), P=three(P, .3, 3.)), f'Z1 {s:.4f} | Z2 {m[0]:+.3f} dex, {e2:.1f} errors | Z3 {.75 * a:+.3f}, {e3:.1f} errors; one in two inside {eh:.1f} {Q.word(eh)}; with the push {.75 * b:+.3f} | P {P:.2f} (rise at most {hi:.2f}, fall {-lo:.2f}) | at 10, 20, 30 kpc ' + ' '.join(f'{y:+.3f}' for y in m[1:]) + ' | 10^10 Msun ' + ' '.join(f'{y:+.3f}' for y in z[10.]['n'][1:]); return _z[k]
def letters(prog, f, n='main', c='main', star='measured'):
    r = g['runs'](prog, n, f)
    if r is None or clusters(prog, f, c) is None: return None
    L = [lost(prog, d, f) for d in ('main', 'draw1', 'draw2')] if n == 'main' else [lost(prog, n, f)]; k = sum(len(v) for v in L); b, _ = bunch(prog, f, n); E, T = heavy(prog, f, star, n)
    return dict(N=three(b, .3, 1.), W=three(wall(f, n), .3, 1.), R=three(k, *((1, 2) if n == 'main' else (0, 1))), H2=r[0]['H2'], H3=r[0]['H3'], C=r[0]['C'], L=light(prog, n, f), T={'CURED': 'PASS', 'NOT CURED': 'FAIL'}.get(T, T), E=E, **clusters(prog, f, c)[0]), f'{k} of {7 * len(L)} lost' + (': ' + '; '.join(f'10^{x:g} ' + ', '.join(w) for v in L for x, w in v.items()) if k else '') + ' | ' + r[1].split(' | ', 1)[1]
BAD, OK = ('FAIL', 'OUT', 'BREAKS', 'NOT SAFE'), ('PASS', 'AGREES', 'SAFE')
def word(a, b):
    F = [k for k in a if a[k] in BAD and b[k] in BAD]; O = [k for k in a if (a[k] in BAD) != (b[k] in BAD)]; s = [sum(v not in OK and v not in BAD for v in q.values()) for q in (a, b)]; miss = [k for q in (a, b) for k, v in q.items() if v is None]
    if miss: return 'NOT ALL THERE YET: ' + ', '.join(sorted(set(miss))), F, O
    if F or a['N'] != 'PASS' or b['N'] != 'PASS': return 'NO: ' + ', '.join(F or ['N']), F, O
    return ('FOUND' if not O and max(s) <= 2 else 'FOUND, STRAINED'), F, O
if __name__ == '__main__':
    for f in A0:
        a, b = letters('one', f), letters('two', f)
        if a is None or b is None: print(f'== {f}: not all there yet'); continue
        w0, F0, O0 = word(a[0], b[0]); print(f'== {f}: {w0}' + (f'; one program fails and the other does not at {", ".join(O0)}' if O0 else '')); chg = []
        for p, x in (('one', a), ('two', b)): print(f'   program {p}: ' + ', '.join(f'{k} {v}' for k, v in x[0].items())); print('        ' + x[1]); print('        bunching: this rule {:.3g}, old reading (control) {:.3g}'.format(*bunch(p, f)) + f'; wall {wall(f):.2f}'); print('        ' + clusters(p, f, 'main')[1])
        for name, k in [(v, dict(n=n)) for n, v in ROWS.items()] + [('light stars (Kroupa)', dict(star='Kroupa')), ('heavy stars (Salpeter)', dict(star='Salpeter')), ('cluster of 1e14', dict(c='14')), ('cluster of 10^14.5', dict(c='14.5'))]:
            x, y = letters('one', f, **k), letters('two', f, **k)
            if x is None or y is None: print(f'   {name}: NOT RUN'); continue
            w, F, O = word(x[0], y[0]); c = w != w0; chg += [name] * c; print(f'   {name}: {w}' + (f'; only one program at {", ".join(O)}' if O else '') + ('   <- changes' if c else ''))
            if 'n' in k or 'c' in k:
                for p, q in (('one', x), ('two', y)): print(f'        {p}: ' + ' '.join(f'{i} {v}' for i, v in q[0].items()) + (f' | bunching {bunch(p, f, k["n"])[0]:.3g}, wall {wall(f, k["n"]):.2f}' if k.get('n') in OWN else '') + ' | ' + (q[1] if 'n' in k else clusters(p, f, k['c'])[1]))
        print(f'   [{f}] {w0}' + (', FRAGILE: ' + '; '.join(chg) if chg else ', no row changes it'))
        for p in ('one', 'two'):
            r, q = g['runs'](p, 'wall', f), clusters(p, f, 'whole_pull')
            if r: print(f'   no vote, cold pull first, program {p}: {len(lost(p, "wall", f))} of 7 lost | ' + ' '.join(f'{k} {v}' for k, v in r[0].items()) + ' | ' + r[1])
            if q: print(f'   no vote, whole pull of the cluster counted, program {p}: ' + ' '.join(f'{k} {v}' for k, v in q[0].items()) + ' | ' + q[1])
            print(f'   no vote, heavier ones, program {p}: ' + '; '.join(f'10^{x:g} ' + ('stops' if (y := g['get'](p, 'main', f, x)) is None else ', '.join(f'{r} kpc {m:.2f} +- {s:.2f}' for r, (m, s) in zip((15, 30, 100), y['m'])) + f', stars {stars(p, "main", f, x):.2f}') for x in (11.75, 12.)))
