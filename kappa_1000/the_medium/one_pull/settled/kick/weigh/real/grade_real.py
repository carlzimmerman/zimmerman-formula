"""Letters and word of LINE_REAL.md, read by program from the stored runs and the outputs beside this file. python3 -W ignore grade_real.py > grade_real.out"""
import math, pathlib, re, sys
import numpy as np
HR = pathlib.Path(__file__).resolve().parent; sys.argv = ['x']; p = HR.parent / 'word_weigh.py'; g = {'__name__': 'word', '__file__': str(p)}; exec(compile(p.read_text(), 'word_weigh', 'exec'), g); q_ = g['g']; W, bare, zg, A0, word = q_['W'], q_['bare'], q_['zg'], q_['A0'], g['word']
SEVEN = (10., 10.25, 10.5, 10.75, 11., 11.25, 11.5); LOW = (9.5, *SEVEN[:5]); WHEN = {'early': 4., 'late': 1.}; rd = lambda n: (HR / n).read_text() if (HR / n).exists() else ''
s_ = (HR / 'light_real.py').read_text(); d_ = {}; exec(s_[s_.index("VOTE = {'gal"):s_.index('\n', s_.index("VOTE = {'gal"))], d_); VOTE = {v: k for k, v in d_['VOTE'].items()}; BES = {v: k for k, v in d_['BES'].items()}
def get(prog, n, f, x):
    """pull over the law's (mean, swing) at 15, 30, 100 kpc, lateness, most pull over the larger of the two, push as a speed at z = 0.2 and 0. None: stopped. 'none': row not run"""
    p = W / (f'more_real_{n}.npz' if prog == 'one' else f'two_real_{n}.npz')
    if not p.exists(): return 'none'
    z = np.load(p); k = f'{f} 5.41 {x:.3f} sum' if prog == 'one' else f'{f} {x:.2f} sum'
    if k not in z: return None
    s = z[k]
    if prog == 'one': return dict(m=[(s[16], s[17]), (s[0], s[1]), (s[2], s[3])], late=s[13], most=s[8], step=[v if v == v else 0. for v in s[14:16]])
    return dict(m=[(s[13], s[14]), (s[0], s[1]), (s[2], s[3])], late=max(a / b - 1 for a, b in zip(s[6:9], bare(10**x, 5.41, WHEN.get(n) or zg(x)))), most=s[9], step=[v if v == v else 0. for v in s[10:12]])
def bad(a, at=(0, 1, 2)): return ['stops'] if a is None else [f'{r} kpc {a["m"][i][0]:.2f} +- {a["m"][i][1]:.2f}' for i, r in enumerate((15, 30, 100)) if i in at and not (abs(a['m'][i][0] - 1) <= .1 and a['m'][i][1] < .3)]
three = lambda n: 'PASS' if n == 0 else 'STRAINED' if n == 1 else 'FAIL'
def runs(prog, n, f):
    r = {x: get(prog, n, f, x) for x in (9.5, *SEVEN)}
    if any(v == 'none' for v in r.values()): return None
    lost = {x: b for x in SEVEN if (b := bad(r[x]))}; over = {x: 9. if r[x] is None else r[x]['most'] for x in SEVEN if r[x] is None or r[x]['most'] > 1.1}; late = max(9. if r[x] is None else r[x]['late'] for x in (10., 11.)); v = [np.mean(r[x]['step']) for x in LOW if r[x] is not None]; c = float(np.mean(v)) if v else math.nan; dark = 'greatest' in rd('webs.out') and 'STOPS' not in rd('webs.out') and all(float(y) < .01 for l in rd('webs.out').split('\n') if 'greatest' in l for y in re.findall(r'(\d\.\d{4})', l))
    return dict(H1=three(len(lost)), H2='FAIL' if not dark else 'PASS' if late <= .1 else 'STRAINED' if late <= .2 else 'FAIL', H3=three(len(over)), C='PASS' if c < 150 else 'STRAINED' if c <= 300 else 'FAIL'), f'lost {len(lost)} of 7' + (' (' + '; '.join(f'10^{x:g} ' + ', '.join(b) for x, b in lost.items()) + ')' if lost else '') + f' | late {100 * late:+.0f} per cent | both at once {len(over)} of 7' + (' (' + ', '.join(f'10^{x:g} {y:.2f}' for x, y in over.items()) + ')' if over else '') + f' | push {c:.0f} km/s'
def light(prog, n, f):
    if prog == 'one': return next((re.search(r'-> (\w+)', l)[1] for l in rd(f'light_real_{f}.out').split('\n') if l.strip().startswith({'main': 'CLOCK THAT WEIGHS', **VOTE, **BES}[n])), None)
    t = rd('second_light_real.out').split('\n')
    for i, l in enumerate(t):
        if l.startswith(f"== real_{n}, from the runs' own pull"): return next(re.search(r'-> (\w+)', x)[1] for x in t[i + 1:i + 3] if x.startswith(f))
def E(prog, f, star): return next((l.split('-> ')[1].split(';')[0] for l in rd('heavies_real.out').split('\n') if l.startswith(f'[{f}] E, ' + ('first' if prog == 'one' else 'second')) and star in l.split(':')[0]), None)
def Z(prog, f, c, half):
    for l in rd('clusters_real.out').split('\n'):
        if l.startswith(f'[{f}] galaxies of row real_main, cluster {c}, program {prog}'): return dict(Z1=re.search(r'Z1 \S+ (\w+(?: SAFE)?)', l)[1], Z2=re.search(r'Z2 .*? errors (\w+)', l)[1], Z3=re.search(r'inside \S+ (\w+)' if half else r'Z3 .*? errors (\w+)', l)[1], P=re.search(r'P \S+ (\w+)', l)[1])
    return dict(Z1=None, Z2=None, Z3=None, P=None)
def letters(prog, f, n='main', star='measured', c='14.25', half=False):
    r = runs(prog, n, f)
    if r: return {**r[0], 'L': light(prog, n, f), 'E': E(prog, f, star), 'T': next((l.split(': ')[2].split(';')[0] for l in rd('heavies_real.out').split('\n') if l.startswith(f'[{f}] T:')), None), **Z(prog, f, c, half)}
if __name__ == '__main__':
    for f in A0:
        a, b = letters('one', f), letters('two', f); F0, O0, w0 = word(a, b); print(f'== {f}: {w0}' + (f'; one program fails and the other does not at {", ".join(O0)}' if O0 and F0 else ''))
        for p, x in (('one', a), ('two', b)): print(f'   program {p}: ' + ', '.join(f'{k} {v}' for k, v in x.items())); print('        ' + runs(p, 'main', f)[1])
        chg = []
        for n, k in [(n, dict(n=n, c='before' if n == 'before' else '14.25')) for n in VOTE] + [('light stars (Kroupa)', dict(star='Kroupa')), ('heavy stars (Salpeter)', dict(star='Salpeter')), ('cluster of 1e14', dict(c='14')), ('cluster of 10^14.5', dict(c='14.5')), ('one disc in two inside', dict(half=True))]:
            x, y = letters('one', f, **k), letters('two', f, **k)
            if n == 'carry': y = b      # program two has no such rule: its graded letters stand
            if x is None or y is None: print(f'   {n}: NOT RUN'); continue
            F, O, w = word(x, y); c = w != w0 or F != F0; chg += [n] * c; print(f'   {VOTE.get(n, n)}: {w}' + (f'; only one program at {", ".join(O)}' if O and F else '') + ('   <- changes' if c else ''))
            if n in VOTE:
                for p in ('one', 'two'):
                    r = runs(p, n, f)
                    if r and not (n == 'carry' and p == 'two'): print(f'        {p}: ' + ' '.join(f'{k} {v}' for k, v in r[0].items()) + f' L {light(p, n, f)} | ' + r[1])
        print(f'   [{f}] {w0}' + (', FRAGILE: ' + '; '.join(VOTE.get(n, n) for n in chg) if chg else ', no row changes it'))
        for n in BES:
            for p in ('one', 'two'):
                r = runs(p, n, f)
                if r: print(f'   {BES[n]}, {p}: ' + ' '.join(f'{k} {v}' for k, v in r[0].items()) + f' L {light(p, n, f)} | ' + r[1])
        for p in ('one', 'two'): print(f'   no vote, heavier ones, {p}: ' + '; '.join(f'10^{x:g} ' + ('stops' if (y := get(p, 'main', f, x)) is None else ', '.join(f'{r} kpc {m:.2f} +- {s:.2f}' for r, (m, s) in zip((15, 30, 100), y['m']))) for x in (11.75, 12.)))
