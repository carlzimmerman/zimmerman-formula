"""The word of LINE_WEIGH.md, read by program from the outputs beside this file: every letter, both programs, every row that may change the word. A run that stops gives no number; its letter counts as not met. python3 -W ignore word_weigh.py > word_weigh.out"""
import pathlib, re, sys
H = pathlib.Path(__file__).resolve().parent; sys.argv = ['x']; g = {'__name__': 'grade', '__file__': str(H / 'grade_weigh.py')}; exec(compile((H / 'grade_weigh.py').read_text(), 'grade_weigh', 'exec'), g); grade = g['grade']
VOTE = {'main': 'CLOCK THAT WEIGHS', 'narrow': 'reading twice as sharp', 'broad': 'reading half as sharp', 'before': 'step of the page before', 'v250': 'kick 250 km/s', 'v350': 'kick 350 km/s', 'early': 'gathered near z = 4', 'late': 'gathered near z = 1', 'fine': 'twice the clock shells'}
BES = {'nopush': 'NO VOTE: without the new push', 'compact': 'NO VOTE: galaxies as compact as real ones', 'compact_before': 'NO VOTE: compact, step of the page before', 'compact_nopush': 'NO VOTE: compact, without the new push', 'compact_off': 'NO VOTE: compact, no such switch', 'compact_shells': 'NO VOTE: compact, four times the shells', 'mixed': 'NO VOTE: inner half compact', 'middling': 'NO VOTE: middling size', 'compact_share': 'NO VOTE: compact, momentum shared', 'main_share': 'NO VOTE: momentum shared'}
rd = lambda n: (H / n).read_text() if (H / n).exists() else ''
def light(prog, n, f):
    if prog == 'one': return next((re.search(r'-> (\w+)', l)[1] for l in rd(f'light_weigh_{f}.out').split('\n') if l.strip().startswith({**VOTE, **BES}[n])), None)
    t = rd('second_light_weigh.out').split('\n')
    for i, l in enumerate(t):
        if l.startswith(f"== {n}, from the runs' own pull"): return next(re.search(r'-> (\w+)', x)[1] for x in t[i + 1:i + 3] if x.startswith(f))
def E(prog, f, star='measured'): return next((l.split('-> ')[1].split(';')[0] for l in rd('heavies.out').split('\n') if l.startswith(f'[{f}] E, ' + ('first' if prog == 'one' else 'second')) and star in l.split(':')[0]), None)
def Z(prog, f, c, half=False):
    for l in rd('clusters_weigh.out').split('\n'):
        if l.startswith(f'[{f}] galaxies of row main, cluster {c}, program {prog}'): return dict(Z1=re.search(r'Z1 \S+ (\w+)', l)[1], Z2=re.search(r'Z2 .*? errors (\w+)', l)[1], Z3=re.search(r'inside \S+ (\w+)' if half else r'Z3 .*? errors (\w+)', l)[1], P=re.search(r'P \S+ (\w+)', l)[1])
def letters(prog, f, n='main', star='measured', c='14.25', half=False):
    r = grade(prog, n, f)
    if not r: return None
    return {**r[0], 'L': light(prog, n, f), 'E': E(prog, f, star), 'T': next(l.split(': ')[2].split(';')[0] for l in rd('heavies.out').split('\n') if l.startswith(f'[{f}] T:')), **Z(prog, f, c, half)}
BAD = ('FAIL', 'FAILS', 'NOT CURED', 'NOT SAFE', None); GOOD = ('PASS', 'AGREES', 'CURED', 'SAFE')
def word(a, b):
    F = [k for k in a if a[k] in BAD and b[k] in BAD]; O = [k for k in a if (a[k] in BAD) != (b[k] in BAD)]
    return F, O, ('FAILS AT ' + ', '.join(F)) if F else ('CANNOT TELL AT ' + ', '.join(O)) if O else 'HOLDS' if all(x[k] in GOOD for x in (a, b) for k in x) else 'STRAINED'
if __name__ == '__main__':
    for f in g['A0']:
        a, b = letters('one', f), letters('two', f); F0, O0, w0 = word(a, b); print(f'== {f}: {w0}' + (f'; one program fails and the other does not at {", ".join(O0)}' if O0 else '')); off = {}
        for p, x in (('one', a), ('two', b)): print(f'   program {p}: ' + ', '.join(f'{k} {v}' for k, v in x.items()))
        rows = [(n, dict(n=n, c='before' if n == 'before' else '14.25')) for n in VOTE if n != 'main'] + [('light stars (Kroupa)', dict(star='Kroupa')), ('heavy stars (Salpeter)', dict(star='Salpeter')), ('cluster of 1e14', dict(c='14')), ('cluster of 10^14.5', dict(c='14.5')), ('one disc in two inside', dict(half=True))]
        for n, k in rows:
            x, y = letters('one', f, **k), letters('two', f, **k)
            if x is None or y is None: print(f'   {n}: not run'); continue
            F, O, w = word(x, y); lost = [q for q in F0 if q not in F]; off.update({q: off.get(q, []) + [n] for q in lost}); print(f'   {n}: {w}' + (f'; only one program at {", ".join(O)}' if O else '') + (f'   <- takes off {", ".join(lost)}' if lost else ''))
        print('   ' + ('FRAGILE: ' + '; '.join(f'{q} comes off in {", ".join(v)}' for q, v in off.items()) if off else 'no row takes a letter off') + '; letters no row takes off: ' + (', '.join(q for q in F0 if q not in off) or 'none'))
        for n in BES:
            o = []
            for p in ('one', 'two'):
                r = grade(p, n, f)
                if r: o.append(f'{p}: ' + ' '.join(f'{k} {v}' for k, v in r[0].items()) + f' L {light(p, n, f)}')
            if o: print(f'   no vote, {n}: ' + ' | '.join(o))
