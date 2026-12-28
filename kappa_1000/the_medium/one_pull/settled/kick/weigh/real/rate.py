"""How often does a galaxy lose its one pull, or its stars? After the graded runs, no vote: a nudge to any setting changes which galaxy is lost, so one set of runs says little. Counts over the seven masses of LINE_REAL.md (15, 30, 100 kpc), both footings, rows of like kind together. python3 -W ignore rate.py > rate.out"""
import importlib.util, math, pathlib
import numpy as np
H = pathlib.Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location('gr', H / 'grade_real.py'); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); W = m.W
def stars(prog, n, f, x):
    z = np.load(W / (f'more_real_{n}.npz' if prog == 'one' else f'two_real_{n}.npz')); k = f'{f} 5.41 {x:.3f} 0' if prog == 'one' else f'{f} {x:.2f} 0'
    if k not in z: return None
    q = z[k]; return float(np.interp(30, q[:, 0], q[:, 1] * q[:, 0]**2 / (4.49850e-6 if prog == 'one' else 4.30091e-6)) / 10**x)
ACC = 3.0857e19 / 3.15576e16**2; A_ = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
def seen(prog, n, f, x):
    """at one moment, today and at z = 0.2: is the pull at 15 or 30 kpc more than 0.26 dex (twice the measured scatter of the law) off the law's?"""
    z = np.load(W / (f'more_real_{n}.npz' if prog == 'one' else f'two_real_{n}.npz')); o = []
    for a, b in (('02', '0.2'), ('0', '0')):
        k = f'{f} 5.41 {x:.3f} {a}' if prog == 'one' else f'{f} {x:.2f} {b}'
        if k not in z: continue
        q = z[k]; gb = q[:, 1]; a0 = A_[f] / ACC if prog == 'one' else A_[f] * 3.0856776e19 / 1e6; y = (q[:, 1] + q[:, 2] + q[:, 3] + q[:, 7 if prog == 'one' else 6]) / (gb / 2 + np.sqrt(gb * gb / 4 + a0 * gb)); o.append(any(not (v > 0 and abs(math.log10(v)) < .26) for v in np.interp((15., 30.), q[:, 0], y)))
    return o
G = [('no switch, or switch without its push', ['off', 'nopush']), ('graded settings, four draws (the graded one and three more)', ['main', 'draw1', 'draw2', 'draw3']), ('the same with four times finer steps for matter', ['steps']), ('the same with three times the cold shells, three draws', ['grain1', 'grain2', 'grain3']), ('other galaxies: wider, smaller, hot gas nearer, farther', ['wide', 'small', 'near', 'far']), ('other settings of the clock: step, kick, twice the clock shells', ['before', 'v250', 'v350', 'fine']), ('reading twice as wide', ['broad']), ('reading half as wide', ['narrow', 'narrow_steps']), ('old way of shells meeting', ['carry']), ('gathered near z = 4', ['early']), ('gathered near z = 1', ['late'])]
for t, R in G:
    print(f'== {t}'); tot = [0, 0, 0, 0]; T_ = []
    for prog in ('one', 'two'):
        n = lost = st = stop = 0; near = far = 0; by = {x: [0, 0] for x in m.SEVEN}; off100 = 0
        for r in R:
            for f in m.A0:
                for x in m.SEVEN:
                    a = m.get(prog, r, f, x)
                    if a == 'none': continue
                    T_ += seen(prog, r, f, x)
                    n += 1; by[x][1] += 1; b = m.bad(a); q = None if a is None else stars(prog, r, f, x); stop += a is None; lost += bool(b); by[x][0] += bool(b); st += q is not None and q < .7; far += bool(b) and all(w.startswith('100') for w in b)
        if n: print(f'   program {prog}: {lost} of {n} lose one pull ({100 * lost / n:.0f} per cent; {far} of them at 100 kpc only; {stop} stop), {st} lose their stars | by mass ' + ', '.join(f'10^{x:g} {a}/{b}' for x, (a, b) in by.items() if b)); tot = [tot[0] + lost, tot[1] + n, tot[2] + st, tot[3] + stop]
    if tot[1]: p = tot[0] / tot[1]; e = math.sqrt(max(p * (1 - p), .25 / tot[1]) / tot[1]); print(f'   both: {100 * p:.0f} +- {100 * e:.0f} per cent lose one pull, {100 * tot[2] / tot[1]:.0f} per cent their stars; caught at one moment with a pull at 15 or 30 kpc more than 0.26 dex off the law\'s: {sum(T_)} of {len(T_)} looks')
print('== letters of each draw (the light, clusters and ellipticals were not run for the new ones)')
for f in m.A0:
    for r in ('main', 'draw1', 'draw2', 'draw3', 'grain1', 'grain2', 'grain3'):
        o = [(p, m.runs(p, r, f)) for p in ('one', 'two')]
        if all(q for p, q in o): print(f'   {f}, {r}: ' + ' | '.join(f'{p} ' + ' '.join(f'{k} {v}' for k, v in q[0].items()) + f', {q[1].split(" | ")[0].split(" (")[0]}' for p, q in o))
