"""Runs weigh.c (LINE_WEIGH.md) and stores what it gives. python3 -W ignore runs_weigh.py <row> [<footing>]      rows: see ROWS; 'webs': two patches that never turn round; 'same': the mark at infinity against the stored runs of ../kick.c
-> _external_data/one_pull_settled_weigh/runs_<row>.npz (for the light: radius, ordinary pull, cold pull, the law's extra, place settled, zone's end) and more_<row>.npz (the same with the switch, the push, its potential; averages from z = 0.5 on). The compact rows were added after the first runs: ../kick.c lets ordinary matter come to rest at about 0.7 of the radius where it turned round, so its galaxies are far wider than real ones"""
import os, pathlib, sys
import numpy as np
HW = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x']; p = HW.parent / 'runs_kick.py'; t = p.read_text(); __file__ = str(p); exec(compile(t[:t.index("def go(j):")], str(p), 'exec'))
OUT = HW.parents[5] / '_external_data' / 'one_pull_settled_weigh'; subprocess.run(['cc', '-O2', '-o', str(T / 'weigh'), str(HW / 'weigh.c'), '-lm'], check=True); NW = int(os.environ.get('NW', 6)); LM = np.arange(9., 12.001, .25)
BASE = dict(lo=12.5, hi=13.28, wid=1 / 3, push=1, sub=8, spin=.5, nb=120, nd=500, nc=140, v=300., when=None, share=0)
ROWS = dict(main={}, narrow=dict(wid=1 / 6, nd=2000), broad=dict(wid=2 / 3), before=dict(lo=12.75, hi=13.25), v250=dict(v=250.), v350=dict(v=350.), early=dict(when=4.), late=dict(when=1.), fine=dict(nc=280), nopush=dict(push=0),
    compact=dict(spin=.002), compact_nopush=dict(spin=.002, push=0), compact_off=dict(spin=.002, lo=99., hi=99.), compact_narrow=dict(spin=.002, wid=1 / 6, nd=2000), compact_before=dict(spin=.002, lo=12.75, hi=13.25), off=dict(lo=99., hi=99., sub=1), shells=dict(nb=480, nd=2000), compact_shells=dict(spin=.002, nb=240, nd=2000), mixed=dict(spin=-.002, nb=240, nd=2000), middling=dict(spin=.03, nb=240, nd=2000), main_share=dict(share=1), compact_share=dict(spin=.002, share=1), mixed_share=dict(spin=-.002, nb=240, nd=2000, share=1),
    heavy={}, compact_heavy=dict(spin=.002, nb=240, nd=2000))
def one(j):
    f, M, zc, o = j; k = dict(BASE, **o); h = .004 * min(1, 300 / k['v'] * (M / 1e10)**(1 / 3))
    for low, sub in (('1e-6', k['sub']), ('1e-3', k['sub']), ('1e-3', 3 * k['sub'])):      # as in ../runs_kick.py: a run that stops is made again with a floor under the law's strength; here, if need be, a third time with finer steps for matter
        o_ = subprocess.run([str(T / 'weigh'), repr(A0[f]), repr(M), '5.41', '10', '.1', 'two', str(zc), str(k['nb']), str(k['nd']), str(k['nc']), str(h), '0.' if zc < 0 else '.3', '600', 'both', '200', '0', repr(k['v']), '1', low, *(repr(float(k[x])) for x in ('lo', 'hi', 'wid')), str(k['push']), str(sub), repr(k['spin']), str(k['share'])], capture_output=True, text=True).stdout.split('\n'); d = {'D': {}, 'E': {}, 'END': None, 'low': low, 'sub': sub}
        for l in o_:
            w = l.split()
            if not w: continue
            if w[0] == 'D': d['D'][float(w[1])] = float(w[2]), np.array([[float(x) for x in y.split(':')] for y in w[3:]])
            elif w[0] == 'E': d['E'][float(w[1])] = [float(x) for x in w[2:]]
            elif w[0] == 'END': d['END'] = (float(w[1]), ' '.join(w[2:]))
            elif w[0] in ('MEAN', 'PSH', 'S5', 'HOT', 'TA', 'STEPS'): d[w[0]] = [float(x) for x in w[1:]]
        if not d['END']: break
    return d
def many(J):
    ex = ThreadPoolExecutor(NW); return ex.map(one, J)
def tell(f, x, d, zc): return f'[{f}] 10^{x:g} Msun: ' + (f'STOPS at {d["END"][0]:.2f} billion years: {d["END"][1]}' if d['END'] else 'pull over the law\'s at 30, 100, 300 kpc ' + ', '.join(f'{d["MEAN"][2 * i]:.2f} +- {d["MEAN"][2 * i + 1]:.2f}' for i in range(3)) + f'; latest turn-round {100 * max(a / b - 1 for a, b in zip(d["TA"], bare(10**x, 5.41, zc))):+.0f} per cent; most pull over the larger of the two {d["S5"][0]:.2f} at {d["S5"][2]:.0f} kpc; zone ends z = 1, .5, .2, 0: ' + ', '.join(f'{d["E"][z][0]:.0f}/{d["E"][z][1]:.0f}' for z in (1., .5, .2, 0.)) + f'; dark share of the zone {d["PSH"][1]:.2f}; push from 10 kpc to the edge, as a speed: mean {d["PSH"][0]:.0f}, ' + ', '.join(f'z = {z:g}: {step(d, z):.0f}' for z in (.2, 0.)) + ' km/s') + (f' (floor {d["low"]}, {d["sub"]} steps for matter)' if d['low'] != '1e-6' else '')
def step(d, z):
    e, q = d['D'][z]; w = (q[:, 0] > 10) & (q[:, 0] < max(d['E'][z][0], 11)); return float(np.sqrt(2 * np.ptp(q[w, 8])) * .977792) if w.any() else 0.
if __name__ == '__main__':
    n = mine[0]; FT = mine[1:] or list(A0); OUT.mkdir(exist_ok=True)
    if n == 'webs':
        J = [(f, 1e11, z, {}) for f in FT for z in (-.5, -.35)]
        for j, d in zip(J, many(J)): print(f'[{j[0]}] a patch that never turns round ({j[2]}): ' + (f'STOPS {d["END"]}' if d['END'] else f'greatest s, q under 3 times the mean {d["HOT"][4]:.4f}, {d["S5"][4]:.4f} (line 0.01)'), flush=True)
        sys.exit()
    if n == 'same':
        # ../kick.c itself with the same steps (the stored grid of 26 December has below 1e10 Msun sensitive to rounding: against it the worst is 0.10 in five of those runs, and 0.00000 from 1e10 up)
        J = [(f, 10**x, zg(x), ROWS['off']) for f in FT for x in (9., 9.25, 9.5, 9.75, 10., 11., 11.5, 12.)]; w = 0; subprocess.run(['cc', '-O2', '-o', str(T / 'old'), str(HW.parent / 'kick.c'), '-lm'], check=True); ex = ThreadPoolExecutor(NW)
        old = lambda j, low: subprocess.run([str(T / 'old'), repr(A0[j[0]]), repr(j[1]), '5.41', '10', '.1', 'two', str(j[2]), '120', '500', '140', str(.004 * min(1, (j[1] / 1e10)**(1 / 3))), '.3', '600', 'both', '200', '0', '300.0', '1', low], capture_output=True, text=True).stdout
        R = list(ex.map(one, J))
        for j, d, o in zip(J, R, ex.map(lambda x: old(x[0], x[1]['low']), zip(J, R))):
            q = d['D'][0.][1]; a = np.array([[float(x) for x in y.split(':')] for l in o.split('\n') if l.startswith('D 0 ') for y in l.split()[3:]]); r = np.geomspace(10, 1000, 60); y = lambda p: np.interp(r, p[:, 0], p[:, 1] + p[:, 2] + p[:, 3]); c = np.abs(y(q) / y(a) - 1).max(); w = max(w, c); print(f'(a) mark at infinity, {j[0]}, 10^{np.log10(j[1]):g} Msun: pull today against ../kick.c, 10 to 1,000 kpc, worst {c:.5f}', flush=True)
        print(f'(a) worst {w:.5f} (line 0.01)'); sys.exit()
    # heavy: lumps of small groups, gathered as in ../clusters/grid.py
    ms = (10., 11., 11.5) if n == 'shells' else (12.25, 12.5, 12.75, 13., 13.25) if n.endswith('heavy') else LM; when = lambda x: float(np.interp(x, [12, 13, 14.5], [1.5, 1., .5])) if n.endswith('heavy') else zg(x); J = [(f, 10**float(x), ROWS[n].get('when') or when(x), ROWS[n]) for f in FT for x in ms]; a, b = {'lm': np.array(ms)}, {}
    if (OUT / f'runs_{n}.npz').exists(): a.update(np.load(OUT / f'runs_{n}.npz')); b.update(np.load(OUT / f'more_{n}.npz'))
    print(f'== {n}: {ROWS[n] or "the graded clock"}', flush=True)
    for j, d in zip(J, many(J)):
        x = np.log10(j[1]); k = f'{j[0]} 5.41 {x:.3f}'; print(tell(j[0], x, d, j[2]), flush=True)
        for z, s in ((.2, '02'), (0., '0')):
            if z in d['D']: e, q = d['D'][z]; a[f'{k} {s}'] = np.column_stack([q[:, :5], np.full(len(q), max(d['E'][z][1], 0.))]); b[f'{k} {s}'] = q
        if not d['END']: b[f'{k} sum'] = np.array([*d['MEAN'][:6], *d['PSH'], *d['S5'], max(p / q - 1 for p, q in zip(d['TA'], bare(j[1], 5.41, j[2]))), step(d, .2), step(d, 0.)])
        np.savez_compressed(OUT / f'runs_{n}.npz', **a); np.savez_compressed(OUT / f'more_{n}.npz', **b)
