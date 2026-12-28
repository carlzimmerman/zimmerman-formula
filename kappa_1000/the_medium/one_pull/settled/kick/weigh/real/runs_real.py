"""Runs ../weigh.c with galaxies of measured size (LINE_REAL.md). python3 -W ignore runs_real.py <row> [<footing>] | seats [<mass> ...]
-> _external_data/one_pull_settled_weigh/runs_real_<row>.npz, more_real_<row>.npz, laid out as ../runs_weigh.py lays them out; at the end of each 'sum': pull over the law's at 15 kpc, its swing. SEAT: ordinary mass inside, seat, radius today"""
import os, pathlib, sys
import numpy as np
HR = pathlib.Path(__file__).resolve().parent; mine_ = sys.argv[1:]; sys.argv = ['x', 'none']; p = HR.parent / 'runs_weigh.py'; t = p.read_text(); __file__ = str(p); a = "str(k['share'])], capture_output"; assert t.count(a) == 1; t = t.replace(a, "str(k['share']), '1', repr(float(k['size'])), repr(float(k['rest'])), repr(float(k['seed']))], capture_output"); a = "'S5', 'HOT', 'TA', 'STEPS'): d[w[0]] = [float(x) for x in w[1:]]"; assert t.count(a) == 1; t = t.replace(a, a + "\n            elif w[0] == 'SEAT': d['SEAT'] = np.array([[float(x) for x in y.split(':')] for y in w[1:]])"); exec(compile(t[:t.index("if __name__ == '__main__'")], str(p), 'exec'))
BASE.update(nb=240, nd=2000, share=1, size=1., rest=1., seed=0); SEVEN = (10., 10.25, 10.5, 10.75, 11., 11.25, 11.5); ALL13 = tuple(np.arange(9., 12.001, .25)); NINE = (9.5, *SEVEN, 12.)
REAL = dict(main={}, off=dict(lo=99., hi=99.), nopush=dict(push=0), wide=dict(size=1.6), small=dict(size=1 / 1.6), near=dict(rest=.5), far=dict(rest=2.), carry=dict(share=0), narrow=dict(wid=1 / 6), broad=dict(wid=2 / 3), before=dict(lo=12.75, hi=13.25), v250=dict(v=250.), v350=dict(v=350.), early=dict(when=4.), late=dict(when=1.), fine=dict(nc=280), heavy={},
    steps=dict(sub=32), narrow_steps=dict(wid=1 / 6, sub=32), **{f'draw{i}': dict(seed=i) for i in (1, 2, 3)}, **{f'grain{i}': dict(seed=i, nd=6000) for i in (1, 2, 3)})      # added after the first runs, no vote: four times finer steps for matter; other draws of the cold shells' spins; the same with three times the cold shells
if __name__ == '__main__':
    n = mine_[0]
    if n == 'seats':
        J = [(f, 10**float(x), zg(float(x)), REAL['off']) for x in (mine_[1:] or (10, 11, 11.5)) for f in A0]
        for j, d in zip(J, many(J)):
            s = d.get('SEAT')
            if d['END'] or s is None: print(j[0], np.log10(j[1]), 'STOPS', d['END']); continue
            M = j[1]; o = [f'{np.interp(q * M, s[:, 0], s[:, 1]):.2f} asked, {np.interp(q * M, s[:, 0], s[:, 2]):.2f} today' for q in (.1, .5, .9, 1.5)]; print(f'(c) program one, {j[0]}, 10^{np.log10(M):g} Msun: radius with a tenth, half, nine tenths, one and a half times the named mass inside: ' + '; '.join(o) + f' | pull over the law\'s at 15 kpc {d["MEAN"][6]:.3f} +- {d["MEAN"][7]:.3f}, 30: {d["MEAN"][0]:.3f}, 100: {d["MEAN"][2]:.3f} | {d["STEPS"][2]:.0f} s, floor {d["low"]}, {d["sub"]} steps', flush=True)
        sys.exit()
    FT = mine_[1:] or list(A0); OUT.mkdir(exist_ok=True); ms = (12.25, 12.5, 12.75, 13., 13.25) if n == 'heavy' else ALL13 if n in ('main', 'off', 'nopush') else SEVEN if n[:4] in ('draw', 'grai') else NINE; when = lambda x: float(np.interp(x, [12, 13, 14.5], [1.5, 1., .5])) if n == 'heavy' else zg(x); J = [(f, 10**float(x), REAL[n].get('when') or when(x), REAL[n]) for f in FT for x in ms]
    a, b, tag = {'lm': np.array(ms if n == 'heavy' else ALL13)}, {}, f'real_{n}' + ('' if len(FT) == 2 else '.' + FT[0]); print(f'== {n}: {REAL[n] or "the graded clock"}', flush=True)
    for j, d in zip(J, many(J)):
        x = np.log10(j[1]); k = f'{j[0]} 5.41 {x:.3f}'; print(tell(j[0], x, d, j[2]) + ('' if d['END'] else f'; at 15 kpc {d["MEAN"][6]:.2f} +- {d["MEAN"][7]:.2f}'), flush=True)
        for z, s in ((.2, '02'), (0., '0')):
            if z in d['D']: e, q = d['D'][z]; a[f'{k} {s}'] = np.column_stack([q[:, :5], np.full(len(q), max(d['E'][z][1], 0.))]); b[f'{k} {s}'] = q
        if not d['END']: b[f'{k} sum'] = np.array([*d['MEAN'][:6], *d['PSH'], *d['S5'], max(p / q - 1 for p, q in zip(d['TA'], bare(j[1], 5.41, j[2]))), step(d, .2), step(d, 0.), *d['MEAN'][6:8]])
        np.savez_compressed(OUT / f'runs_{tag}.npz', **a); np.savez_compressed(OUT / f'more_{tag}.npz', **b)
