"""How spread out is the ordinary matter of the model galaxies? Radius that holds a tenth, half and nine tenths of what is inside the zone, from the stored runs. No vote. python3 -W ignore sizes.py > sizes.out"""
import pathlib
import numpy as np
D = pathlib.Path(__file__).resolve().parents[6] / '_external_data'
def look(p, said):
    if not p.exists(): return
    z = np.load(p); print(f'== {said}')
    for f in ('canonical', 'alt'):
        o = []
        for x in (10., 10.5, 11., 11.5):
            q = []
            for s in ('02', '0'):
                k = f'{f} 5.41 {x:.3f} {s}'
                if k in z:
                    a = z[k]; r, gb = a[:, 0], a[:, 1]; e = max(a[a[:, 4] > .5, 0].max() if (a[:, 4] > .5).any() else 100., 30.); m = np.maximum.accumulate(np.where(r <= e, gb * r * r / 4.49850e-6, 0)); q.append('/'.join(f'{r[np.searchsorted(m, w * m[-1])]:.0f}' for w in (.1, .5, .9)) + f' of {m[-1] / 10**x:.1f}')
            if q: o.append(f'10^{x:g}: ' + ' then '.join(q))
        print(f'   {f}: ' + '; '.join(o))
print('kpc with a tenth/half/nine tenths of the ordinary matter in the zone, and that matter over the named mass; at z = 0.2 then at z = 0')
for d, n, said in (('one_pull_settled_kick', 'runs_main', 'the runs of the page on the kick, voting row, stored 26 December'), ('one_pull_settled_weigh', 'more_nopush', 'graded row without the push'), ('one_pull_settled_weigh', 'more_main', 'graded row'), ('one_pull_settled_weigh', 'more_mixed', 'inner half compact'), ('one_pull_settled_weigh', 'more_middling', 'middling'), ('one_pull_settled_weigh', 'more_compact', 'compact')): look(D / d / f'{n}.npz', said)
p = pathlib.Path(__file__).resolve().parents[6] / 'real_research' / 'data' / 'SPARC_Lelli2016c.mrt'; o = []
for l in p.read_text().split('\n')[90:]:
    w = l.split()
    if len(w) < 18: continue
    q = [float(w[i]) for i in (7, 9, 13, 14)]      # light at 3.6 microns, half-light radius, hydrogen, its radius (the columns stand apart by blanks, not at the bytes the head of the file gives)
    o.append((np.log10((.5 * q[0] + 1.33 * q[2]) * 1e9), q[1], q[3], .5 * q[0], 1.33 * q[2]))
o = np.array(o); print(f'== real discs, SPARC ({len(o)}; stars at half a sun per sun of light, gas 1.33 times the hydrogen): middle values')
for x in (10., 10.5, 11., 11.4):
    w = np.abs(o[:, 0] - x) < .2; print(f'   10^{x:g} ({w.sum()}): half the starlight within {np.median(o[w, 1]):.1f} kpc (16 to 84 per cent: {np.percentile(o[w, 1], 16):.1f} to {np.percentile(o[w, 1], 84):.1f}); hydrogen seen out to {np.median(o[w & (o[:, 2] > 0), 2]):.0f} kpc; gas {100 * np.median(o[w, 4] / (o[w, 3] + o[w, 4])):.0f} per cent')
