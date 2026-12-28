"""Check after the slip of program two: its stored runs must differ from the old clock's (two_real_*), galaxy by galaxy; and how close the mass just outside a galaxy's surface in a cluster comes to the step. python3 -W ignore not_the_old_clock.py"""
import pathlib
import numpy as np
import clusters_one as C
W = pathlib.Path(__file__).resolve().parent.parents[6] / '_external_data' / 'one_pull_settled_weigh'
for new, old in (('two_smooth', 'two_real'), ('more_smooth', 'more_real')):
    for r in ('main', 'draw1', 'draw2'):
        a, b = W / f'{new}_{r}.npz', W / f'{old}_{r}.npz'
        if not (a.exists() and b.exists()): print(new, r, 'no old run to compare'); continue
        a, b = np.load(a), np.load(b); k = [x for x in a if x in b.files and a[x].dtype.kind == 'f']; same = sum(a[x].shape == b[x].shape and np.array_equal(a[x], b[x], equal_nan=True) for x in k); print(f'{new} {r}: {len(k)} tables in both, {same} the same')
for f in ('canonical', 'alt'):
    for cl in ('14', 'main', '14.5'):
        try: b = C.O.cluster(f, 14.25 if cl == 'main' else float(cl))
        except Exception as e: print(f, cl, type(e).__name__, e); continue
        print(f'[{f}] cluster {cl}: all mass inside 900 kpc 10^{np.log10(float(sum(np.interp(900., b.r, y) for y in np.atleast_2d(b.m)))):.2f}')
in_ = [float(np.max(np.load(p)['lM'])) for p in W.glob('ns_*_gal_smooth_main_*.npz') if '_whole_pull_' not in p.name]; print(f'all mass inside a galaxy\'s surface in a cluster: at most 10^{max(in_):.2f} in {len(in_)} runs')
