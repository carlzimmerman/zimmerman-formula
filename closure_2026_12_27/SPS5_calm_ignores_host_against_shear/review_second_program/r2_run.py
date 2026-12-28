"""SPS5 blind second program: run all fits. Usage: python3 r2_run.py [nproc]. Writes r2_fits.json."""
import os
import sys
import json
import time
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
FOOTS = ['canonical', 'alt']


def tasks():
    T = []
    # (label, fit, rtable, opts)
    for fit in ['lowered', 'floored']:
        T.append((f'{fit}|newton', fit, None, {}))
        for f in FOOTS:
            for r in ['a1', 'a3_eps0.1']:
                T.append((f'{fit}|{f}|{r}', fit, f'{f}|{r}', {}))
    for f in FOOTS:
        for r in ['a3_eps0.01', 'a3_eps1', 'a1_half', 'a3_eps0.1_half', 'a1_V12', 'a3_eps0.1_V12']:
            T.append((f'lowered|{f}|{r}', 'lowered', f'{f}|{r}', {}))
    for rob, opts in [('ampfree', dict(free_amp=True)), ('noIA', dict(fix_A0=True)), ('nzwide', dict(dz_widen=2.0))]:
        T.append((f'lowered_{rob}|newton', 'lowered', None, opts))
        for f in FOOTS:
            for r in ['a1', 'a3_eps0.1']:
                T.append((f'lowered_{rob}|{f}|{r}', 'lowered', f'{f}|{r}', opts))
    T.append(('lowered|zero_mutation', 'lowered', 'zero', {}))
    return T


def work(t):
    import r2_like as L
    label, fit, rt, opts = t
    t0 = time.time()
    d = L.Data()
    m = L.Model(d, 0.15)
    if rt is not None:
        R = np.load(os.path.join(HERE, 'cache_r2', 'r2_R_tables.npz'))
        m.set_R(R['z'], R['k'], R[rt])
    m.dz_widen = opts.get('dz_widen', 1.0)
    s8min = 0.15 if fit == 'lowered' else 0.40
    starts = [0.81, 0.65, 0.5, 0.4, 0.3, 0.2] if fit == 'lowered' else [0.81, 0.65, 0.5, 0.4]
    chi2, x = m.fit(s8min, starts=starts, fix_A0=opts.get('fix_A0', False), free_amp=opts.get('free_amp', False))
    parts = m.chi2_parts(x)
    out = dict(label=label, chi2=float(chi2), sigma8=float(x[0]), logT=float(x[1]), A_IA=float(x[2]),
               dz=[float(v) for v in x[3:]], chi2_data=parts[0], chi2_dz=parts[1], chi2_s8=float(parts[2]),
               seconds=time.time() - t0)
    print(label, 'done', flush=True)
    return out


if __name__ == '__main__':
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    only = sys.argv[2] if len(sys.argv) > 2 else None
    T = [t for t in tasks() if only is None or only in t[0]]
    with Pool(nproc) as p:
        res = p.map(work, T, chunksize=1)
    path = os.path.join(HERE, 'r2_fits.json')
    old = json.load(open(path)) if os.path.exists(path) else {}
    old.update({r['label']: r for r in res})
    json.dump(old, open(path, 'w'), indent=1)
