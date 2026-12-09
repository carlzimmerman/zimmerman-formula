#!/usr/bin/env python3
"""TSK1 information only (after the real read): nearest grammar values to T0 and T2, and the
library's reach in log10 T, per tier and footing.  Not a gate; no criterion depends on it."""
import json, os, numpy as np
import tsk1_kernel as K
np.seterr(all='ignore')
out = {}
for f in ('canonical', 'alt'):
    for tier, names in (('core', K.CORE), ('extended', K.EXT)):
        lib = K.library(names, f, K.DIM_T)
        r = {'reach_log10T': [round(float(lib['logv'].min()), 2), round(float(lib['logv'].max()), 2)],
             'n_values': int(len(lib['logv']))}
        for t in ('T0', 'T2'):
            lo, hi = K.TARGETS[t]
            d = np.where(lib['logv'] < lo, lo - lib['logv'], np.where(lib['logv'] > hi, lib['logv'] - hi, 0))
            i = int(np.argmin(d))
            win = (lib['logv'] > lo - 2) & (lib['logv'] < hi + 2)
            r[t] = dict(nearest=K.fmt(lib, i), log10=round(float(lib['logv'][i]), 3),
                        dex_outside_interval=round(float(d[i]), 3),
                        n_values_within_2dex=int(win.sum()))
        out[f'{f}_{tier}'] = r
        print(f, tier, r)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nearest.json'), 'w'), indent=1)
