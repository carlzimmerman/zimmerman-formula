"""SPS5 blind second program: build R(k,z) tables for every model row. Output cache_r2/r2_R_tables.npz."""
import os
import json
import numpy as np
import r2_halo as h

HERE = os.path.dirname(os.path.abspath(__file__))
ZG = np.array([0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.65, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.5])
KG = np.logspace(-4, 2, 121)
ROWS = {
    'a1': dict(gamma=0.0),
    'a3_eps0.1': dict(gamma=11.0),
    'a3_eps0.01': dict(gamma=101.0),
    'a3_eps1': dict(gamma=2.0),
    'a1_half': dict(gamma=0.0, xfac=0.5),
    'a3_eps0.1_half': dict(gamma=11.0, xfac=0.5),
    'a1_V12': dict(gamma=0.0, fb=0.5 / 6.41),
    'a3_eps0.1_V12': dict(gamma=11.0, fb=0.5 / 6.41),
}
if __name__ == '__main__':
    out = {'z': ZG, 'k': KG}
    diags = {}
    for foot, a0 in h.A0.items():
        for name, kw in ROWS.items():
            R, d = h.R_table(a0, kw['gamma'], ZG, KG, xfac=kw.get('xfac', 1.0), fb=kw.get('fb', h.FB))
            out[f'{foot}|{name}'] = R
            diags[f'{foot}|{name}'] = d
            print(foot, name, 'R(z=0.3, k=0.1,0.3,1,3) =',
                  [round(float(np.interp(np.log(kk), np.log(KG), R[5])), 4) for kk in (0.1, 0.3, 1, 3)], flush=True)
    R0, _ = h.R_table(h.A0['canonical'], 0.0, ZG, KG, zero_extra=True)
    out['zero'] = R0
    print('K5 zero extra: max |R-1| =', float(abs(R0 - 1).max()))
    np.savez(os.path.join(HERE, 'cache_r2', 'r2_R_tables.npz'), **out)
    json.dump(diags, open(os.path.join(HERE, 'r2_R_diag.json'), 'w'), indent=1)
