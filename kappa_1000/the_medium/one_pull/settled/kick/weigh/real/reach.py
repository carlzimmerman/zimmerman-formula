"""How far out does the one steady pull reach? From the stored graded runs at z = 0.2 and today: pull on ordinary matter (law's extra, kick left out, push counted) over the law's, radius by radius; first radius beyond 10 kpc where it is more than 10 per cent off, as a part of the zone; and how much of the zone outside it is off. No vote. python3 -W ignore reach.py > reach.out"""
import pathlib, sys
import numpy as np
W = pathlib.Path(__file__).resolve().parents[7] / '_external_data' / 'one_pull_settled_weigh'; ACC = 3.0857e19 / 3.15576e16**2; A = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
for f in A:
    for prog in ('one', 'two'):
        z = np.load(W / ('more_real_main.npz' if prog == 'one' else 'two_real_main.npz')); o = []
        for x in np.arange(10., 12.01, .25):
            t = []
            for a, b in (('02', '0.2'), ('0', '0')):
                k = f'{f} 5.41 {x:.3f} {a}' if prog == 'one' else f'{f} {x:.2f} {b}'
                if k not in z: t.append('no run'); continue
                q = z[k]; r, gb, gc, X, Q = q[:, :5].T; kg = q[:, 7] if prog == 'one' else q[:, 6]; a0 = A[f] / ACC if prog == 'one' else A[f] * 3.0856776e19 / 1e6; law = gb / 2 + np.sqrt(gb * gb / 4 + a0 * gb); on = Q > .5
                if not on.any(): t.append('no zone'); continue
                e = r[on].max(); i = (r > 10) & (r <= .97 * e); y = ((gb + gc + X + kg) / law)[i]; R = r[i]; off = np.abs(y - 1) > .1; t.append(f'{R[off][0] if off.any() else e:.0f} of {e:.0f} kpc, {100 * off.mean():.0f} per cent of the shells beyond 10 kpc off' + (f', worst {y[np.abs(y - 1).argmax()]:.1f}' if off.any() else ''))
            o.append(f'      10^{x:g}: z = 0.2: {t[0]}; today: {t[1]}')
        print(f'[{f}] program {prog}: holds out to'); print('\n'.join(o))
