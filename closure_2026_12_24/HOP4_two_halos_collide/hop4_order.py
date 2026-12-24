"""HOP4, on paper: how much order (in units of k per bit) a mark must carry so that a finished halo stays of one mark when its bits touch and may change either way.
A bit alone in a foreign mark sits y(r) lower in energy than one of the halo's own mark (y: depth of the halo's push). Warmth u counts as a simple gas, kT = 2u/3 per unit mass. Both ways open, equal rates but for energy and order:
foreign share x = exp(y/kT - s), so s = y/kT + ln(1/x). python3 -B hop4_order.py -> hop4_order.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import glob, os, re
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); E = H + '/../../_external_data/hop4'; G = 4.49852e-6; D0 = .08 / 1.08; OUT = []
def say(s): print(s); OUT.append(s)
for f, a0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    a0 *= 3.15576e16 ** 2 / 3.08568e19
    for M in ('5e9', '5e10', '1.5e11'):
        for h in ('1', '4', '10'):
            p = '%s/halo_%s_%s_%s.txt' % (E, f, M, h)
            if not os.path.exists(p): continue
            d = np.loadtxt(p); d = d[np.argsort(d[:, 0])]; r, m, calm, u = d[:, 0], d[:, 3], d[:, 4] > 0, d[:, 5]; D = G * np.cumsum(m * calm) / r ** 2 / a0
            on = np.where(D >= D0)[0]; R = r[on[-1]]; g = np.where(D >= D0, np.maximum(D0, D / np.maximum(1 - D, 1e-3)), 0) * a0; g[r > R] = 0
            y = np.concatenate([np.cumsum((g[1:] * np.diff(r))[::-1])[::-1], [0]]); k = calm & (r < R); kT = 2 * u[k] / 3; q = y[k] / np.maximum(kT, 1e-9); w = m[k] / m[k].sum(); o = np.argsort(q); c = np.cumsum(w[o]); Q = [q[o][np.searchsorted(c, x)] for x in (.1, .5, .9)]
            say('%-9s %-6s history %-2s R %.0f kpc, depth/kT for a tenth, half, nine tenths of the charge inside R: %.1f, %.1f, %.1f; order needed for a foreign share of 3 per cent at the middle one: %.0f k' % (f, M, h, R, *Q, Q[1] + np.log(1 / .03)))
say('HOP4; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop4_order.out', 'w').write('\n'.join(OUT) + '\n')
