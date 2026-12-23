"""GWP1B: known answers on whole clusters: s_c 1e9 (plain threshold clock) and 1e-3 (ordinary halo), coarse runs. python3 known_c.py"""
from grid import *
from multiprocessing import Pool
T = [('c', k, f, sc, t, .35, .4, '') for sc in (1e9, 1e-3) for t in (2., 4.) for f in A0 for k in KIND]
if __name__ == '__main__':
    for c in T: one(c)
    out = open('known_c.out', 'w'); ok = True
    for c in T:
        d = np.load(name(*c)); k = np.log((d['K'] / Klaw(d['b'])).mean(0)); 
        if c[3] > 1: good = abs(k[1]) < .1; s = 'asked 0 at 100 kpc within 0.1'
        else:
            e = np.load(name('c', c[1], 'canonical', 0., 0., .35, .4)); f = A0['canonical'] / A0[c[2]]; w = np.log((e['K'] * f / Klaw(e['b'] * f)).mean(0)); good = abs(k[1] - w[1]) < .02; s = f'asked {w[1]:.3f} (no push) within 0.02'
        ok &= good; x = f"{c[1]} {c[2]} s_c {c[3]:g} tau {c[4]:g}: ln K/K_law at 50 100 300 1000 kpc {np.round(k[[0, 1, 4, 7]], 3)}, {s}: {'PASS' if good else 'FAIL'}"; print(x); out.write(x + '\n')
    out.write('KNOWN ANSWERS s_c huge and tiny: ' + ('PASS' if ok else 'FAIL') + '\n')
