"""D1, D2, D3, D5 of LINE_FIRST.md (and of LINE_SECOND.md): runs one.c over the settings. python3 run.py first|past|check; under a minute each when the machine is free."""
import math, subprocess, sys, tempfile, pathlib
from concurrent.futures import ThreadPoolExecutor
ACC = 3.0857e19 / 3.15576e16**2; A0 = {'canonical': 9.3603e-11 / ACC, 'alt': 1.1312e-10 / ACC}; HERE = pathlib.Path(__file__).resolve().parent
EXE = str(pathlib.Path(tempfile.mkdtemp()) / 'one'); subprocess.run(['cc', '-O2', '-o', EXE, str(HERE / 'one.c'), '-lm'], check=True)
def go(j):
    f, M, s, lam0, k1, form, zc, nb, nd, nc, h, stop, lim = j; o = subprocess.run([EXE, repr(A0[f]), *map(str, j[1:])], capture_output=True, text=True).stdout.split('\n'); d = {'Z': {}, 'END': None, 'MEAN': None}
    for l in o:
        w = l.split()
        if not w: continue
        if w[0] == 'Z': d['Z'][float(w[1])] = [float(x) for x in w[2:]]
        elif w[0] == 'END': d['END'] = (float(w[1]), ' '.join(w[2:]))
        elif w[0] == 'BAD': d['BAD'] = [float(x) for x in w[1:]]
        else: d[w[0]] = [float(x) for x in w[1:]]
    return j, d
def show(o, long=True):
    (f, M, s, lam0, k1, form, zc, nb, nd, nc, h, stop, lim), d = o; print(f'{f}, {M:.0e} Msun ordinary, cold {s:g} times that, lam0 {lam0:g}, K1 {k1:g} H0, count {form}, together near z = {zc:g} [{nb}+{nd}+{nc} shells, {d["STEPS"][0]:.0f} steps, {d["STEPS"][1]:.0f} retried, {d["STEPS"][2]:.0f} s]')
    print('      turns round (tenth, half, whole): ' + ', '.join(f'{x:.2f}' for x in d['TA']) + ' Gyr' + (f'; ENDS at {d["END"][0]:.2f} Gyr: {d["END"][1]}' if d['END'] else '; runs to today'))
    if 'BAD' in d: b = d['BAD']; print(f'      health line fails first at {b[0]:.2f} Gyr, {b[1]:.3g} kpc, where the cold pull is {b[2]:.3f} a0 and K = {b[3]:.3f} H0')
    else: w = d['HEALTH']; print(f'      health: least bend over the clock\'s own {w[0]:.3f} at {w[1]:.2f} Gyr, {w[2]:.3g} kpc')
    if long:
        for z in (3., 2., 1., .5, .2, 0.):
            if z in d['Z']: w = d['Z'][z]; print(f'      z = {z:<4g} whole pull over the law\'s on ordinary matter at 30, 100, 300, 1000 kpc: ' + ' '.join(f'{x:6.3f}' for x in w[:4]) + '   cold over ordinary inside: ' + ' '.join(f'{x:5.1f}' for x in w[4:8]) + f'   clock at 100 kpc {w[8]:6.1f} km/s   speed there {w[9]:.0f} km/s   at rest out to {w[10]:.0f} kpc')
    if d['MEAN']: m = d['MEAN']; print('      average from z = 0.5 on: ' + ', '.join(f'{m[2 * i]:.3f} +- {m[2 * i + 1]:.3f}' for i in range(4)))
    sys.stdout.flush()
N = (120, 500, 140, .004); SET = ((.03, .1), (.009, .15), (.0037, .2)); PATCH = ((1e11, 5.41, 2.), (1e10, 5.41, 2.), (1e11, 29., 2.), (1e12, 5.41, 1.5))
if __name__ == '__main__':
    w = sys.argv[1]
    J = {'first': [(f, M, s, l, k, 'swap', z, *N, 1, 40) for l, k in SET for M, s, z in PATCH for f in A0] + [(f, 1e11, 5.41, .03, .1, 'off', 2., *N, 1, 40) for f in A0],
         'past': [('canonical', M, s, .03, .1, 'swap', z, 120, 500, n, .004, 0, 30) for M, s, z in PATCH[:3] for n in (100, 140, 220)],
         'check': [('canonical', 1e11, 5.41, .03, .1, 'swap', 2., *n, 1, 40) for n in ((120, 500, 140, .002), (120, 500, 280, .004), (120, 2000, 140, .004), (240, 500, 140, .004))] + [('canonical', 1e11, 5.41, .03, .1, 'swap', z, *N, 1, 40) for z in (1., 4.)] + [('canonical', 1e9, 5.41, .03, .1, 'swap', 2., *N, 1, 40), ('canonical', 1e14, 5.41, .03, .1, 'swap', .4, *N, 1, 40)]}[w]
    with ThreadPoolExecutor(6) as ex:
        for o in ex.map(go, J): show(o)
