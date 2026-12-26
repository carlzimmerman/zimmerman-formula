"""Runs settled.c (LINE_SETTLED.md). python3 runs.py lines [both] | main | early | late | shares | both | stay | n100 | n500 | n1000 | own | pull
lines: S1 to S5 -> printed. The others: where the settled zone ends over ordinary mass, share, footing -> _external_data/one_pull_settled/runs_<name>.npz for light.py. About a minute each on a free machine"""
import math, os, pathlib, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp
H = pathlib.Path(__file__).resolve().parent; STORE = H.parents[3] / '_external_data' / 'one_pull_settled'; ACC = 3.0857e19 / 3.15576e16**2; A0 = {'canonical': 9.3603e-11 / ACC, 'alt': 1.1312e-10 / ACC}
G, H0, OM = 4.49850e-6, .674 * .1022712, .315; OL = 1 - OM; RHO = 3 * H0**2 * OM / (8 * math.pi * G); tof = lambda z: 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * (1 + z)**-1.5)
T = pathlib.Path(tempfile.mkdtemp()); [subprocess.run(['cc', '-O2', '-o', str(T / n), str(p), '-lm'], check=True) for n, p in (('settled', H / 'settled.c'), ('two', H.parent / 'two.c'))]
zg = lambda lm: float(np.interp(lm, [9, 10, 11, 12], [2.5, 2., 2., 1.5]))
def bare(M, share, zc, tilt=.3):
    """when the same patch turns round with no law"""
    Mg = M * (1 + share); a = 1 / 31.; Hi = H0 * math.sqrt(OM / a**3 + OL); out = []
    for x in (.1, .5, 1.):
        p = 1.686 * (1 + zc) / 31. * math.sqrt(2) / math.sqrt(x**tilt + x * x); r = (3 * x * Mg / (4 * math.pi * RHO / a**3 * (1 + p)))**(1 / 3); e = lambda t, y: y[1]; e.terminal = True; e.direction = -1
        s = solve_ivp(lambda t, y: [y[1], -G * x * Mg / y[0]**2 + OL * H0**2 * y[0]], (tof(30.), tof(0.)), [r, Hi * r * (1 - p / 3)], events=e, rtol=1e-8, atol=1e-8); out.append(float(s.t_events[0][0]) if len(s.t_events[0]) else math.inf)
    return out
def go(j):
    f, M, share, zc, mode, n, prog, nd, nc, h, track = j; o = subprocess.run([str(T / prog), repr(A0[f]), repr(M), str(share), '10', '.1', 'two', str(zc), '120', str(nd), str(nc), str(h), '0.' if zc < 0 else '.3', '150', *([mode, str(n), str(track)] if prog == 'settled' else [])], capture_output=True, text=True).stdout.split('\n'); d = {'Z': {}, 'D': {}, 'E': {}, 'T': [], 'P': {}, 'END': None, 'MEAN': None}
    for l in o:
        w = l.split()
        if not w: continue
        if w[0] == 'D': d['D'][float(w[1])] = float(w[2]), np.array([[float(x) for x in y.split(':')] for y in w[3:]])
        elif w[0] in 'ZE': d[w[0]][float(w[1])] = [float(x) for x in w[2:]]
        elif w[0] == 'T': d['T'].append([float(x) for x in w[1:]])
        elif w[0] == 'P': d['P'][float(w[1])] = [[float(x) for x in y.split(':')] for y in w[2:]]
        elif w[0] == 'END': d['END'] = (float(w[1]), ' '.join(w[2:]))
        else: d[w[0]] = [float(x) for x in w[1:]]
    return j, d
SUM = ((1e11, 5.41, 2.), (1e10, 5.41, 2.), (1e11, 29., 2.))
# a patch that never turns round (zc below 0) has an even middle (tilt 0), as in ../run2.py; my first run gave it the tilt of the others, and S4 failed for that (lines_first.out)
def lines(md='law'):
    law = [(f, M, s, z, md, 200, 'settled', 500, nc, .004, .25) for f in A0 for M, s, z in SUM + ((1e12, 5.41, 1.5),) for nc in (140, 280)]; web = [(f, 1e11, 5.41, z, md, 200, 'settled', 500, 140, .004, 0) for f in A0 for z in (-.5, -.35, -.2)]; kn = [(f, M, s, z, m, 200, p, 500, 140, .004, 0) for f in A0 for M, s, z in SUM for m, p in (('on', 'settled'), ('', 'two'), ('off', 'settled'))] + [(f, M, s, z, 'off', 200, 'settled', 2000, 280, .004, 0) for f in A0 for M, s, z in SUM]; wait = [(f, 1e11, 5.41, 2., 'wait', 200, 'settled', 500, 140, .004, 0) for f in A0]
    with ThreadPoolExecutor(10) as ex: R = dict(ex.map(go, law + web + kn + wait))
    for f in A0:
        w = 0; v = []; v2 = []
        for M, s, z in SUM:
            a, b, c = (R[(f, M, s, z, m, 200, p, 500, 140, .004, 0)] for m, p in (('on', 'settled'), ('', 'two'), ('off', 'settled'))); w = max([w] + [abs(a['MEAN'][2 * i] - b['MEAN'][2 * i]) for i in range(3)]); q = min(c['P'][0.], key=lambda x: abs(math.log(x[0] / 100))); v.append(q[2]); v2.append(min(R[(f, M, s, z, 'off', 200, 'settled', 2000, 280, .004, 0)]['P'][0.], key=lambda x: abs(math.log(x[0] / 100)))[2])
        print(f'[{f}] S1 q always on against ../two.c: worst of nine averages {w:.4f} apart (line 0.01); q always off: pull over ordinary gravity\'s with all the matter at 100 kpc today {", ".join(f"{x:.3f}" for x in v)} (line 2 per cent), with 2,000 cold and 280 clock shells {", ".join(f"{x:.3f}" for x in v2)} -> {"PASS" if w < .01 and all(abs(x - 1) < .02 for x in v) else "PASS on the finer shells alone" if w < .01 and all(abs(x - 1) < .02 for x in v2) else "FAIL"}')
        d = R[(f, 1e11, 5.41, 2., 'wait', 200, 'settled', 500, 140, .004, 0)]; print(f'[{f}] first way, the clock waits altogether: ' + (f'ENDS at {d["END"][0]:.2f} Gyr, {d["END"][1]}' if d['END'] else 'runs to today'))
        ok = {}
        for M, s, z in SUM + ((1e12, 5.41, 1.5),):
            for nc in (140, 280):
                d = R[(f, M, s, z, md, 200, 'settled', 500, nc, .004, .25)]; m, b = d['MEAN'], bare(M, s, z); late = max(x / y - 1 for x, y in zip(d['TA'], b)); hole = [t for t in d['T'] if t[3] > 3]
                print(f'[{f}] {M:.0e} Msun, cold {s:g}, {nc} clock shells: ' + (f'ENDS at {d["END"][0]:.2f}: {d["END"][1]}' if d['END'] else 'pull over the law\'s from z = 0.5 on, 30, 100, 300 kpc: ' + ', '.join(f'{m[2 * i]:.2f} +- {m[2 * i + 1]:.2f}' for i in range(3)) + '; zone ends, z = 2, 1, .5, .2, 0: ' + ', '.join(f'{d["E"][x][0]:.0f}' + (f' (and again out to {d["E"][x][1]:.0f})' if d['E'][x][1] > 1.2 * d['E'][x][0] else '') for x in (2., 1., .5, .2, 0.)) + f'; latest turn-round {100 * late:+.0f} per cent; most pull over the larger of the two {d["S5"][0]:.2f} at {d["S5"][2]:.0f} kpc, {d["S5"][1]:.1f} Gyr; least q in the inner half {d["S5"][3]:.2f}' + (f'; HOLES in the zone from {hole[0][0]:.1f} to {hole[-1][0]:.1f} Gyr, least pull at 100 kpc then {min(t[4] for t in hole):.2f} of the law\'s' if hole else '')))
                if nc == 140: ok[M, s] = d, late
        A = [(M, s) for M, s, _ in SUM]; e = lambda k, i: abs(ok[k][0]['MEAN'][2 * i] - 1) < .1; print(f'[{f}] S2 one pull: 30 kpc ' + ', '.join('yes' if e(k, 0) else 'NO' for k in A) + '; 100 kpc (1e11 alone) ' + ', '.join('yes' if e(k, 1) else 'NO' for k in A if k[0] == 1e11) + ' -> ' + ('PASS' if all(e(k, 0) for k in A) and all(e(k, 1) for k in A if k[0] == 1e11) else 'FAIL'))
        print(f'[{f}] S3 it forms -> ' + ('PASS' if all(ok[k][1] <= .1 and not ok[k][0]['END'] for k in A) else 'FAIL')); W = [R[(f, 1e11, 5.41, z, md, 200, 'settled', 500, 140, .004, 0)] for z in (-.5, -.35, -.2)]
        print(f'[{f}] S4 growth: three patches that hardly gather: ' + ', '.join('turns round even with no law, does not count' if math.isfinite(bare(1e11, 5.41, z, 0.)[0]) else f'stops at {d["END"][0]:.1f} Gyr' if d['END'] else 'never turns round' for z, d in zip((-.5, -.35, -.2), W)) + '; greatest s, q where space is under 3 times the mean: ' + ', '.join(f'{d["HOT"][4]:.4f}, {d["S5"][4]:.4f}' for d in W) + ' -> ' + ('PASS' if all(d['HOT'][4] < .01 and d['S5'][4] < .01 and not d['END'] for z, d in zip((-.5, -.35, -.2), W) if not math.isfinite(bare(1e11, 5.41, z, 0.)[0])) else 'FAIL'))
        print(f'[{f}] S5 nowhere both -> ' + ('PASS' if all(ok[k][0]['S5'][0] <= 1.1 and ok[k][0]['S5'][3] > .99 for k in ok) else 'FAIL'))
MODES = dict(main=('law', 200), early=('law', 200), late=('law', 200), stay=('stay', 200), n100=('law', 100), n500=('law', 500), n1000=('law', 1000), own=('own', 200), pull=('pull', 200), count=('count', 200), both=('both', 200), shares=('law', 200))
def grid(n):
    LM = np.arange(9., 12.001, .125 if n == 'main' else .25); m, k = MODES[n]; FT = A0 if n in ('main', 'both', 'early', 'late') else ('canonical',); SH = (8., 12., 18.) if n == 'shares' else (5.41, 29.); J = [(f, 10**float(x), s, zg(x) if n not in ('early', 'late') else {'early': 4., 'late': 1.}[n], m, k, 'settled', 500, 280 if n in ('main', 'both') else 140, .004, 0) for f in FT for s in SH for x in LM]
    with ThreadPoolExecutor(10) as ex: R = list(ex.map(go, J))
    out = dict(lm=LM); bad, hole = [], []
    for j, d in R:
        key = f'{j[0]} {j[2]:g} {math.log10(j[1]):.3f}'
        if .2 not in d['D'] or 0. not in d['D']: bad.append((key, d['END'])); continue
        for z, t in (('02', .2), ('0', 0.)):
            re, q = d['D'][t]; out[f'{key} {z}'] = np.column_stack([q[:, :5], np.full(len(q), re)]); hole += [f'{key} z={t:g}: {d["E"][t][0]:.0f} then {d["E"][t][1]:.0f}'] * (d['E'][t][1] > 1.2 * d['E'][t][0])
    STORE.mkdir(exist_ok=True); np.savez_compressed(STORE / f'runs_{n}.npz', **out); print(n, len(J), 'runs; no answer:', bad); print('  zones with a hole:', hole)
    for f in FT:
        for s in SH: print(f'  {f}, cold {s:g}: settled zone ends at z = 0.2, kpc, for log mass ' + ', '.join(f'{x:.2f}: {out[k][0, 5]:.0f}' for x in LM[::2 if n == 'main' else 1] if (k := f'{f} {s:g} {x:.3f} 02') in out))
if __name__ == '__main__':
    lines(sys.argv[2] if len(sys.argv) > 2 else 'law') if sys.argv[1] == 'lines' else grid(sys.argv[1])
