"""Runs kick.c (LINE_KICK.md); summaries as ../runs.py makes them. python3 runs_kick.py scan <footing> | lines <v_k> | grid <name> <v_k> | heavy <v_k> | steps | floor
scan: S2 and S3 with the price on, every v_k of the line -> the number that votes.  grid: where the zone ends over ordinary mass and share, for the light -> _external_data/one_pull_settled_kick/runs_<name>.npz
names: main (280 clock shells), half and twice (of v_k^2), early, late, n100, n500, alone<v_k> (no price), wide<v_k> (no vote: a kick large enough for heavier galaxies too).  heavy: which lumps can still switch on"""
import math, os, pathlib, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
H = pathlib.Path(__file__).resolve().parent; av, sys.argv = sys.argv, ['runs.py', 'none']; __file__, _f = str(H.parent / 'runs.py'), __file__
_t = pathlib.Path(__file__).read_text(); exec(compile(_t[:_t.index("if __name__ == '__main__'")], 'runs', 'exec')); sys.argv = av; __file__ = _f
H = pathlib.Path(_f).resolve().parent; STORE = STORE.parent / 'one_pull_settled_kick'; subprocess.run(['cc', '-O2', '-o', str(T / 'kick'), str(H / 'kick.c'), '-lm'], check=True); NW = int(os.environ.get('NW', 8)); go0 = go
VK = (50, 75, 100, 150, 200, 300, 400, 600, 900, 1200)
def go(j):
    """j = footing, mass, share, zc, mark, clock shells, track, v_k, price; summary by ../runs.py's own reader"""
    f, M, s, zc, n, nc, tr, v, pr = j; o = subprocess.run; h = .004 * min(1, 300 / max(v, 1) * (M / 1e10)**(1 / 3))      # a body must need several steps to cross the edge; with .004 throughout (scan.out) the 1e10 patch flew apart from 600 km/s on, with .001 it does not (steps.out)
    class C:      # hands ../runs.py's go() the kick's program and its two extra numbers
        run = staticmethod(lambda a, **k: o([str(T / 'kick'), *a[1:], repr(float(v)), str(pr)], **k))
    import types; run = lambda: types.FunctionType(go0.__code__, dict(go0.__globals__, subprocess=C))((f, M, s, zc, 'both', n, 'settled', 500, nc, h, tr))[1]; d = run()
    if d['END']:      # the solver stops where the law's strength is held near nothing for long; again with a floor of a thousandth (floor.out: where both finish they agree)
        C.run = staticmethod(lambda a, **k: o([str(T / 'kick'), *a[1:], repr(float(v)), str(pr), '1e-3'], **k)); e = run(); d = e if not e['END'] else d; d['again'] = True
    return j, d
def many(J):
    with ThreadPoolExecutor(NW) as ex: return dict(ex.map(go, J))
def late(d, M, s, z, tilt=.3): return max(x / y - 1 for x, y in zip(d['TA'], bare(M, s, z, tilt)))
def ok(d, M, s, z):
    """S2 and S3"""
    if d['END'] or not d['MEAN']: return False, False
    m = d['MEAN']; return abs(m[0] - 1) < .1 and (M != 1e11 or abs(m[2] - 1) < .1), late(d, M, s, z) <= .1
def scan(f):
    R = many([(f, M, s, z, 200, 140, 0, v, 1) for v in VK for M, s, z in SUM])
    for M, s, z in SUM:
        for v in VK:
            d = R[(f, M, s, z, 200, 140, 0, v, 1)]; m = d['MEAN']; a = ok(d, M, s, z)
            print(f'[{f}] {M:.0e} Msun, cold {s:g}, v_k {v:5d} km/s: ' + (f'ENDS at {d["END"][0]:.2f}: {d["END"][1]}' if d['END'] else 'pull 30, 100 kpc ' + ', '.join(f'{m[2 * i]:.2f} +- {m[2 * i + 1]:.2f}' for i in range(2)) + f'; zone z = 2, .5, 0: ' + ', '.join(f'{d["E"][x][0]:.0f}/{d["E"][x][1]:.0f}' for x in (2., .5, 0.)) + f'; turn-round {100 * late(d, M, s, z):+.0f} per cent; most pull {d["S5"][0]:.2f}') + f' -> S2 {"yes" if a[0] else "NO"}, S3 {"yes" if a[1] else "NO"}', flush=True)
    for s, k in ((5.41, SUM[:2]), (29., SUM[2:])):
        w = [v for v in VK if all(all(ok(R[(f, *q, 200, 140, 0, v, 1)], *q)) for q in k)]; print(f'[{f}] cold {s:g}: passes at {w or "none"} -> smallest {w[0] if w else "NONE, SPOILS"}', flush=True)
def lines(v):
    LAW = SUM + ((1e12, 5.41, 1.5),); J = [(f, M, s, z, 200, nc, .25, v, 1) for f in A0 for M, s, z in LAW for nc in (140, 280)]; W = [(f, 1e11, 5.41, z, 200, 140, 0, v, 1) for f in A0 for z in (-.5, -.35)]; R = many(J + W)
    for f in A0:
        good = {2: [], 3: [], 5: []}
        for M, s, z in LAW:
            for nc in (140, 280):
                d = R[(f, M, s, z, 200, nc, .25, v, 1)]; m = d['MEAN']; hole = [t for t in d['T'] if t[3] > 3 and t[0] > 3]
                print(f'[{f}] {M:.0e} Msun, cold {s:g}, {nc} clock shells, v_k {v:g}: ' + (f'ENDS at {d["END"][0]:.2f}: {d["END"][1]}' if d['END'] else 'pull with the kick over the law\'s from z = 0.5 on, 30, 100, 300 kpc: ' + ', '.join(f'{m[2 * i]:.2f} +- {m[2 * i + 1]:.2f}' for i in range(3)) + '; zone ends (inner/outer), z = 2, 1, .5, .2, 0: ' + ', '.join(f'{d["E"][x][0]:.0f}/{d["E"][x][1]:.0f}' for x in (2., 1., .5, .2, 0.)) + f'; latest turn-round {100 * late(d, M, s, z):+.0f} per cent; most pull over the larger of the two {d["S5"][0]:.2f} at {d["S5"][2]:.0f} kpc; least q in the inner half {d["S5"][3]:.2f}' + (f'; HOLES {hole[0][0]:.1f} to {hole[-1][0]:.1f} Gyr' if hole else '')), flush=True)
                if nc == 140 and (M, s, z) in SUM and s < 6: a = ok(d, M, s, z); good[2].append(a[0]); good[3].append(a[1])
                if nc == 140 and s < 6 and M < 1e12: good[5].append(not d['END'] and d['S5'][0] <= 1.1 and d['S5'][3] > .99)
        w = [R[(f, 1e11, 5.41, z, 200, 140, 0, v, 1)] for z in (-.5, -.35)]; g4 = all(not d['END'] and d['HOT'][4] < .01 and d['S5'][4] < .01 for d in w)
        print(f'[{f}] K4 two patches that never turn round: greatest s, q under 3 times the mean ' + ', '.join(f'{d["HOT"][4]:.4f}, {d["S5"][4]:.4f}' for d in w))
        print(f'[{f}] share 5.41: K2 {"PASS" if all(good[2]) else "FAIL"}, K3 {"PASS" if all(good[3]) else "FAIL"}, K4 {"PASS" if g4 else "FAIL"}, K5 {"PASS" if all(good[5]) else "FAIL"}', flush=True)
def grid(n, v):
    mk = {'n100': 100, 'n500': 500}.get(n, 200); v *= {'half': .5**.5, 'twice': 2**.5}.get(n, 1); pr = 0 if n.startswith('alone') else 1; LM = np.arange(9., 12.001, .25); FT = tuple(A0) if n in ('main', 'half', 'twice', 'early', 'late') or n.startswith('wide') else ('canonical',); SH = (5.41, 29.)
    old = dict(np.load(STORE / f'runs_{n}.npz')) if (STORE / f'runs_{n}.npz').exists() else {}; J = [(f, 10**float(x), s, {'early': 4., 'late': 1.}.get(n, zg(x)), mk, 280 if n == 'main' else 140, 0, v, pr) for f in FT for s in SH for x in LM if f'{f} {s:g} {x:.3f} 0' not in old]; out = dict(old, lm=LM); bad = []; far = {k[:-3]: (q[0, 5], q[q[:, 4] > .5, 0].max(initial=0)) for k, q in old.items() if k.endswith(' 02')}      # only what is missing is run
    for j, d in many(J).items():
        key = f'{j[0]} {j[2]:g} {math.log10(j[1]):.3f}'
        if .2 not in d['D'] or 0. not in d['D']: bad.append((key, d['END'])); continue
        for z, t in (('02', .2), ('0', 0.)): re, q = d['D'][t]; out[f'{key} {z}'] = np.column_stack([q[:, :5], np.full(len(q), re)])
        far[key] = d['E'][.2]
    STORE.mkdir(exist_ok=True); np.savez_compressed(STORE / f'runs_{n}.npz', **out); print(f'== {n}, v_k {v:.0f} km/s, price {pr}, {mk} times the mean: {len(J)} runs, {len(old) // 2} there already; no answer:', bad)
    for f in FT:
        for s in SH: print(f'  {f}, cold {s:g}: law on out to (inner/outer edge) at z = 0.2, kpc, log mass ' + ', '.join(f'{x:.2f}: {far[k][0]:.0f}/{far[k][1]:.0f}' for x in LM if (k := f'{f} {s:g} {x:.3f}') in far), flush=True)
def steps():
    """the 1e10 patch at 600 to 1,200 km/s again, with the finer steps go() now takes"""
    for j, d in many([(f, 1e10, 5.41, 2., 200, 140, 0, v, 1) for f in A0 for v in (600, 900, 1200)]).items(): m = d['MEAN']; print(f'[{j[0]}] 1e10 Msun, cold 5.41, v_k {j[7]}: ' + (f'ENDS {d["END"]}' if d['END'] else f'pull at 30, 100 kpc {m[0]:.2f} +- {m[1]:.2f}, {m[2]:.2f} +- {m[3]:.2f}; turn-round {100 * late(d, *j[1:4]):+.0f} per cent'), flush=True)
def floor():
    """the least strength of the law, 1e-6 against 1e-3 of a0, where both runs finish"""
    for M, s, z in SUM:
        a, b = ([[float(x) for x in l.split()[1:]] for l in subprocess.run([str(T / 'kick'), repr(A0['canonical']), repr(M), str(s), '10', '.1', 'two', str(z), '120', '500', '140', '.004', '.3', '150', 'both', '200', '0', '150', '1', w], capture_output=True, text=True).stdout.split('\n') if l.startswith(('MEAN', 'E '))] for w in ('1e-6', '1e-3')); print(f'{M:.0e} Msun, cold {s:g}: pull at 30, 100, 300 kpc {[a[-1][i] for i in (0, 2, 4)]} against {[b[-1][i] for i in (0, 2, 4)]}; zone at z = 0 {a[-2][1:]} against {b[-2][1:]}', flush=True)
def heavy(v):
    LM = np.arange(11., 14.6, .5); J = [('canonical', 10**float(x), s, float(np.interp(x, [11, 12, 13, 14.5], [2, 1.5, 1., .5])), 200, 140, 0, v, 1) for s in (5.41, 29.) for x in LM]; R = many(J)
    for j in J:
        d = R[j]; print(f'  1e{math.log10(j[1]):.1f} Msun of ordinary matter, cold {j[2]:g}: ' + (f'ENDS at {d["END"][0]:.2f}: {d["END"][1]}' if d['END'] else 'law on out to, z = 2, 1, .5, .2, 0: ' + ', '.join(f'{d["E"][x][0]:.0f}/{d["E"][x][1]:.0f}' for x in (2., 1., .5, .2, 0.)) + f'; pull over the law\'s at 100, 300 kpc {d["MEAN"][2]:.2f}, {d["MEAN"][4]:.2f}'), flush=True)
if __name__ == '__main__':
    {'scan': lambda: scan(sys.argv[2]), 'lines': lambda: lines(float(sys.argv[2])), 'grid': lambda: grid(sys.argv[2], float(sys.argv[3])), 'heavy': lambda: heavy(float(sys.argv[2])), 'steps': steps, 'floor': floor}[sys.argv[1]]()
