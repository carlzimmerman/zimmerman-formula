"""Collects what the paper's tables rest on, from the stored runs (not in git), into gfl2n_readings.json: cold mass inside eleven radii at each of the 21 readings of the last 1 Gyr. No verdict is made here."""
import json, os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.join(H, '..', '..', '_external_data'); B = os.path.join(H, '..', '..', 'closure_2026_12_24', 'GFL2B_blind_galaxy_from_lumps')
J1 = json.load(open(E + '/gfl2/runs/canonical_s23_main.json')); g1 = np.array(J1['r']); V = {}; RS = {}      # each program's own radii: their edges differ by 0.02 kpc, from their units
def eleven(r): return [10., 15., 20., 30., 40., 50., 60.] + [float(x) for x in r if 70 < x < 78 or 140 < x < 154 or 155.1 < x < 156]
def put(key, r, t, M, broken=None):
    R = RS.setdefault(key.split()[0], eleven(r)); assert len(R) == 11
    i = [int(np.argmin(abs(np.asarray(r) - x))) for x in R]; assert max(abs(np.asarray(r)[i] - R)) < 1e-3 and len(t) == 21 and abs(t[-1] - 13.783) < 1e-3 and abs(t[-1] - t[0] - 1) < 1e-6, key
    V[key] = dict(first=round(float(t[0]), 4), last=round(float(t[-1]), 4), cold=[[float('%.6g' % y) for y in x] for x in np.asarray(M)[:, i]], **({} if broken is None else dict(broken=int(broken))))
for s in (23, 30, 31):                                                           # first program: masses in suns
    for f, row in [(f, w) for f in ('canonical', 'alt') for w in (('main', 'draw', 'half', 'standin', 'soft3') if s == 23 else ('main',))] + [('canonical', 'nopush'), ('canonical', 'nopush_half')]:
        o = json.load(open(E + '/gfl2/runs/%s_s%d_%s.json' % (f, s, row))); L = o['last'][-21:]; put('first %d %s %s' % (s, 'control' if 'nopush' in row else f, row.replace('nopush_', '').replace('nopush', 'main')), o['r'], [z['t'] for z in L], [z['c'] for z in L])
import sys; sys.dont_write_bytecode = True; sys.path.insert(0, B); from run import RAD
def second(key, p): o = np.load(p); put(key, RAD, o['t'][-21:], o['M'][-21:, :2].sum(1) * 1e12, len(o['brk']))      # stored in 1e12 suns, light and heavy cold points
for s in (1008, 1017, 1022):
    for f in ('canonical', 'alt', 'none'):
        for w in ('main', 'half') if f == 'none' else ('main', 'draw', 'half', 'standin', 'soft3') if s == 1008 else ('main',):
            second('second %d %s %s' % (s, 'control' if f == 'none' else f, w), '%s/gfl2b/%d_%s_%s_%d.npz' % (E, s, w.replace('draw', 'main'), f, 2 if w == 'draw' else 1))
G = {}
for f in ('canonical', 'alt'):
    for k, p in (('A', 'A/1008_soft3_%s_1'), ('D', 'D/1008_main_%s_1'), ('C1', 'C1/0_soft3_%s_1'), ('C2', 'C2/0_soft3_%s_1')): second('second %s %s' % (k, f), E + '/gfl2c/' + p % f + '.npz')
    o = np.load(E + '/gfl2c/B/1008_soft3_%s_2.npz' % f); V['second B ' + f] = dict(broken_by_3=int((o['brk'][:, 0] <= 3).sum())); z = json.load(open(E + '/gwp14/gal/%s_1e+11_7_main.json' % f)); G[f] = [round(float(x), 6) for x in np.interp(np.log(RS['second']), np.log(z['rr']), z['d'])]
json.dump(dict(what='cold mass in suns inside r_kpc, a row a reading, 21 readings of the last 1 Gyr; broken: points of charge set free by today', r_kpc={k: [round(x, 5) for x in v] for k, v in RS.items()}, gwp14_d=G, runs=V), open(H + '/gfl2n_readings.json', 'w'), indent=None, separators=(',', ':')); print(len(V), 'runs,', os.path.getsize(H + '/gfl2n_readings.json'), 'bytes')
