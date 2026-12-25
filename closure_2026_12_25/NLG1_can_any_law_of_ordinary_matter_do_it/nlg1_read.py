"""The reading of NLG1: real speeds, both classes, full room (the words) and half room (beside it)."""
import csv, json, os, warnings; warnings.filterwarnings('ignore')
import numpy as np
from concurrent.futures import ProcessPoolExecutor
import nlg1_lib as L
FULL = L.ROOM; HALF = tuple(x/2 for x in FULL); WIDE = (np.log10(3), FULL[1], FULL[2])
C, miss = L.clusters(); D = L.dwarfs()
def run(a):
    B, cls, room, n, seed, kM = a
    M, r, R, dw = L.arrays(B); e = L.errs(B); y = np.log([b['s'] for b in B]); M = M+np.log(kM)*dw
    t, al, s, p, m = L.chance(y, e, L.bound(M, r, R, cls, room), dw, n, seed, stop=60 if n > 1000 else None)
    return t, al, p, ((s-y)/e)**2, s, float(np.percentile(m, 99.9)) if len(m) > 900 else None
def corrected():
    f = os.path.join(L.ROOT, 'campaign_fresh_gravity/CFG257_ufd_kinematics_scoping/arroyo_polonio2026_tableA1.csv')
    return list(csv.DictReader(open(f, encoding='utf-8')))
if __name__ == '__main__':
    B = C+D; out = {}
    print('clusters %d, dwarfs %d' % (len(C), len(D)))
    with ProcessPoolExecutor(4) as ex:
        for cls in (1, 2):
            for rn, room in (('full', FULL), ('half', HALF)):
                t, al, p, c, s, q = run((B, cls, room, 1000, 11, 1.))
                rows = {'main': (t, p)}
                iC = c[:len(C)]; iD = c[len(C):]; top = np.argsort(-iD)[:3]
                print('\n== class %d, %s room: T %.1f (all %.1f; made-up sets 99.9 per cent below %s), chance %.4f' % (cls, rn, t, al, q, p))
                print('   dearest dwarfs:', ', '.join('%s %.1f' % (D[k]['name'], iD[k]) for k in np.argsort(-iD)[:8]))
                print('   dearest clusters:', ', '.join('%s %.1f' % (C[k]['name'], iC[k]) for k in np.argsort(-iC)[:8]))
                bright = [d for d in D if d['MV'] < -7]
                sets = {'three dearest dwarfs out': C+[d for k, d in enumerate(D) if k not in top], 'bright dwarfs only (%d)' % len(bright): C+bright,
                        'clusters beyond 30 kpc only (%d)' % sum(b['R'] > 30 for b in C): [b for b in C if b['R'] > 30]+D}
                jobs = [(v, cls, room, 1000, 12, 1.) for v in sets.values()]+[(B, cls, WIDE if rn == 'full' else (WIDE[0]/2, HALF[1], HALF[2]), 1000, 13, 1.)]
                for nm, x in zip(list(sets)+['mass room a factor 3' if rn == 'full' else 'mass room a factor 1.7'], ex.map(run, jobs)): rows[nm] = (x[0], x[2])
                loo = list(ex.map(run, [(B[:k]+B[k+1:], cls, room, 300, 14, 1.) for k in range(len(B)) if c[k] > 1e-6]))
                nl = [B[k]['name'] for k in range(len(B)) if c[k] > 1e-6]
                if loo:
                    w = max(range(len(loo)), key=lambda k: (loo[k][2], -loo[k][0])); rows['worst single body out (%s)' % nl[w]] = (loo[w][0], loo[w][2])
                for k, v in rows.items(): print('   %-46s T %6.1f  chance %.4f' % (k, v[0], v[1]))
                ks = [1.5, 2, 3, 5, 8, 12, 20, 30, 50, 80, 150, 300]
                ps = [x[2] for x in ex.map(run, [(B, cls, room, 300, 15, k) for k in ks])]
                print('   dwarfs\' ordinary mass raised by:', '  '.join('%g: %.3f' % z for z in zip(ks, ps)))
                out['%d_%s' % (cls, rn)] = dict(rows={k: [float(v[0]), float(v[1])] for k, v in rows.items()}, raise_mass=dict(zip(map(str, ks), map(float, ps))))
        # no room at all, for the raise in mass
        ks = [1, 3, 5, 8, 12, 20, 30, 50, 80, 150, 300]
        for cls in (1, 2):
            print('class %d, no room: ' % cls, '  '.join('%g: %.3f' % (k, x[2]) for k, x in zip(ks, ex.map(run, [(B, cls, (0, 0, 0), 300, 16, k) for k in ks]))))
        # faint dwarfs corrected for doubles
        tab = corrected(); print('\ncorrected table columns:', list(tab[0])); nn = 0; D2 = []
        rom = {'I': '1', 'II': '2', 'III': '3', 'IV': '4', 'V': '5'}
        def key(t): p = t.split(); return '_'.join([q.lower() for q in p[:-1]]+[rom.get(p[-1], p[-1])]) if p else None
        nc = 'lvd_name'; val = {key(x[nc]): x for x in tab if x[nc]}
        print('names in the corrected table:', [x[nc] for x in tab])
        for d in D:
            x = val.get(d['name'])
            if x and x['sig_f07']:
                v = float(x['sig_f07']); lo = float(x['sig_f07_lo1']); up = float(x['sig_f07_up1']); nn += 1
                D2.append(dict(d, s=v, lo=min(lo, 0.98*v), up=up))
            else: D2.append(d)
        for cls in (1, 2):
            x = run((C+D2, cls, FULL, 1000, 17, 1.)); print('class %d, full room, %d faint dwarfs corrected for doubles (seven in ten stars double): T %.1f chance %.4f' % (cls, nn, x[0], x[2]))
    # dearest pairs with the full room, and flying apart
    M, r, R, dw = L.arrays(B); e = L.errs(B); y = np.log([b['s'] for b in B]); b1 = L.bound(M, r, R, 1)
    d = (y[:, None]-y[None]-b1)/np.hypot(e[:, None], e[None]); d[~dw] = -9; d[:, dw] = -9
    print('\nten dearest pairs, class 1, full room (dwarf, cluster, errors past the room)')
    for f in np.argsort(-d.ravel())[:10]:
        i, j = divmod(f, len(B)); p, q = B[i], B[j]
        print('  %-18s M %.1e r %4.0f R %4.0f S %5.2f (-%.2f) | %-16s M %.1e r %4.1f R %4.0f S %5.2f (+%.2f) | %.1f' % (p['name'], p['M'], p['r'], p['R'], p['s'], p['lo'], q['name'], q['M'], q['r'], q['R'], q['s'], q['up'], d[i, j]))
    s = L.best(y, e, b1)[0]; f = np.exp(y-s)
    print('\ndwarfs faster than the best class 1 law by over 1.4 times: %d of %d; their r / S, million years:' % ((f[dw] > 1.4).sum(), dw.sum()), ', '.join('%s x%.1f %.0f' % (B[k]['name'], f[k], np.exp(r[k])/B[k]['s']*0.978) for k in np.nonzero(dw & (f > 1.4))[0]))
    json.dump(out, open('nlg1_read.json', 'w'), indent=1)
