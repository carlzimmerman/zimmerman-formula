"""AFTER the reading, no word: the clock in the pull MOND itself gives the Milky Way (flat far out), and NLG1's rows with the generous cluster spreads."""
import numpy as np, warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
import nlg2_lib as N; from nlg2_controls2 import by_draw
L = N.L; ov, op = N.vc2, N.phi
def install():
    def edge(v): return 20*(230/v)**(1/.3)
    def vc2(R, p):
        if not p.startswith('m'): return ov(R, p)
        v = float(p[1:]); return np.maximum(ov(R, 'steep'), v*v)
    def phi(R, p):
        if not p.startswith('m'): return op(R, p)
        v = float(p[1:]); b = edge(v); return np.where(R < b, op(np.minimum(R, b), 'steep'), op(np.array(b), 'steep')+v*v*np.log(np.maximum(R, b)/b))
    N.vc2, N.phi = vc2, phi
    for v in ('165', '180', '195'): N.PULLS['m'+v] = (230., .3)
install(); C = N.clusters(); D = L.dwarfs(); nc = len(C)
def dd(a):
    B, ex = a; M, r, R, dw = L.arrays(B); return by_draw(np.log([b['s'] for b in B]), L.errs(B), M, r, R, nc, ex)
def rd(a): return N.read(a[0], room=a[1], n=a[2])[:2]
if __name__ == '__main__':
    with ProcessPoolExecutor(5) as ex:
        for p in ('m165', 'm180', 'm195'):
            z = N.clock(D, p); Dq = [dict(d, R=max(d['R'], float(z['apo'][k]))) for k, d in enumerate(D)]; sh, T = dd((C+Dq, z['draws']))
            o = z['excused'] >= .05; q = rd((C+[Dq[k] for k in range(len(D)) if not o[k]], L.ROOM, 1000)); i = [d['name'] for d in D]; g = lambda n: z['excused'][i.index(n)]
            print('flat %s km/s far out: excused in a draw %.1f; share of draws that do not refuse %.4f, T least %.1f middle %.1f | by the page %d dwarfs left, T %.1f chance %.4f | excused: Eridanus IV %.3f, Ursa Major I %.3f, Willman 1 %.3f | drift %.0e' % (p[1:], z['excused'].sum(), sh, T.min(), np.median(T), (~o).sum(), *q, g('eridanus_4'), g('ursa_major_1'), g('willman_1'), z['drift']))
        br = [d for d in D if d['MV'] < -7]; W = (np.log10(3), .1, .05); c = N.read(C+D, n=1)[2]; top = np.argsort(-c[nc:])[:3]
        S = {'all': (C+D, L.ROOM, 1000), 'bright dwarfs only': (C+br, L.ROOM, 1000), 'three dearest out': (C+[d for k, d in enumerate(D) if k not in top], L.ROOM, 1000), 'mass room 3': (C+D, W, 1000)}
        for b in ('Pal 14', 'Pal 4', 'NGC 2419'): S[b+' out'] = ([x for x in C if x['name'] != b]+D, L.ROOM, 1000)
        for n in (30, 50, 100): S['clusters with %d stars or more (%d)' % (n, sum(x['n'] >= n for x in C))] = ([x for x in C if x['n'] >= n]+D, L.ROOM, 1000)
        for k in (10, 20, 30, 50, 80): S['dwarf mass times %d' % k] = (C+[dict(d, M=d['M']*k) for d in D], L.ROOM, 300)
        S['Eridanus IV alone'] = (C+[d for d in D if d['name'] == 'eridanus_4'], L.ROOM, 1000)
        print('\nNLG1 class 1, full room, clusters at the largest of three spreads (distances as today):')
        for n, x in zip(S, ex.map(rd, S.values())): print('   %-44s T %6.1f chance %.4f' % (n, *x))
    for n in ('Pal 14', 'Pal 4', 'NGC 2419', 'Pyxis'): x = [q for q in C if q['name'] == n][0]; print(n, 'spreads: star-weighted %.2f, light-weighted %.2f, centre %.2f; stars %d' % (x['star'], x['light'], x['mid'], x['n']))
