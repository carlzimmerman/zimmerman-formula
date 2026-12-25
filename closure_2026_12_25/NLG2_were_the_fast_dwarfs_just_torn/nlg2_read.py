"""The reading of NLG2: the page's word, then the reading draw by draw of addendum 1."""
import numpy as np, warnings; warnings.filterwarnings('ignore')
import nlg2_lib as N; from nlg2_controls2 import by_draw
from concurrent.futures import ProcessPoolExecutor
L = N.L; C = N.clusters(); D = L.dwarfs(); nc = len(C)
def rd(a): return N.read(a[0], n=a[1])[:2]
def setR(D, c): return [dict(d, R=max(d['R'], float(c['apo'][k]))) for k, d in enumerate(D)]
def dd(a):
    B, ex = a; M, r, R, dw = L.arrays(B); return by_draw(np.log([b['s'] for b in B]), L.errs(B), M, r, R, nc, ex)
if __name__ == '__main__':
    print('clusters: spread taken from star weight %d, light weight %d, table centre %d' % tuple(np.bincount([c['which'] for c in C], minlength=3)))
    cl = {p: N.clock(D, p) for p in N.PULLS}; m = cl['main']; lmc = np.array([d['name'] in N.LMC for d in D])
    with ProcessPoolExecutor(5) as ex:
        t, p, c, s = N.read(C+setR(D, m)); fast = np.exp(np.log([d['s'] for d in D])-s[nc:]); print('all 43 dwarfs, generous clusters, farthest points as R: T %.1f chance %.4f' % (t, p)); dear = c[nc:]
        print('\n%-18s %5s %6s %6s %6s %7s %7s %6s %6s %6s' % ('dwarf', 'S', 'x law', 'now', 'near', 'far', 'since', 'window', 'exc.', 'random'))
        for k in np.argsort(-fast): print('%-18s %5.1f %6.2f %6.0f %6.0f %7.0f %7.0f %6.0f %6.2f %6.2f' % (D[k]['name'], D[k]['s'], fast[k], D[k]['R'], m['peri'][k], m['apo'][k], m['since'][k], m['window'][k], m['excused'][k], m['share'][k]))
        f = fast > 1.4; e5 = m['excused'] >= .05
        print('\nexcused by the page: %d of %d fast (over 1.4 times the law), %d of %d others; mean share of draws excused: fast %.2f, others %.2f; random moments fast %.2f, others %.2f' % ((e5 & f).sum(), f.sum(), (e5 & ~f).sum(), (~f).sum(), m['excused'][f].mean(), m['excused'][~f].mean(), m['share'][f].mean(), m['share'][~f].mean()))
        jobs = {}
        for q in N.PULLS:
            out = cl[q]['excused'] >= .05; Dq = setR(D, cl[q]); jobs['page, pull '+q+' (%d dwarfs left: %s)' % ((~out).sum(), ' '.join(D[k]['name'] for k in np.nonzero(~out)[0]))] = C+[Dq[k] for k in range(len(D)) if not out[k]]
        keep = [k for k in range(len(D)) if not e5[k]]; Dm = setR(D, m)
        jobs['page, companions of the Large Cloud out'] = C+[Dm[k] for k in keep if not lmc[k]]
        tk = sorted(keep, key=lambda k: -N.read(C+[Dm[j] for j in keep], n=1)[2][nc+keep.index(k)])[:3]; jobs['page, three dearest out (%s)' % ' '.join(D[k]['name'] for k in tk)] = C+[Dm[k] for k in keep if k not in tk]
        for nm, x in zip(jobs, ex.map(rd, [(v, 1000) for v in jobs.values()])): print('%s: T %.1f chance %.4f' % (nm, *x))
        B = C+[Dm[k] for k in keep]; cc = N.read(B, n=1)[2]; w = [k for k in range(len(B)) if cc[k] > 1e-6]; res = list(ex.map(rd, [(B[:k]+B[k+1:], 300) for k in w]))
        j = max(range(len(res)), key=lambda q: (res[q][1], -res[q][0])); print('page, worst single body out (%s): T %.1f chance %.4f' % (B[w[j]]['name'], *res[j]))
        print('\naddendum 1, draw by draw')
        lab = []; js = []
        for win in (5., 2., 0.85):
            for q in N.PULLS:
                z = N.clock([dict(d, r=d['r']*win/5) for d in D], q); Dq = setR(D, z)
                lab.append('window %g r/S, pull %s (excused %.1f)' % (win, q, z['excused'].sum())); js.append((C+Dq, z['draws']))
                if q == 'main': lab.append('window %g r/S, companions of the Large Cloud out' % win); js.append((C+Dq, z['draws'] | lmc[:, None]))
        for nm, (sh, T) in zip(lab, ex.map(dd, js)): print('%-56s share of draws that do not refuse %.4f; T least %.1f, middle %.1f, most %.1f' % (nm, sh, T.min(), np.median(T), T.max()))
        # doubles
        qs = [0, 1, 2, 2.5, 3, 3.5, 4, 5]; js = []
        for q in qs: js.append((C+[dict(d, s=(sv := max(d['s']**2-q*q, .09)**.5), lo=min(d['lo']*d['s']/sv, .98*sv), up=d['up']*d['s']/sv) for d in D], 300))
        print('\ndoubles: km/s taken out of every dwarf in quadrature, clusters keep theirs: ', '  '.join('%g: T %.0f chance %.3f' % (q, *x) for q, x in zip(qs, ex.map(rd, js))))
