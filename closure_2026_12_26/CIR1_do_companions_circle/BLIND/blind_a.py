# Claim A and the wide form. usage: blind_a.py main | ibata | fair 0 | fair 1
import sys
import numpy as np
sys.path.insert(0, 'closure_2026_12_26/CIR1_do_companions_circle/BLIND')
from blind_lib import *
L = np.load(O + 'listA_blind.npz')
u, z, sd, src = L['u'], L['z'], L['sdss'], L['src']
E = ellipses()
ins = inside(u, E)
print('atlas', len(E[1]), 'objects inside another ellipse', ins.sum())
S = np.load(X + 'sup2/sdss.npz')
G = np.load(O + 'bgs_blind.npz')
TS, TG, TE = cKDTree(vec(S['ra'], S['dec'])), cKDTree(vec(G['ra'], G['dec'])), cKDTree(E[0])
BINS = [(0, 15), (15, 30), (30, 60), (60, 120), (120, 150), (150, 180.01)]


def foot(uh):
    return (TS.query(uh)[0] < np.radians(.4)) | (TG.query(uh)[0] < np.radians(.25))


def ownell(uh):
    """atlas entry of the host itself: the widest within 8 arcsec, or -1"""
    d, i = TE.query(uh, k=4, distance_upper_bound=8 / 206265.)
    i = np.where(np.isfinite(d), i, -1)
    a = np.r_[E[3], 0][i]
    b = a.argmax(1)
    r = np.arange(len(uh))
    return np.where(a[r, b] > 0, i[r, b], -1)


def vm(R):
    return 300 * np.exp(-(R / 300)**.8)


def run(m, mlo=10., mhi=11.6, zmax=.08, ex=1.5, use=None, anysky=False, noell=False, rl=500., vl=1500., gap=.4):
    keep = np.ones(len(u), bool) if use is None else use
    U, Z, M, SD = u[keep], z[keep], m[keep], sd[keep]
    I = ins[keep] & (not noell)
    c = np.flatnonzero((M >= mlo) & (M <= mhi) & (Z >= .002) & (Z <= zmax) & ~I)
    if not anysky:
        c = c[foot(U[c])]
    h, n, R, dv, pa = neigh(U[c], Z[c], U, Z, rl, vl)
    big = np.zeros(len(c), bool)
    big[h[M[n] > M[c[h]]]] = True
    ok = (R >= 20) & (R <= 300) & (np.abs(dv) > 35.4) & (np.abs(dv) < 400) & ~big[h] & ~I[n] & ~(M[n] > M[c[h]] - gap)
    h, n, R, dv, pa = [a[ok] for a in (h, n, R, dv, pa)]
    if ex > 0 and not noell:
        e = ownell(U[c])[h]
        g = np.where(e >= 0, erad(E[0][e], E[1][e], E[2][e], E[3][e], U[n]), 9e9) >= ex
        h, n, R, dv, pa = [a[g] for a in (h, n, R, dv, pa)]
    o = np.argsort(h, kind='stable')
    h, n, R, dv, pa = [a[o] for a in (h, n, R, dv, pa)]
    i, j = pairs(h)
    hh = c[h[i]]
    d = dict(h=hh, zh=Z[hh], mh=M[hh], ang=angle(pa[i], pa[j]), ag=dv[i] * dv[j] < 0,
             new=~(SD[hh] & SD[n[i]] & SD[n[j]]), dv1=dv[i], dv2=dv[j], R1=R[i], R2=R[j], n1=n[i], n2=n[j],
             pid=patch(U[hh]), U=U, Z=Z, lone=int((~big).sum()), M=M)
    d['A'] = ((d['zh'] <= .05) & (np.maximum(d['R1'], d['R2']) <= 150) & (np.abs(d['dv1']) < vm(d['R1']))
              & (np.abs(d['dv2']) < vm(d['R2'])))
    return d


def show(d, name, extra=True):
    print('##', name, '| lone hosts', d['lone'], 'pairs wide', len(d['h']), 'claim A set', d['A'].sum())
    for w, s in (('NEW', d['new']), ('OLD', ~d['new'])):
        a = share(d['ag'], d['h'], d['pid'], s & d['A'] & (d['ang'] <= 8))
        D = dee(d['ag'], d['ang'], d['h'], d['pid'], s)
        print(' %s A within 8: against %.4f +- %.4f  n %d | wide D %+.4f +- %.4f  n %d, %d' % ((w,) + a + D))
        if extra:
            for t, q in (('wide', s), ('A set', s & d['A'])):
                print('    ' + t, ' '.join('%d-%d: %.4f +- %.4f (%d);' % ((a, b) + share(d['ag'], d['h'], d['pid'], q & (d['ang'] >= a) & (d['ang'] < b))) for a, b in BINS))


if __name__ == '__main__':
    mode = sys.argv[1]
    m, mr = L['m_all'], L['m_real']
    if mode == 'main':
        d = run(m)
        show(d, 'main, all masses')
        r = np.random.default_rng(7)
        P, Q = [], []
        w = d['new']
        a8, a15, b = w & d['A'] & (d['ang'] <= 8), w & (d['ang'] <= 15), w & (d['ang'] >= 60) & (d['ang'] < 120)
        for k in range(300):
            s = r.random(len(d['Z'])) < .5
            ag = s[d['n1']] != s[d['n2']]
            P.append(ag[a8].mean())
            Q.append(ag[a15].mean() - ag[b].mean())
        print('signs by lot, 300 goes: A %.4f spread %.4f ; D %+.5f spread %.4f' % (np.mean(P), np.std(P), np.mean(Q), np.std(Q)))
        np.savez(O + 'pairsA_blind.npz', uh=d['U'][d['h']], u1=d['U'][d['n1']], u2=d['U'][d['n2']], **{k: v for k, v in d.items() if k not in ('U', 'Z', 'M', 'lone')})
        show(run(mr), 'only masses from the two lists; the rest without a mass')
    if mode == 'ibata':
        T = np.genfromtxt('closure_2026_12_26/CIR1_do_companions_circle/ibata2014_table1.csv', delimiter=',', names=True)
        hv, a, b = vec(T['RA_h'], T['Dec_h']), vec(T['RA_S1'], T['Dec_S1']), vec(T['RA_S2'], T['Dec_S2'])

        def near(x, y):
            return np.linalg.norm(x - y, axis=1) * 206265 < 5
        for nm, mm in (('all masses', m), ('list masses', mr)):
            for ne in (True, False):
                d = run(mm, use=sd, noell=ne, anysky=True)
                s = d['A'] & (d['ang'] <= 8)
                k = np.flatnonzero(s)
                uh, u1, u2 = [d['U'][d[q][k]] for q in ('h', 'n1', 'n2')]
                got, ag = [], []
                for q in range(22):
                    g = near(uh, hv[q]) & ((near(u1, a[q]) & near(u2, b[q])) | (near(u1, b[q]) & near(u2, a[q])))
                    if g.any():
                        got.append(q + 1)
                        ag.append(bool(d['ag'][k][g][0]))
                p = share(d['ag'], d['h'], d['pid'], s)
                print('SDSS alone,', nm, 'nothing dropped' if ne else 'pieces dropped', ': against %.4f +- %.4f n %d' % p,
                      '(%d); of the 22 found %d, against %d; missing' % (d['ag'][s].sum(), len(got), sum(ag)), [q for q in range(1, 23) if q not in got])
        for q in range(22):
            i = [int(np.linalg.norm(u - v[q], axis=1).argmin()) for v in (hv, a, b)]
            print(q + 1, 'off arcsec', ['%.1f' % (np.linalg.norm(u[k] - v[q]) * 206265) for k, v in zip(i, (hv, a, b))], 'mass', ['%.2f' % m[k] for k in i],
                  'real', ['%.2f' % mr[k] for k in i], 'dv', ['%.0f' % (C * (z[k] - z[i[0]]) / (1 + z[i[0]])) for k in i[1:]], 'paper', T['v_S1'][q], T['v_S2'][q], 'sdss', sd[i], 'inside', ins[i])
    if mode == 'fair':
        V = [('pieces left in (no vote)', dict(noell=True)), ('host ellipse x1', dict(ex=1.)), ('host ellipse x2', dict(ex=2.)),
             ('host ellipse x3', dict(ex=3.)), ('any sky', dict(anysky=True)), ('lonelier 1 Mpc', dict(rl=1000.)),
             ('hosts 10.3 up', dict(mlo=10.3)), ('hosts to 11.0', dict(mhi=11.)), ('gap 0.8', dict(gap=.8))]
        for nm, k in V[int(sys.argv[2])::2]:
            show(run(m, **k), nm, False)
