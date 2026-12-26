# Claim B. usage: blind_b.py main | fair
import sys
import glob
import numpy as np
sys.path.insert(0, 'closure_2026_12_26/CIR1_do_companions_circle/BLIND')
from blind_lib import *
S = np.load(X + 'sup2/sdss.npz')
SU = vec(S['ra'], S['dec'])
G = np.load(O + 'bgs_blind.npz')
BIN = [(0, 40), (40, 90), (60, 120), (90, 180.01), (140, 180.01)]


def specobj():
    q = []
    for f in sorted(glob.glob(X + 'lam1_sdss_specobj_2026_11_03/*.csv')):
        h = [l for l in open(f) if not l.startswith('#')]
        if len(h) > 1:
            c = h[0].strip().split(',')
            ii = [c.index(k) for k in ('ra', 'dec', 'z')]
            q += [[float(l.split(',')[i]) for i in ii] for l in h[1:] if l.count(',') >= 3]
    return np.array(q)


def listB(ownflags=(0, -1)):
    ok = np.isin(G['fl'], ownflags) & (G['m'] > 9.9) & (G['m'] < 13) & (G['z'] > .005) & (G['z'] < .16)
    U, Z, M = vec(G['ra'][ok], G['dec'][ok]), G['z'][ok], G['m'][ok]
    q = specobj()
    t = cKDTree(np.r_[SU, vec(q[:, 0], q[:, 1])])
    QZ = np.r_[S['z'], q[:, 2]]
    d, i = t.query(U, k=8, distance_upper_bound=8 / 206265.)
    g = np.isfinite(d)
    had = (g & (np.abs(QZ[np.where(g, i, 0)] - Z[:, None]) * C / (1 + Z[:, None]) < 500)).any(1) | (G['fl'][ok] == -1)
    return U, Z, M, had


def run(U, Z, M, had, zlo=.01, zhi=.15, mlo=11., mhi=11.5, mc=10.08, r1=1000., v1=1000., gap=.4, rmin=100., rmax=1000., vmax=1000., vmin=35.4, allp=False):
    c = np.flatnonzero((M >= mlo) & (M <= mhi) & (Z >= zlo) & (Z <= zhi))
    h, n, R, dv, pa = neigh(U[c], Z[c], U, Z, max(r1, 1000.), max(v1, 1000.))
    bad = np.zeros(len(c), bool)
    bad[h[(M[n] > M[c[h]]) & (R < r1) & (np.abs(dv) < v1)]] = True
    bad[h[(M[n] > M[c[h]] - gap) & (R < 500) & (np.abs(dv) < 1000)]] = True
    ok = ~bad[h] & (M[n] > mc) & (R >= rmin) & (R <= rmax) & (np.abs(dv) > vmin) & (np.abs(dv) < vmax)
    h, n, R, dv, pa = [a[ok] for a in (h, n, R, dv, pa)]
    o = np.lexsort((-M[n], h))
    h, n, R, dv, pa = [a[o] for a in (h, n, R, dv, pa)]
    if allp:
        i, j = pairs(h)
    else:
        f = np.r_[True, h[1:] != h[:-1]]
        i = np.flatnonzero(f[:-1] & (h[1:] == h[:-1]))
        j = i + 1
    hh = c[h[i]]
    return dict(h=hh, zh=Z[hh], ang=angle(pa[i], pa[j]), same=dv[i] * dv[j] > 0, dv1=dv[i], dv2=dv[j], n1=n[i], n2=n[j], R1=R[i], R2=R[j], pid=patch(U[hh]),
                new=(Z[hh] > .065) | ~(had[hh] & had[n[i]] & had[n[j]]), allhad=had[hh] & had[n[i]] & had[n[j]], hosts=int((~bad).sum()))


def show(d, name, sets, full=True):
    print('##', name, '| hosts lone', d['hosts'], 'systems', len(d['h']))
    for w, s in sets:
        print(' %s within 90: the same way %.4f +- %.4f  n %d of %d' % ((w,) + share(d['same'], d['h'], d['pid'], s & (d['ang'] <= 90)) + (s.sum(),)))
        if full:
            print('    ', ' '.join('%d-%d: %.4f +- %.4f (%d);' % ((a, b) + share(d['same'], d['h'], d['pid'], s & (d['ang'] >= a) & (d['ang'] < b))) for a, b in BIN))


if __name__ == '__main__':
    U, Z, M, had = listB()
    print('list B above 9.9:', len(U), 'SDSS had', had.sum())
    if sys.argv[1] == 'main':
        d = run(U, Z, M, had)
        show(d, 'main', [('NEW', d['new']), ('OLD', ~d['new']), ('new, z<=.065', d['new'] & (d['zh'] <= .065)), ('new, not in SDSS, any z', ~d['allhad']), ('z>.065 all three in SDSS', d['allhad'] & (d['zh'] > .065))])
        np.savez(O + 'pairsB_blind.npz', **{k: v for k, v in d.items() if k != 'hosts'})
        r = np.random.default_rng(3)
        w = d['new'] & (d['ang'] <= 90)
        P = []
        for k in range(300):
            s = r.random(len(U)) < .5
            P.append((s[d['n1']] == s[d['n2']])[w].mean())
        print('signs by lot, 300 goes: %.4f spread %.4f' % (np.mean(P), np.std(P)))
        k = S['lm'] > 9.9
        one = np.ones(k.sum(), bool)
        for nm, kw in (('SDSS alone .02-.065', {}), ('SDSS alone, .02-.065, companions 10.3 up', dict(mc=10.3)), ('SDSS alone, all companions', dict(allp=True)), ('SDSS alone, gap 0', dict(gap=0.))):
            d = run(SU[k], S['z'][k], S['lm'][k], one, zlo=.02, zhi=.065, **kw)
            show(d, nm, [('ALL', np.ones(len(d['h']), bool))])
    else:
        V = [('masses 0.1 lower (cuts up)', dict(mlo=11.1, mhi=11.6, mc=10.18)), ('masses 0.1 higher (cuts down)', dict(mlo=10.9, mhi=11.4, mc=9.98)),
             ('lonely 2 Mpc 2000 km/s', dict(r1=2000., v1=2000.)), ('gap 0.2', dict(gap=.2)), ('gap 0.6', dict(gap=.6)), ('100-500 kpc', dict(rmax=500.)), ('300-1000 kpc', dict(rmin=300.)),
             ('speeds to 500', dict(vmax=500.)), ('speeds 100 up', dict(vmin=100.)), ('all companions', dict(allp=True)), ('z to .1', dict(zhi=.1)), ('z .1 up', dict(zlo=.1))]
        for nm, k in V:
            d = run(U, Z, M, had, **k)
            show(d, nm, [('NEW', d['new'])], False)
        U, Z, M, had = listB((0,))
        d = run(U, Z, M, had)
        show(d, 'DESI redshifts only', [('NEW', d['new'])], False)
        # heavier galaxies without a redshift of their own: use every catalogue row for loneliness only
        d = run(*listB())
        U, Z, M, had = listB()
        g = (G['m'] > 10.6) & (G['z'] < .17) & ~np.isin(G['fl'], (0, -1))
        h, n, R, dv, pa = neigh(U[d['h']], Z[d['h']], vec(G['ra'][g], G['dec'][g]), G['z'][g], 1000., 1000.)
        bad = np.zeros(len(d['h']), bool)
        bad[h[G['m'][g][n] > M[d['h'][h]]]] = True
        show(d, 'no heavier galaxy even with a guessed redshift', [('NEW', d['new'] & ~bad)], False)
