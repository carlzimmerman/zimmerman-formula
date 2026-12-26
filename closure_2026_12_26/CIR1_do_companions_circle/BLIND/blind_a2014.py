# The 2014 pairs on SDSS redshifts alone (DESI's redshift swapped for SDSS's), any sky
import sys
sys.argv = ['x', 'none']
exec(open('closure_2026_12_26/CIR1_do_companions_circle/BLIND/blind_a.py').read().split("if __name__")[0])
from blind_b import specobj
q = specobj()
SU = vec(S['ra'], S['dec'])
QU, QZ = np.r_[vec(q[:, 0], q[:, 1]), SU], np.r_[q[:, 2], S['z']]
d, i = cKDTree(QU).query(u, k=8, distance_upper_bound=8 / 206265.)
ok = np.isfinite(d) & (np.abs(QZ[np.where(np.isfinite(d), i, 0)] - z[:, None]) * C < 500 * (1 + z[:, None]))
f = ok.argmax(1)
zs = np.where(ok.any(1), QZ[np.where(np.isfinite(d), i, 0)[np.arange(len(u)), f]], z)
print('SDSS had', sd.sum(), 'swapped', (ok.any(1)).sum(), 'median |dz| km/s', np.median(np.abs(zs - z)[ok.any(1)]) * C)
z = zs
T = np.genfromtxt(O + '../ibata2014_table1.csv', delimiter=',', names=True)
hv, a, b = vec(T['RA_h'], T['Dec_h']), vec(T['RA_S1'], T['Dec_S1']), vec(T['RA_S2'], T['Dec_S2'])
near = lambda x, y: np.linalg.norm(x - y, axis=1) * 206265 < 5
for nm, kw in (('nothing dropped', dict(noell=True)), ('pieces dropped', {})):
    D = run(L['m_all'], use=sd, anysky=True, **kw)
    s = D['A'] & (D['ang'] <= 8)
    k = np.flatnonzero(s)
    uh, u1, u2 = [D['U'][D[x][k]] for x in ('h', 'n1', 'n2')]
    got, ag, mine = [], [], np.zeros(len(k), bool)
    for x in range(22):
        g = near(uh, hv[x]) & ((near(u1, a[x]) & near(u2, b[x])) | (near(u1, b[x]) & near(u2, a[x])))
        mine |= g
        if g.any():
            got.append(x + 1)
            ag.append(bool(D['ag'][k][g][0]))
    print(nm, 'share %.4f +- %.4f n %d' % share(D['ag'], D['h'], D['pid'], s), 'against', D['ag'][k].sum(), '| of 22 found', len(got), 'against', sum(ag), 'missing', [x for x in range(1, 23) if x not in got])
    e = ~mine
    print('  pairs not in the 2014 table:', e.sum(), 'against', D['ag'][k][e].sum())
    if 'noth' in nm:
        for x in k[e]:
            print('   z %.4f mh %.2f m1 %.2f m2 %.2f ang %.1f R %.0f %.0f dv %.0f %.0f src' % (D['zh'][x], D['mh'][x], D['M'][D['n1'][x]], D['M'][D['n2'][x]], D['ang'][x], D['R1'][x], D['R2'][x], D['dv1'][x], D['dv2'][x]), 'radec %.3f %.3f' % tuple(v[0] for v in radec(D['U'][D['h'][x:x + 1]])))
