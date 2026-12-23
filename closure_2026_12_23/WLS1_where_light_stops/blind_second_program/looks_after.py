"""Looks AFTER the reading; no word or number of reading.out is changed by them. Canonical."""
from analysis import *
np.set_printoptions(precision=2, suppress=True, linewidth=170)
D = Data()
new = grp == 0
a0 = A0['canonical']
u = light(lm+.35, a0)
m = at(forecast(a0), lm)
HAL = at(bylabel(disc_halo_light()), lm)
b = fitb(D, new)
ALL = slice(0, 5)
def show(nm, sel, comps=ALL, bb=b, sig='T'):
    r = Row(D, sel, u, sig=sig)
    M = r.den(m)
    N = r.N-(bb[:, None, None]*r.A if sig == 'T' else 0)
    a, f = ratio(N, M, comps, NEAR), ratio(N, M, comps, FAR)
    y = np.stack([ratio(N, M, comps, slice(j, j+1)) for j in range(NR)], 1)
    print('%-40s near %5.2f +- %.2f far %5.2f +- %.2f | rings' % (nm, a[0], jk(a), f[0], jk(f)), y[0], '+-', np.sqrt(np.diag(jk(y))), flush=True)
    return a, f, y
P = (('KiDS', slice(0, 1)), ('DEC near', slice(1, 3)), ('DEC far', slice(3, 5)))
for nm, s in (('new z<.2', new & (z < .2)), ('new z .2-.25', new & (z >= .2) & (z < .25)), ('new z>.25', new & (z >= .25))):
    show(nm, s); show(nm+' CROSS', s, sig='X')
    for p, c in P: show('   '+p, s, c)
for g in range(6): show('new class %d' % g, new & (d['cls'] == g))
a = d['around'][:, 7:].mean(1)
q = np.percentile(a[new], [20, 80])
print('light from around in the far rings, limits of the lowest and highest fifth', q)
for nm, s in (('lowest fifth of around, b off', a < q[0]), ('middle', (a >= q[0]) & (a <= q[1])), ('highest fifth', a > q[1])): show(nm, new & s)
A, F, Y = show('new, all', new)
x = F-A
print('far - near with one patch left out: least %.3f most %.3f, all %.3f' % (x[1:].min(), x[1:].max(), x[0]))
F1, F2 = show('z<.2', new & (z < .2))[1], show('z>=.2', new & (z >= .2))[1]
print('far below less far above z 0.2: %.2f +- %.2f' % ((F1-F2)[0], jk(F1-F2)))
print('end of the extra mass from rings 45 kpc outwards only, height free: end:height/chi2 of 8 rings')
r = Row(D, new, u)
M = r.den(m)
for nm, sel in (('new', new), ('old', grp == 1)):
    r = Row(D, sel, u); M = r.den(m); N = r.N-b[:, None, None]*r.A
    y = np.stack([ratio(N, M, ALL, slice(j, j+1)) for j in range(2, NR)], 1)
    Ci = np.linalg.inv(jk(y))*(NP-10)/(NP-1)
    def fit(X):
        Z = r.den(X)
        t = np.array([ratio(Z, M, ALL, slice(j, j+1))[0] for j in range(2, NR)])
        k = (t@Ci@y[0])/(t@Ci@t)
        return k, (y[0]-k*t)@Ci@(y[0]-k*t)
    print(nm, ' '.join('%d:%.2f/%.1f' % ((rc,)+fit(at(forecast(a0, float(rc)), lm))) for rc in (50, 70, 100, 125, 150, 175, 200, 250, 300, 350, 400, 500, 700, 1000)), 'spin halo %.2f/%.1f' % fit(HAL), 'simulated %.2f/%.1f' % fit(sim_light(lm)))
