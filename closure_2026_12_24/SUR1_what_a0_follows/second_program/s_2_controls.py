"""Checks of the depth, then controls on misses dealt out again. No real slope is made or printed."""
from s_1_tools import *
rng = np.random.default_rng(101); d, M, F = load(); g = np.stack(np.gradient(F.psi, CELL)); s = slice(30, 130)
for i in range(3): print('depth check, axis %d: slope of the potential against the map velocity: r %.4f, ratio %.3f' % (i, *(lambda a, b: (np.corrcoef(a, b)[0, 1], (a @ b) / (b @ b)))(g[i][s, s, s].ravel(), (M.vel[i] - VEXT[i])[s, s, s].ravel())))
o = np.argsort(d.dm.values); print('sign check: P in the emptiest tenth %.3f, in the densest tenth %.3f; middle dm %.2f, spread of E %.3f T %.3f P %.3f V %.3f' % (d.P.values[o[:1070]].mean(), d.P.values[o[-1070:]].mean(), d.dm.median(), *d[list(VARS)].std()))
for nm, ra, de, r in (('Coma', 194.95, 27.98, 72), ('Shapley', 202, -31.5, 145), ('Perseus', 49.95, 41.5, 52)): v = F.at(pd.DataFrame(dict(ra=[ra], dec=[de], Dm=[r / .7])))[0][0]; print('   %-8s E %.3f T %.3f P %.3f' % (nm, *v[:3]))
print('with crowding y: r =', {k: round(float(np.corrcoef(d[k], d.y)[0, 1]), 2) for k in VARS})
for foot, a0 in FOOT.items():
    J = Joint(rfs.prepare(d, a0)); _, u, sp, ft = J.fit(); q = J.q; r = {k: [] for k in ('0E', '0T', '0P')}; share = {k: [] for k in RULES}
    for t in range(12):
        e0 = ft + sp * shuffle(u, J.g, rng); z = {}
        for v in ('E', 'T', 'P'): z[v] = [J.fit(q[[v] + h].values, e0)[0][0] for h in ([], ['y'])]; r['0' + v].append(z[v])
        for k, (v, sl) in RULES.items():     # the plant goes into widths: here its change of log speed, 0.22 x change of log a0
            share[k].append([(J.fit(q[[v] + h].values, e0 + .22 * sl * q[v].values)[0][0] - z[v][i]) / sl for i, h in enumerate(([], ['y']))])
    print('==', foot, J.n, 'discs; S in the middle %.3f' % np.median(J.S))
    for k, v in r.items(): v = np.array(v); print('nothing planted, %s: %+.4f +- %.4f; crowding held %+.4f +- %.4f' % (k[1], *[f(v[:, i]) for i in (0, 1) for f in (np.mean, lambda a: a.std() / 12 ** .5)]))
    print('share of each rule that comes back (alone, crowding held):', {k: np.mean(v, 0).round(3).tolist() for k, v in share.items()}, flush=True)
    # the same once through the raw widths themselves
    for k, (v, sl) in RULES.items():
        if k in ('P2', 'P3'): continue
        A, B = (Joint(rfs.prepare(x, a0)) for x in (d, widen(d, sl * d[v].values))); rr = (B.e - A.e) / (.22 * sl * A.q[v].values); print('   %s in the raw widths moves the misses by %.4f of the wish (alone, no reading made)' % (k, np.median(rr)))
