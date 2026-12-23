"""The frozen rows, one footing. usage: s_4_rows.py canonical|alt"""
from s_1_tools import *
foot = sys.argv[1]; a0 = FOOT[foot]; rng = np.random.default_rng(41); d, M = load(); d = put_speed(d, M)
c = lambda *k: (lambda p: p['q'][list(k)].values)
d['sh'] = np.log10(d.Dm / d.Dz); fast = d.x > d.x.quantile(.9); old = ('oldF', 'oldA'); new = SETS[:3]
R = [('* crowding not held', c('x'), {}), ('* old sets only', xy, dict(sets=old)), ('* fresh sets only', xy, dict(sets=new)),
     ('* nearer than 60 Mpc', xy, dict(keep=d.Dz < 60)), ('* beyond 60 Mpc', xy, dict(keep=d.Dz >= 60)), ('* fastest tenth out', xy, dict(keep=~fast)),
     ('* lone only', xy, dict(keep=d.lone)), ('  W50 (no cf4)', xy, dict(width='W50', sets=('one', 'edge') + old))]
R += [('  without ' + s, xy, dict(sets=tuple(k for k in SETS if k != s))) for s in SETS]
R += [('* line shape and size out', xy, dict(bare=True)), ('  plain cz/70 distances', xy, dict(Dcol='Dz')),
      ('* shift of distance held', c('x', 'y', 'sh'), {}), ('* three sky directions held', c('x', 'y', 'nx', 'ny', 'nz'), {})]
def show(t, b, es, n):
    w = word(b, es); print('%-30s b %+.4f +- %.4f (%+5.1f per cent) %5d  b/e_s %+.1f  %s, window %s' % (t, b, es, 100 * (10 ** b - 1), n, b / es, w[0], w[5]), flush=True)
for t, cols, kw in R:
    Dc = kw.get('Dcol', 'Dm'); D = put_speed(d, M, Dc) if Dc != 'Dm' else d
    P = prepare(D, a0, **kw); b, E, _ = errors(P, cols, M, rng, 150, 100, 100, Dc); show(t, b[0], E.max(), sum(len(p['e']) for p in P))
P = prepare(d, a0); b, E, _ = errors(P, c('xr', 'xt', 'y'), M, rng, 150, 100, 100, k=2); n = sum(len(p['e']) for p in P)
show('  along the line of sight', b[0], E[:, 0].max(), n); show('  across it', b[1], E[:, 1].max(), n)
ed = np.r_[0, d.x.quantile([.2, .4, .6, .8]), 99]
st = lambda p: np.c_[[(p['q'].x.values >= ed[i]) & (p['q'].x.values < ed[i + 1]) for i in range(1, 5)]].T * 1.
b, E, _ = errors(P, lambda p: np.c_[st(p), p['q'].y.values], M, rng, 150, 100, 100, k=4)
print('  five steps of speed (up to %s km/s), reading over the slowest step: ' % ', '.join('%.0f' % (600 * v ** .5) for v in ed[1:5]) + '; '.join('%+.4f +- %.4f' % (b[i], E[:, i].max()) for i in range(4)))
b, E, tu = errors(P, c('vx', 'vy', 'vz', 'x', 'y'), M, rng, 50, 200, 50, k=3); m = tu.mean(0); C = np.linalg.inv(np.cov(tu.T)); q = np.einsum('ij,jk,ik->i', tu - m, C, tu - m); r = (b[:3] - m) @ C @ (b[:3] - m)
print('  another frame? three parts of velocity: chi2 %.1f for 3; turned maps do as well in %.0f per cent' % (r, 100 * (q >= r).mean()))
