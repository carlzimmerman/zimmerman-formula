"""Nothing planted, 60 draws: the first control had too few to judge P. Still no real slope. usage: canonical|alt"""
from s_1_tools import *
rng = np.random.default_rng(111); d, M, F = load(); foot = sys.argv[1]; J = Joint(rfs.prepare(d, FOOT[foot])); _, u, sp, ft = J.fit(); q = J.q; out = []
for t in range(60):
    e0 = ft + sp * shuffle(u, J.g, rng); out.append([J.fit(q[[v] + h].values, e0)[0][0] for v in ('E', 'T', 'P') for h in ([], ['y'])])
out = np.array(out)
for i, n in enumerate(('E', 'E held', 'T', 'T held', 'P', 'P held')): print('%-9s nothing planted, %-7s %+.4f +- %.4f; one draw spreads %.4f' % (foot, n, out[:, i].mean(), out[:, i].std() / 60 ** .5, out[:, i].std()))
