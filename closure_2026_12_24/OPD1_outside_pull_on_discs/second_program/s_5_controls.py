"""Controls on misses dealt out again, and what blur does to A. No real strength is made or printed. usage: canonical|alt"""
from s_4_fit import *
foot = sys.argv[1]; rng = np.random.default_rng(141); d, A, B = load(); R = Run(d, A, B, FOOT[foot]); J = R.J; _, u, sp, ft = J.fit(); W = (0, 1, 2, 3)
print(foot, J.n, 'discs; middle pull, a0: full %.4f far %.4f; as M21 puts it in: %.3f, %.3f' % (R.mid[0], R.mid[2], e_m21(R.mid[0]), e_m21(R.mid[2])))
print('spread of the column, dex of speed: M21 full %.4f far %.4f, A20 %.4f' % tuple((R.V[:, :3] * J.S[:, None]).std(0))); print('r of the columns with crowding: %.2f %.2f %.2f; log full with log far pull %.2f' % (*[np.corrcoef(R.V[:, i], J.q.y)[0, 1] for i in range(3)], np.corrcoef(np.log(A['p'][0]), np.log(A['p'][2]))[0, 1]))
z, pl = [], []; c = R.V[:, 0] * J.S; far = R.V[:, 1] * J.S
for t in range(20): e0 = ft + sp * shuffle(u, J.g, rng); z.append(R.value(e0, W)); pl.append(np.r_[R.value(e0 + c, (0, 2)), R.value(e0 + far, (1,))] - z[-1][[0, 2, 1]])
z = np.array(z); print('nothing planted: ' + '; '.join('%s %+.3f +- %.3f (one draw %.3f)' % (NAMES[i], z[:, i].mean(), z[:, i].std() / 20 ** .5, z[:, i].std()) for i in W)); print('M21 planted, what comes back: full %.3f, fingerprint %.3f; far planted, far read %.3f' % tuple(np.mean(pl, 0)))
x = d.copy(); f = 10 ** (column(B, 'M21', A['p'][0], R.mid[0]) / NUM['p1']); x['W20'] *= f; J2 = Joint(rfs.prepare(x, FOOT[foot])); print('put into the raw widths themselves, misses move by %.4f of the wish' % np.nanmedian((J2.e - J.e) / np.where(np.abs(c) > 1e-6, c, np.nan)))
if foot == 'canonical':
    for (sg, sd), q in zip(((100, 150), (150, 250), (200, 300)), A['blur']):      # truth = the map as it stands; the pull is read after neighbours and discs are blurred along the line of sight
        # true pull (quick way) drives the plant, the blurred one makes the column
        T = Run(d, dict(A, p=A['quick']), B, FOOT[foot]); S = Run(d, dict(A, p=q), B, FOOT[foot]); v = []
        for i, k in ((0, 0), (1, 1), (3, 2)):
            g = [ft + sp * shuffle(u, J.g, rng) for _ in range(3)]; v.append(np.mean([S.value(h + T.V[:, k] * J.S, (i,))[0] - S.value(h, (i,))[0] for h in g]))
        print('made-up: groups off by %d and discs by %d km/s: the claim whole would read M21 full %.2f, far %.2f, A20 full %.2f' % (sg, sd, *v), flush=True)
