"""Main reading, words, then the rows. usage: s_3_main.py canonical|alt"""
from s_1_tools import *
foot = sys.argv[1]; a0 = FOOT[foot]; rng = np.random.default_rng(121); d, M, F = load(); SRC = ('cubes 40', 'cubes 80', 'dealt again', 'map turned')
def study(D, field, ex=(), nb=60, nt=50, Dcol='Dm', main=False, **kw):
    J = Joint(rfs.prepare(D, a0, Dcol=Dcol, **kw)); q = J.q; ex = list(ex); V = q[list(VARS) + ['y'] + ex].values; X = [5 + i for i in range(len(ex))]
    sel = [[i] + ([4] if h else []) + X for i in range(4) for h in (0, 1)]; s = errors(J, field, V, sel, rng, nb, nb, nt, Dcol)
    c = np.array([J.fit(V[:, k])[0][0] for k in sel]); t = np.array([total(VARS[i // 2], s[:, i].max(), i % 2, q) for i in range(8)]); return c, s, t, J
def words(c, t): return {r: word(c[2 * VARS.index(v):][:2], t[2 * VARS.index(v):][:2], sl) for r, (v, sl) in RULES.items()}
c, s, t, J = study(d, F, nb=300, nt=100); print('==', foot, J.n, 'discs')
for i in range(8): print('%-5s %-13s slope %+.4f; errors %s; total e %.4f' % (dict(V='sigma').get(VARS[i // 2], VARS[i // 2]), ('alone', 'crowding held')[i % 2], c[i], ', '.join('%s %.4f' % z for z in zip(SRC, s[:, i])), t[i]))
W = words(c, t)
for r, (v, sl) in RULES.items(): j = 2 * VARS.index(v); print('WORD %-3s (needs %.3f): below it by %.1f e alone, %.1f e with crowding held: %s' % (r, sl, *((sl - c[j:j + 2]) / t[j:j + 2]), W[r]), flush=True)
old = ('oldF', 'oldA')
def smooth(w): G = Field(M, w); D = d.copy(); v, D['dm'] = G.at(D); D[list(VARS)] = v; return D, G
dz = rfs.put_speed(d, M, 'Dz'); dz[list(VARS)], dz['dm'] = F.at(dz, 'Dz')
rows = [('* old sets', d, F, (), dict(sets=old)), ('* fresh sets', d, F, (), dict(sets=SETS[:3])), ('  nearer than 60 Mpc', d, F, (), dict(keep=d.Dz < 60)), ('* beyond 60 Mpc', d, F, (), dict(keep=d.Dz >= 60)),
        ('* lone', d, F, (), dict(keep=d.lone)), ('* densest tenth out', d, F, (), dict(keep=d.dm < d.dm.quantile(.9))), ('* speed held', d, F, ('x',), {}), ('* line shape and size out', d, F, (), dict(bare=True)),
        ('* three sky directions held', d, F, ('nx', 'ny', 'nz'), {}), ('* map smoothed over 8', *smooth(8), (), {}), ('  map smoothed over 16', *smooth(16), (), {}), ('  plain cz/70', dz, F, (), dict(Dcol='Dz')), ('  W50 (no cf4)', d, F, (), dict(width='W50', sets=('one', 'edge') + old))]
for n, D, G, ex, kw in rows:
    c, s, t, J = study(D, G, ex, **kw); w = words(c, t); ab = ' '.join('%s:%s' % (k, dict(R='OUT', C='?')[v[0]] if v != 'CONFIRMED' else 'CONF') for k, v in w.items())
    print('%-28s %5d | %s | %s' % (n, J.n, '  '.join('%s %+.3f+-%.3f, %+.3f+-%.3f' % (VARS[i], c[2 * i], t[2 * i], c[2 * i + 1], t[2 * i + 1]) for i in range(4)), ab), flush=True)
