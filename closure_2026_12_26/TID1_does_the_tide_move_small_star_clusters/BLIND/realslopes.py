"""opens the proper motions of the stars once; one slope fit per cluster and per choice of stars"""
from core import *
cl, _, m = places()
pm = pd.read_parquet(os.path.join(EXT, '../ocl3/members.parquet'), columns=['id', 'source_id', 'pmra', 'pmdec'])
m = m.merge(pm, on=['id', 'source_id'], how='left', validate='one_to_one'); assert m.pmra.notna().all()
m['ml'], m['mb'] = pm_to_lb(m.ra.values, m.dec.values, m.b.values, m.pmra.values, m.pmdec.values)
g = {i: q for i, q in m.groupby('id')}
sets = {'base': lambda q, s, c: q.err < 9, 'err10': lambda q, s, c: q.err < .10, 'ruwe115': lambda q, s, c: q.ruwe < 1.15, 'prob5': lambda q, s, c: q.probability > .5,
        'in07': lambda q, s, c: np.hypot(*s.T) < .7*c.rJpc, 'bright': lambda q, s, c: q.phot_g_mean_mag < q.phot_g_mean_mag.median(), 'faint': lambda q, s, c: q.phot_g_mean_mag >= q.phot_g_mean_mag.median()}
out = {}
for k, fun in sets.items():
    Y, C, N, S = np.full((len(cl), 4), np.nan), np.full((len(cl), 4, 4), np.nan), np.zeros(len(cl)), np.zeros((len(cl), 2))
    for i, c in enumerate(cl.itertuples()):
        q = g[c.id]; s, v = tolocal(q.l.values, q.b.values, q.ml.values, q.mb.values, c.l, c.b, c.distance_50, own(c))
        o = np.asarray(fun(q, s, c)); N[i] = o.sum()
        if N[i] < (20 if k not in ('bright', 'faint') else 10): continue
        Y[i], C[i], S[i] = slope(s[o], v[o], (q[['el', 'eb']].values*KAP*c.distance_50/1e3)[o])
    out.update({k+'_Y': Y, k+'_C': C, k+'_N': N, k+'_S': S})
np.savez(EXT+'/real.npz', id=cl.id.values, **out)
