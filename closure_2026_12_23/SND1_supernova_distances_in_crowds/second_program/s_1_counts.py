"""Counts, spreads, and how r_L goes with y. No brightness is used or printed."""
from s_lib import *
s = load(); L = s.dropna(subset=['rL'])
print('parabola at 30,60,90,110:', np.polyval(PAR, [30, 60, 90, 110]).round(2))
print('supernovae', len(s), 'rows joined', s.nrow.sum(), 'calibrators', (s.cal > 0).sum(), 'cubes', s.cube.nunique(), 'good host place', s.good.sum())
print('with own 2MRS entry left out', (s.own > 0).sum(), '; own count max', s.own.max())
u = unit(s.ra, s.dec); t = cKDTree(u).query_pairs(np.radians(30/3600))
print('pairs within 30 arcsec and 1000 km/s (kept):', [(s.key[i], s.key[j], round(s.PKMJD[i]-s.PKMJD[j], 1)) for i, j in t if abs(s.zHEL[i]-s.zHEL[j])*C < 1000])
print('distance quartiles', s.d.quantile([0, .25, .5, .75, 1]).round(1).tolist())
print('with r_L', len(L), 'cubes', L.cube.nunique(), '; after MJD 57204:', (s.PKMJD > 57204).sum(), 'with r_L', (L.PKMJD > 57204).sum())
for nm, q in (('all', s), ('with r_L', L)):
    for k in ('n', 'y', 'rL', 'r2', 'e'):
        v = q[k].dropna(); print(f'{nm:9s}{k:3s} mean {v.mean():+.4f} sd {v.std():.4f}  5/50/95 {v.quantile([.05,.5,.95]).round(4).tolist()}')
def slope(q, a, b):
    A = np.c_[base(q.d), q[b]]; return np.linalg.lstsq(A, q[a], rcond=None)[0][3]
g = np.random.default_rng(3)
for a, q in (('rL', L), ('r2', L), ('r2', s)):
    v = []
    for _ in range(1000):
        cu = q.cube.unique(); w = np.bincount(g.integers(0, len(cu), len(cu)), minlength=len(cu))
        ww = np.sqrt(pd.Series(w, index=cu).reindex(q.cube).values); A = np.c_[base(q.d), q.y]*ww[:, None]
        v.append(np.linalg.lstsq(A, q[a]*ww, rcond=None)[0][3])
    print(f'slope of {a} on y, distance taken out, N={len(q)}: {slope(q, a, "y"):+.4f} +- {np.std(v):.4f} dex per unit y')
rs = lambda q, k: q[k]-base(q.d)@np.linalg.lstsq(base(q.d), q[k], rcond=None)[0]
print('correlations, distance taken out: rL,y', np.corrcoef(rs(L,'rL'), rs(L,'y'))[0,1].round(3), ' rL,r2', np.corrcoef(rs(L,'rL'), rs(L,'r2'))[0,1].round(3), ' r2,y', np.corrcoef(rs(L,'r2'), rs(L,'y'))[0,1].round(3))
