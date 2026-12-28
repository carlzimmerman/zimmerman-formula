"""Tilt and star mass for the 160 FASHI sources inside light clusters, from the public Sloan server (NASA-Sloan Atlas and DR17 pictures). Only sky places are sent. NO line width is read.
python3 pictures.py fetch | check      tables go to _external_data/light_clusters (not in git)"""
import sys, urllib.parse, urllib.request, io, time
from concurrent.futures import ThreadPoolExecutor
mode = sys.argv[1]; sys.argv = ['x', 'none']
import light as L
np, pd, T, D = L.np, L.pd, L.T, L.D; O = L.R0 / '_external_data' / 'light_clusters'; O.mkdir(exist_ok=True)
q = pd.read_csv(L.R0 / '_external_data' / 'fashi_dr2_2026_10_18' / 'fashi_dr2.csv', usecols=['fashi_id', 'ra', 'dec', 'v_opt', 'mass']); q = q[q.v_opt.between(500, 18000)].reset_index(drop=True); mh = q.mass.values; q['mh'] = np.where(mh > 100, np.log10(np.maximum(mh, 1)), mh); c = L.lights(); p, w = T.place(T.xyz(q.ra.values, q.dec.values), q.v_opt.values, c); q['p'], q['w'] = p, w; q = q[(q.p < .93) & (q.mh > 8) & (q.mh < 9.75)].reset_index(drop=True); assert len(q) == 160
def ask(s):
    r = urllib.request.Request('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?' + urllib.parse.urlencode(dict(cmd=s, format='csv')), headers={'User-Agent': 'python-urllib'})
    for k in range(3):
        try: t = urllib.request.urlopen(r, timeout=40).read().decode().split('\n', 1)[1]; return pd.read_csv(io.StringIO(t), dtype={'objid': str})
        except Exception as e: err = e; time.sleep(3)
    raise err
if mode == 'fetch':
    box = lambda r, d: f"(ra BETWEEN {r - .04 / np.cos(np.radians(d)):.4f} AND {r + .04 / np.cos(np.radians(d)):.4f} AND dec BETWEEN {d - .04:.4f} AND {d + .04:.4f})"; P = list(zip(q.ra, q.dec))
    A = ['SELECT nsaid,ra,dec,z,elpetro_ba,sersic_ba,elpetro_mass,elpetro_th50_r,elpetro_absmag_g,elpetro_absmag_r,elpetro_absmag_i FROM nsatlas WHERE z<0.07 AND (' + ' OR '.join(box(*x) for x in P[i:i + 16]) + ')' for i in range(0, 160, 16)]
    with ThreadPoolExecutor(3) as ex: a = pd.concat(list(ex.map(ask, A))).drop_duplicates('nsaid')
    open_ = [n for n, (r, d) in enumerate(P) if not ((np.degrees(np.arccos(np.clip(T.xyz(np.array([r]), np.array([d])) @ T.xyz(a.ra.values, a.dec.values).T, -1, 1)))[0] < 2 / 60) & (np.abs(a.z.values * 299792.458 - q.v_opt[n]) < 300)).any()]
    B = [f'SELECT {n} AS n,CAST(p.objID AS varchar(20)) AS objid,p.ra,p.dec,p.cModelMag_g AS g,p.cModelMag_r AS r,p.cModelMag_i AS i,p.extinction_g AS eg,p.extinction_i AS ei,p.expAB_r AS ab,p.deVAB_r AS ab2,p.fracDeV_r AS fd,p.petroR50_r AS r50,s.z FROM dbo.fGetNearbyObjEq({P[n][0]:.5f},{P[n][1]:.5f},2) o JOIN PhotoPrimary p ON p.objID=o.objID LEFT JOIN SpecObj s ON s.bestObjID=p.objID WHERE p.type=3 AND p.cModelMag_r<18.5' for n in open_]
    with ThreadPoolExecutor(3) as ex: b = pd.concat(list(ex.map(ask, B)))
    a.drop_duplicates('nsaid').to_csv(O / 'nsa.csv', index=False); b.to_csv(O / 'sdss_dr17.csv', index=False); print(len(a), 'atlas rows,', len(b), 'picture rows;', sum(f.stat().st_size for f in O.iterdir()) // 1000, 'kB')
a = pd.read_csv(O / 'nsa.csv'); b = pd.read_csv(O / 'sdss_dr17.csv', dtype={'objid': str}); sep = lambda r, d, t: np.degrees(np.arccos(np.clip(T.xyz(np.atleast_1d(r), np.atleast_1d(d)) @ T.xyz(t.ra.values, t.dec.values).T, -1, 1)))[0] * 60
def best(t, x, dv=300.):
    s = sep(x.ra, x.dec, t); k = (s < 2) & (np.abs(t.z.values * 299792.458 - x.v_opt) < dv); return (int(np.where(k, s, 99).argmin()), int(k.sum())) if k.any() else (-1, 0)
tilt = lambda y: np.degrees(np.arccos(np.sqrt(np.clip((np.asarray(y, float)**2 - .04) / .96, 0, 1)))); N = [best(a, x) for x in q.itertuples()]; q['atlas'], q['many'] = np.array(N).T
q['ba'] = [a['sersic_ba'].values[i] if i >= 0 else np.nan for i in q.atlas]; q['ms'] = [np.log10(max(a['elpetro_mass'].values[i], 1) / .49) if i >= 0 else np.nan for i in q.atlas]      # the atlas uses h = 1; here h = 0.7
b['zz'] = b.z; M = [best(b[b.n == n].reset_index(drop=True), x) for n, x in enumerate(q.itertuples())]; q['picz'] = [m[0] >= 0 for m in M]; q['pic'] = [(b.n == n).any() for n in range(len(q))]
t1, t2 = D.rd('alfalfa_sdss_durbala2020_t1.tsv'), D.rd('alfalfa_sdss_durbala2020_t2.tsv'); t = t1[['AGC', 'RAJ2000', 'DEJ2000', 'b/a']].merge(t2[['AGC', 'logMsM', 'logMsT']], on='AGC').dropna().rename(columns={'RAJ2000': 'ra', 'DEJ2000': 'dec'}); S = [sep(x.ra, x.dec, t) for x in q.itertuples()]; h = np.array([s.min() < 1.5 for s in S]); j = np.array([s.argmin() for s in S]); q['ba0'] = np.where(h, t['b/a'].values[j], np.nan); q['msT'] = np.where(h, t.logMsT.values[j], np.nan)
inc = lambda y: (tilt(y) >= 45) & (tilt(y) <= 85); has = q.atlas >= 0; both = has & h; say = lambda v: f'{np.nanmedian(v):+.2f}, half of them within {np.nanpercentile(np.abs(v - np.nanmedian(v)), 50):.2f}'
print(f'160 sources: atlas with fitting redshift {has.sum()}, more than one fits {int((q.many > 1).sum())}; on disk before {h.sum()}; either {(has | h).sum()}; beside these, a galaxy with fitting redshift in the pictures {int((q.picz & ~has & ~h).sum())}, a galaxy without a redshift {int((q.pic & ~q.picz & ~has & ~h).sum())}, nothing (outside the survey) {int((~q.pic & ~has & ~h).sum())}')
print(f'against the discs on disk ({both.sum()} in both): axis ratio less theirs {say((q.ba - q.ba0)[both].values)}; log star mass less theirs (first scale) {say((q.ms - q.msT)[both].values)}; same call on tilt 45 to 85: {int((inc(q.ba[both]) == inc(q.ba0[both])).sum())} of {both.sum()}')
use = np.where(h, inc(q.ba0.fillna(1)), inc(q.ba.fillna(1))) & (has | h); alone = use & (q.many <= 1).values; print(f'usable tilt (45 to 85 degrees): {use.sum()}, of these with only one galaxy that fits: {alone.sum()}, in {q.w[alone].nunique()} clusters'); q[['fashi_id', 'ra', 'dec', 'v_opt', 'mh', 'p', 'w', 'ba', 'ms', 'ba0', 'msT', 'many']].assign(use=use, alone=alone).to_csv(O / 'discs.csv', index=False)
