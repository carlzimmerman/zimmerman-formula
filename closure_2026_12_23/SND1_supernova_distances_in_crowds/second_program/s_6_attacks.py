"""Attacks, all thought of AFTER the real numbers were seen."""
from s_lib import *
s = load(); L = s.dropna(subset=['rL']).reset_index(drop=True)
raw = pd.read_csv(f'{ROOT}/real_research/data_cache/PantheonPlusSH0ES.dat', sep=r'\s+')
print('is zHD just zCMB with VPEC taken off? largest gap', np.abs((1+raw.zCMB)/(1+raw.VPEC/C)-1-raw.zHD)[raw.zCMB < .03].max())
def sub(nm, k, cols=('rL',), q=L): return say(nm, q[k].reset_index(drop=True), list(cols))
print('A. did the supernovae feed the stream model? split by date')
a = sub('beta, before MJD 57204', L.PKMJD <= 57204); b = sub('beta, after', L.PKMJD > 57204)
print(f'   before minus after {a[0][0]-b[0][0]:+.3f} +- {np.hypot(a[1][0], b[1][0]):.3f}')
sub('beta_2, before', s.PKMJD <= 57204, ['r2'], s); sub('beta_2, after', s.PKMJD > 57204, ['r2'], s)
print('B. near against far'); sub('beta, 20 to 40 Mpc', L.d <= 40); sub('beta, 40 to 80', L.d.between(40, 80)); sub('beta, 80 to 120', L.d > 80)
sub('beta_2, beyond 40 Mpc', s.d > 40, ['r2'], s)
print('C. one direction on the sky'); 
for nm, q, c in (('beta', L, ['rL']), ("beta and t'", L, ['rL', 'y']), ('t', s, ['y']), ('beta_2', s, ['r2'])): say(f'{nm}, sky dipole as three terms', q, c, extra=unit(q.ra, q.dec))
print('D. one cube at a time left out')
for nm, q, c in (('beta', L, 'rL'), ('t', s, 'y'), ('beta_2', s, 'r2')):
    v = [(one(q[q.cube != k], [c])[1][3], (q.cube == k).sum(), k) for k in q.cube.unique()]; lo, hi = min(v), max(v)
    g = lambda w: q[q.cube == w[2]][['ra', 'dec', 'd']].mean().round(0).tolist()
    print(f'   {nm}: {lo[0]:+.4f} (without {lo[1]} at ra, dec, Mpc {g(lo)}) to {hi[0]:+.4f} (without {hi[1]} at {g(hi)})')
print('E. all weights equal')
for nm, q, c in (('beta', L, ['rL']), ('t', s, ['y']), ('beta_2', s, ['r2'])): say('   '+nm, q.assign(e=.055), c)
print('F. other gauges of crowding (t alone)')
for R, mk in ((5, -24), (12, -24), (8, -24.5)):
    q = load(R=R, mk=mk)
    if mk != -24: q['y'] = np.log10(1+q.n/q.n.mean())
    say(f'   within {R} Mpc, M_K < {mk}', q, ['y'])
print('G. random motion of the host moves the place and the redshift distance together. Truth: no stream, no crowding effect.')
f = pd.read_csv(f'{ROOT}/_external_data/fashi_dr2_2026_10_18/fashi_dr2.csv').dropna(subset=['ra', 'dec', 'v_opt', 'distance'])
uf = unit(f.ra, f.dec); cf = f.v_opt.values+369.8*(uf@APEX); ok = cf > 0; uf, cf = uf[ok], cf[ok]; lr = np.log10(f.distance.values[ok]*70/cf); TF = cKDTree(uf*(cf/70)[:, None])
m = pd.read_csv(f'{ROOT}/real_research/data/2mrs_catalog.csv').dropna(subset=['cz']); um = unit(m.RAJ2000, m.DEJ2000); cm = m.cz.values+369.8*(um@APEX); dm = cm/70
ok = (dm >= 5) & (dm <= 140); ok[ok] &= m.Ktmag.values[ok]-5*np.log10(dm[ok])-25 < -24; TM = cKDTree(um[ok]*dm[ok][:, None])
g = np.random.default_rng(5); u = unit(s.ra, s.dec)
for sg in (150, 300):
    B, T, J = [], [], []
    for _ in range(60):
        q = s.copy(); q['d'] = (s.d*70+g.normal(0, sg, len(s)))/70; X = u*q.d.values[:, None]
        q['rL'] = [np.median(lr[h]) if len(h) > 2 else np.nan for h in TF.query_ball_point(X, 6)]
        q['y'] = np.log10(1+np.maximum(np.array([len(h) for h in TM.query_ball_point(X, 8)])-s.own, 0)/np.polyval(PAR, q.d))
        q['r'] = np.log10(s.d/q.d); w = q.dropna(subset=['rL'])
        B.append(one(w, ['rL'])[1][3]); T.append(one(q, ['y'])[1][3]); J.append(one(w, ['rL', 'y'])[1][3:])
    print(f'   motion {sg} km/s: fake beta {np.mean(B):+.3f} (scatter {np.std(B):.3f}), fake t {np.mean(T):+.4f} ({np.std(T):.4f}), together {np.mean(J, 0).round(4)}')
print('H. does the brightness correction itself lean on the stream? slope of its bias term/5')
raw['key'] = raw.CID.astype(str).str.lower(); bc = raw.groupby('key').biasCor_m_b.mean()
for q, c in ((L, 'rL'), (s, 'r2'), (s, 'y')): print('  ', c, one(q, [c], r=-bc.reindex(q.key).values/5)[1][3].round(4))
print('I. dust of the Milky Way as a term'); dust = raw.groupby('key').MWEBV.mean()
for nm, q, c in (('beta', L, ['rL']), ('t', s, ['y']), ('beta_2', s, ['r2'])): say('   '+nm, q, c, extra=dust.reindex(q.key).values[:, None])
print('J. how noisy is r_L? spread of single sources round the middle, over root N, against the spread of r_L')
X = u*s.d.values[:, None]; h = [x for x in TF.query_ball_point(X, 6) if len(x) > 2]
nv = np.mean([1.57*(1.4826*np.median(abs(lr[x]-np.median(lr[x]))))**2/len(x) for x in h]); vr = np.var(one(L, [], r=L.rL.values)[2])
print(f'   share of its variance that is noise {nv/vr:.2f}; beta would be too small by about that share')
