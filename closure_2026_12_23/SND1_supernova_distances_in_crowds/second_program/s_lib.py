"""Shared parts. Open choices are listed in REPORT.md."""
import os, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.integrate import cumulative_trapezoid
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..')
C = 299792.458
def unit(ra, dec):
    a, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.c_[np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)]
APEX = unit([167.94], [-6.93])[0]; NGP = unit([192.85948], [27.12825])[0]
_z = np.linspace(0, 0.2, 200001)
_d = cumulative_trapezoid(1/np.sqrt(0.3*(1+_z)**3+0.7), _z, initial=0)*C/70
dcom = lambda z: np.interp(z, _z, _d)
PAR = np.polyfit([30, 60, 90, 110], [6.9, 6.4, 8.0, 10.2], 2)   # least squares parabola
def dedupe(p):
    p = p.copy(); p['key'] = p.CID.astype(str).str.lower().str.strip()
    # one supernova under two names: within 30 arcsec, 1000 km/s and 10 days of peak (z < 0.06). Decided from counts only.
    q = p[p.zCMB < .06].drop_duplicates('key'); u = unit(q.RA, q.DEC); k = q.key.values; z = q.zHEL.values*C; j = q.PKMJD.values
    for a, b in sorted(cKDTree(u).query_pairs(np.radians(30/3600))):
        if abs(z[a]-z[b]) < 1000 and abs(j[a]-j[b]) < 10: p.loc[p.key == k[b], 'key'] = k[a]
    p['w'] = p.m_b_corr_err_DIAG**-2
    g = p.groupby('key')
    o = g[['RA','DEC','HOST_RA','HOST_DEC','HOST_ANGSEP','zCMB','zHEL','zHD','HOST_LOGMASS','PKMJD']].median()
    o['nrow'] = g.size(); o['cal'] = g.IS_CALIBRATOR.max()
    o['mb'] = (p.w*p.m_b_corr).groupby(p.key).sum()/g.w.sum()
    o['emag'] = g.m_b_corr_err_DIAG.min()      # most of the error is shared by the rows
    return o.reset_index()
def load(R=8., RL=6., own_fashi=True, mk=-24.):
    p = pd.read_csv(f'{ROOT}/real_research/data_cache/PantheonPlusSH0ES.dat', sep=r'\s+')
    s = dedupe(p)
    good = (s.HOST_RA > 0) & (s.HOST_ANGSEP >= 0)
    s['good'] = good
    s['ra'] = np.where(good, s.HOST_RA, s.RA); s['dec'] = np.where(good, s.HOST_DEC, s.DEC)
    s['d'] = C*s.zCMB/70; u = unit(s.ra, s.dec)
    s['b'] = np.degrees(np.arcsin(u@NGP))
    k = (s.d.between(20, 120) & (abs(s.b) >= 10)).values
    s = s[k].reset_index(drop=True); u = u[k]; X = u*s.d.values[:, None]
    m = pd.read_csv(f'{ROOT}/real_research/data/2mrs_catalog.csv').dropna(subset=['cz'])
    um = unit(m.RAJ2000, m.DEJ2000); czc = m.cz.values+369.8*(um@APEX); dm = czc/70
    ok = (dm >= 5) & (dm <= 140); ok[ok] &= m.Ktmag.values[ok]-5*np.log10(dm[ok])-25 < mk
    um, dm, czh = um[ok], dm[ok], m.cz.values[ok]
    hits = cKDTree(um*dm[:, None]).query_ball_point(X, R); n = []; own = []
    for i, h in enumerate(hits):
        h = np.array(h, int)
        me = (um[h]@u[i] > np.cos(np.radians(2/60))) & (abs(czh[h]-C*s.zHEL[i]) < 400)
        n.append(len(h)-me.sum()); own.append(me.sum())
    s['n'] = n; s['own'] = own
    s['y'] = np.log10(1+s.n/np.polyval(PAR, s.d)) if R == 8 else np.log10(1+s.n/(np.polyval(PAR, s.d)*(R/8)**3))
    f = pd.read_csv(f'{ROOT}/_external_data/fashi_dr2_2026_10_18/fashi_dr2.csv').dropna(subset=['ra','dec','v_opt','distance'])
    uf = unit(f.ra, f.dec); cf = f.v_opt.values+369.8*(uf@APEX); ok = (cf > 0) & (f.distance.values > 0)
    uf, cf, df, vh = uf[ok], cf[ok], f.distance.values[ok], f.v_opt.values[ok]
    lr = np.log10(df*70/cf); hits = cKDTree(uf*(cf/70)[:, None]).query_ball_point(X, RL); a = []; nl = []
    for i, h in enumerate(hits):
        h = np.array(h, int)
        if not own_fashi and len(h):
            h = h[~((uf[h]@u[i] > np.cos(np.radians(3/60))) & (abs(vh[h]-C*s.zHEL[i]) < 400))]
        nl.append(len(h)); a.append(np.median(lr[h]) if len(h) >= 3 else np.nan)
    s['nL'] = nl; s['rL'] = a
    s['r2'] = np.log10(dcom(s.zHD)/dcom(s.zCMB))
    s['r'] = s.mb/5-np.log10((1+s.zHEL)*dcom(s.zCMB)); s['e'] = s.emag/5
    s['cube'] = pd.factorize(pd.Series(map(tuple, np.floor(X/40).astype(int))))[0]
    s[['X','Y','Z']] = X
    return s
def base(d):
    x = np.log10(np.asarray(d)); x = x-x.mean(); return np.c_[np.ones_like(x), x, x*x]
def fit(A, r, e, clip=True, nit=15):
    """Weighted fits for many samples at once: A (S,N,K), r,e (S,N)."""
    W = 1/e**2; AW = A*W[..., None]
    M = np.linalg.pinv(np.einsum('snk,snl->skl', AW, A)); t = r
    for _ in range(nit if clip else 1):
        c = np.einsum('skl,sl->sk', M, np.einsum('snk,sn->sk', AW, t))
        f = np.einsum('snk,sk->sn', A, c)
        if clip:
            q = (r-f)/e; m = np.median(q, 1, keepdims=True)
            sp = 1.4826*np.median(abs(q-m), 1, keepdims=True); t = f+np.clip(q, -3*sp, 3*sp)*e
    return c
def one(s, cols, clip=True, extra=None, r=None):
    A = np.c_[base(s.d), s[cols].values if cols else np.empty((len(s), 0))]
    if extra is not None: A = np.c_[A, extra]
    r = s.r.values if r is None else r; e = s.e.values
    c = fit(A[None], r[None], e[None], clip)[0]
    return A, c, r-A@c
def full(s, cols, clip=True, extra=None, B=2000, seed=1):
    """Slopes and errors: larger of cube bootstrap and dealt-out misses."""
    g = np.random.default_rng(seed); A, c, q = one(s, cols, clip, extra); N = len(s); e = s.e.values
    ids = [np.flatnonzero(s.cube.values == k) for k in np.unique(s.cube)]; K = len(ids)
    def run(mode):
        out = []
        for _ in range(B//250):
            if mode == 'boot':     # whole cubes, drawn with return
                pick = [np.concatenate([ids[j] for j in g.integers(0, K, K)]) for _ in range(250)]
                out += [fit(A[p][None], s.r.values[p][None], e[p][None], clip)[0] for p in pick]
            else:
                P = np.argsort(g.random((250, N)), 1); rr = (A@c)[None]+(q/e)[P]*e
                out += list(fit(np.broadcast_to(A, (250,)+A.shape), rr, np.broadcast_to(e, (250, N)), clip))
        return np.std(np.array(out), 0)
    b, h = run('boot'), run('deal'); j = slice(3, 3+len(cols))
    return c[j], np.maximum(b, h)[j], b[j], h[j]
def say(name, s, cols, **k):
    c, e, b, h = full(s, cols, **k)
    print(f'{name:44s} N={len(s):4d}  '+'  '.join(f'{n}: {v:+.4f} +- {x:.4f} ({v/x:+.1f}; cubes {bb:.4f}, dealt {hh:.4f})' for n, v, x, bb, hh in zip(cols, c, e, b, h)), flush=True)
    return c, e
