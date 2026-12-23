"""Discs of all five sets, their speed in the background's frame, and one joint fit. Built on the SND2 second program's tools."""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'SND2_discs_on_tested_distances', 'second_program'))
import s_3_tools as T3
from s_3_tools import unit, to_cmb, cubes, lone, reading, Map, FOOT, ROOT
from s_4_slope import terms, clean, shuffle
from scipy.spatial.transform import Rotation
SETS = ('one', 'edge', 'cf4', 'oldF', 'oldA')
FLOOR, P10, P11 = 0.007, np.log10(1.10), np.log10(1.11)

def crowd_at(q, radius):
    n = unit(q.ra, q.dec); D = q.Dz.values; N = np.zeros(len(q))
    for i, l in enumerate(T3.TREE.query_ball_point(n * D[:, None], radius)):
        l = np.array(l, int)
        N[i] = (~((T3.BN[l] @ n[i] > np.cos(np.radians(1 / 60))) & (np.abs(T3.BCZ[l] - q.cz.values[i]) < 300))).sum()
    return np.log10(1 + N / np.maximum(np.polyval(np.polyfit(D, N, 2), D), 0.1))

def load(mapname='map.npz'):
    a = pd.read_csv(os.path.join(ROOT, '_external_data/kmp3/fresh.csv')); b = pd.read_csv(os.path.join(ROOT, '_external_data/rfs1/old.csv'))
    d = pd.concat([a[b.columns], b], ignore_index=True); d['Dz'] = to_cmb(d.ra, d.dec, d.cz) / 70
    d = d[(d.Dz > 20) & (d.Dz < 120)].reset_index(drop=True); M = Map(mapname)
    d['Dm'], _ = M.distance(d.ra, d.dec, d.Dz * 70)
    for s in SETS:
        o = d.index[d.set == s]
        for r in (4, 8, 16): d.loc[o, 'y%d' % r] = crowd_at(d.loc[o], r)
    d['y'] = d.y8; d['lone'] = lone(d.ra.values, d.dec.values, d.Dz.values, d.cz.values, (d.lms + 2 * np.log10(d.Dz / d.D)).values)
    n = unit(d.ra, d.dec); d[['nx', 'ny', 'nz']] = n
    d['c40'] = cubes(d.ra.values, d.dec.values, d.Dz.values)
    d['c80'] = np.unique(np.floor(n * d.Dz.values[:, None] / 80).astype(int), axis=0, return_inverse=True)[1].ravel()
    return d, M

def speeds(M, q, Dcol='Dm', R=None):
    """The map's velocity (600 km/s units) at the discs' places. R: the whole map turned about us."""
    p = unit(q.ra, q.dec) * (q[Dcol].values * 0.7)[:, None]
    if R is None: return M.at(p)[1] / 600
    return M.at(p @ R)[1] @ R.T / 600           # v'(p) = R v(R^-1 p)

def turns(n, rng):
    out = []
    while len(out) < n:
        r = Rotation.random(random_state=int(rng.integers(1 << 30)))
        if np.degrees(r.magnitude()) > 30: out.append(r.as_matrix())
    return out

def prepare(d, a0, Dcol='Dm', width='W20', bare=False, keep=None, sets=SETS, plant=None):
    P = []
    for s in sets:
        q = d[(d.set == s) & (True if keep is None else keep)]
        e, S, mb, x, _ = reading(q, q[Dcol].values, a0, width); o = (mb > 9) & (mb < 11.5) & np.isfinite(e); q = q[o]
        T, b, g = terms(q, mb[o], x[o], q.Dz.values, q[Dcol].values if bare else None, s != 'cf4')
        p = dict(T=T, b=b, g=g, S=S[o], e=e[o], q=q, mb=mb[o], name=s)
        if plant is not None: p['e'] = p['e'] + plant(p)
        P.append(p)
    return finish(P)

def finish(P):
    for p in P:
        u, sp, r = clean(p, p['e']); g = p['g']; f = p['S'] / sp
        N = np.c_[p['T'] / sp[:, None], np.eye(g.max() + 1)[g]]
        U, s, _ = np.linalg.svd(N, full_matrices=False); p.update(u=u, sp=sp, r=r, f=f, N=N, Q=U[:, s > s[0] * 1e-9])
    return P

def off(p, v): return v - p['Q'] @ (p['Q'].T @ v)

def fit(P, cols, us=None):
    """cols(p) -> columns in units of the reading; first is the one wanted. A common level is always added."""
    A = np.concatenate([off(p, p['f'][:, None] * np.c_[cols(p), np.ones(len(p['f']))]) for p in P])
    U = np.concatenate([p['u'] for p in P]) if us is None else us
    return np.linalg.lstsq(A, U, rcond=None)[0], A

def redraw(P, cols, key, rng, nb):
    ids = np.unique(np.concatenate([p['q'][key].values for p in P])); nc = len(ids); out = []
    B = [(np.c_[p['f'][:, None] * np.c_[cols(p), np.ones(len(p['f']))], p['N']], np.searchsorted(ids, p['q'][key].values)) for p in P]
    k = B[0][0].shape[1] - P[0]['N'].shape[1]
    for _ in range(nb):
        w = np.bincount(rng.integers(0, nc, nc), minlength=nc).astype(float); G = np.zeros((k, k)); h = np.zeros(k)
        for (A, c), p in zip(B, P):
            M = (A * w[c][:, None]).T; H = M @ A; t = M @ p['u']; Z = np.linalg.pinv(H[k:, k:], rcond=1e-10, hermitian=True)
            G += H[:k, :k] - H[:k, k:] @ Z @ H[k:, :k]; h += t[:k] - H[:k, k:] @ Z @ t[k:]
        out.append(np.linalg.solve(G, h))
    return np.array(out)

def xy(p): return np.c_[p['q'].x.values, p['q'].y.values]

def errors(P, cols, M, rng, nb=200, nt=200, ns=200, Dcol='Dm', turned=None, k=1):
    """b and its four errors: cubes 40, cubes 80, misses dealt again, the map turned."""
    b, A = fit(P, cols); H = np.linalg.pinv(A); c4, c8 = (redraw(P, cols, c, rng, nb)[:, :k] for c in ('c40', 'c80'))
    sh = np.array([H[:k] @ np.concatenate([shuffle(p['u'], p['g'], rng) for p in P]) for _ in range(ns)])
    tu = []
    for R in turns(nt, rng):
        old = [p['q'] for p in P]
        for p in P:
            v = speeds(M, p['q'], Dcol, R); q = p['q'].copy(); q['x'] = (v ** 2).sum(1); q[['vx', 'vy', 'vz']] = v
            q['xr'] = (v * q[['nx', 'ny', 'nz']].values).sum(1) ** 2; q['xt'] = q.x - q.xr; p['q'] = q
        tu.append(fit(P, cols)[0][:k])
        for p, o in zip(P, old): p['q'] = o
    tu = np.array(tu); return b, np.array([c4.std(0), c8.std(0), sh.std(0), tu.std(0)]), tu

def put_speed(d, M, Dcol='Dm'):
    d = d.copy(); v = speeds(M, d, Dcol); d['x'] = (v ** 2).sum(1); d[['vx', 'vy', 'vz']] = v
    d['xr'] = (v * d[['nx', 'ny', 'nz']].values).sum(1) ** 2; d['xt'] = d.x - d.xr; return d

def word(b, es):
    e = np.hypot(es, FLOOR); lo, hi = (b - 2 * e) / .8, (b + 2 * e) / .8; pc = lambda v: 100 * (10 ** v - 1)
    w = 'IT KNOWS ITS SPEED' if abs(b) >= 3 * e else 'IT DOES NOT, BELOW 10 PER CENT' if abs(b) <= 2 * e and pc(lo) > -10 and pc(hi) < 10 else 'CANNOT TELL'
    return w, e, pc(lo), pc(hi), pc((b + 3 * e) / .8), 'SHUT' if pc((b + 3 * e) / .8) < 11 else 'OPEN'
