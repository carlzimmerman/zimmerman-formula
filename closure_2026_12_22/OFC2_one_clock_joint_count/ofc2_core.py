"""OFC2 core: one clock, cold density = 1e15 Msun/Mpc^3 x (depth/P)^n, in galaxies, between galaxies and in clusters. See FROZEN_CRITERIA.md, DEPARTURES.md.
Units kpc, Msun, km/s; P in (km/s)^2; mu in per Mpc. Loaders, the law, cold mass and draws are OFC1's (imported, unchanged).
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
sys.path.insert(0, os.path.join(UP, "OFC1_clock_in_clusters"))
import numpy as np
from ofc1_core import G, A0, X, L, DL, I30, NAMES, load, cold, draws, integrals, at, law, law_inv
END = "information only; adopts nothing; changes no gate word"
FT = ("canonical", "alt"); NS = (0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0); RHO = 1e6                    # 1e15 per Mpc^3 in Msun/kpc^3
K1 = 4*np.pi*G*RHO; mu_of = lambda P: 1e3*np.sqrt(K1/P); P_of = lambda mu: K1/(mu/1e3)**2             # n = 1
PG = np.sort(np.concatenate([np.geomspace(2e5, 5e8, 396), P_of(np.array([1, 1.5, 1.89, 1.98, 2, 2.28, 2.5, 2.58, 3, 3.5, 4.2, 5, 6.3, 8, 10]))]))
R3 = lambda M: 52.7*(M/1e10)**(1/3); DIST = np.array([75., 150., 275., 425.])

# ---- a galaxy, and its neighbourhood: shooting outward, fourth-order steps in ln r, bisection on the depth; the slow loops are in ofc2_fast.c
def _lib():
    import ctypes, hashlib, subprocess, tempfile
    p = os.path.join(HERE, "ofc2_fast.c"); o = os.path.join(tempfile.gettempdir(), "ofc2_"+hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]+".so")
    if not os.path.exists(o): subprocess.run(["cc", "-O2", "-shared", "-fPIC", "-o", o+f".{os.getpid()}", p, "-lm"], check=True); os.replace(o+f".{os.getpid()}", o)
    return ctypes.CDLL(o), ctypes
C_, ct = _lib(); _d = lambda a: np.ascontiguousarray(a, float); _p = lambda a: a.ctypes.data_as(ct.POINTER(ct.c_int if a.dtype == np.int32 else ct.c_double)); _i = lambda a: np.ascontiguousarray(a, np.int32); F_ = ct.c_double
def shoot(kind, M, a0, n, P, want):
    """kind 'own': the clock stands inside R_3 round M and its charge is felt; 'push': the charge the law hangs on M inside R_3 is given, the clock answers everywhere (CLF2's full equation).
    want: radii; returns the pull (own) or the clock's pull h (push) there, (radius, case). n, P, a0 arrays."""
    n, P, a0 = map(_d, np.broadcast_arrays(*map(np.atleast_1d, (n, P, a0)))); w = _d(want); o = np.zeros((len(P), len(w))); C_.shoot(int(kind == 'own'), F_(G*M), F_(R3(M)), len(P), _p(a0), _p(n), _p(P), F_(K1), len(w), _p(w), _p(o)); return o.T
def extra_pull(M, a0, n, P, x):
    """pull over the law's, less one, at x R_3"""
    r = np.atleast_1d(x)*R3(M); return shoot('own', M, a0, n, P, r)/law(G*M/r[:, None]**2, np.atleast_1d(a0))-1
def left_over(M, a0, n, P, d=DIST):
    """the clock's push at d over the push of a clock that does not answer"""
    r = d[:, None]; g = law(G*M/r**2, np.atleast_1d(a0)); H = np.where(r < R3(M), r*r*g-G*M, (R3(M)**2*law(G*M/R3(M)**2, np.atleast_1d(a0))-G*M)); y = H/(r*r*a0); return shoot('push', M, a0, n, P, d)/(a0*y/(1-y))
YUK = lambda mu, d: (1+mu*d/1e3)*np.exp(-mu*d/1e3)

def mapping():
    """for every footing, n and P on PG: the mu of the n = 1 clock that is as strong (extra pull at R_3/2, at R_3) or as little screened (four distances, outer two) at 1e11 Msun"""
    p = np.geomspace(2e5, 5e8, 40); q = np.geomspace(2e4, 5e9, 60); o = {}
    for f in FT:
        n = np.concatenate([np.ones(60)]+[np.full(40, m) for m in NS if m != 1]); P = np.concatenate([q]+[p]*6); a = np.full(len(P), A0[f])
        e = extra_pull(1e11, a, n, P, np.array([.5, 1.]))
        for m in NS:                                                          # no solution = the clock is stronger than the program can carry (mu above 20): strongest; the reading error of 4e-5 at the weak end taken off
            k = n == m; v = np.where(e[:, k] < -.5, 1e3, e[:, k]); v = v-v[:, -1:]+1e-7*(np.arange(k.sum())[::-1]+1); e[:, k] = np.maximum.accumulate(v[:, ::-1], 1)[:, ::-1]
        l = left_over(1e11, a, n, P); S = {'half': np.log(np.maximum(e[0], 1e-12)), 'edge': np.log(np.maximum(e[1], 1e-12)), 'four': l.mean(0), 'outer': l[2:].mean(0)}
        for k, v in S.items():
            y = v[:60]; s = np.argsort(y)
            for i, m in enumerate([m for m in NS if m != 1]): w = np.interp(v[60+40*i:100+40*i], y[s], np.log(mu_of(q))[s]); o[f, m, k] = np.exp(np.interp(np.log(PG), np.log(p), w))
            o[f, 1.0, k] = mu_of(PG)
        o[f, 'raw'] = dict(n=n, P=P, e=e, l=l)
    return o

# ---- clusters
_t, _w = np.polynomial.legendre.leggauss(16); _t, _w = .5*(_t+1), .5*_w; _u, _v = np.polynomial.legendre.leggauss(12); _u, _v = 50*(_u+1), 50*_v    # 0 to 1; 0 to 100 kpc
def _place(r):
    r = np.asarray(r, float); u = (np.log(np.maximum(r, X[0]))-L[0])/DL; i = np.clip(u.astype(int), 0, len(X)-2); return _i(i), _d(np.where(r < X[0], -r/X[0], np.maximum(u-i, 0)))
def tables(g, Mc, n, R500, R200, low=None):
    """on 45 edges R from 150 kpc to R200, every draw: ln P(R), D(R), E(R) with R500 and with R200 as outer radius. low: another cold mass inside 100 kpc"""
    R = np.geomspace(150., R200*.99999, 45); Ph = _d(integrals(g)[0]); s = R[:, None]*(1-_t**2); nd = len(Ph); I = np.zeros((nd, 45)); Ic = I.copy(); iR, wR = _place(R); a, b = _place(s); iu, wu = _place(_u)
    C_.integ(nd, len(X), _p(Ph), F_(n), 45, _p(iR), _p(wR), 16, _p(a), _p(b), _p(_d(s**2*(2*R[:, None]*_t*_w))), 12, _p(iu), _p(wu), _p(_d(_u**2*_v)), _p(I), _p(Ic)); m = Mc[:, iR]*(1-wR)+Mc[:, iR+1]*wR; c = at(Mc, 100.) if low is None else low
    with np.errstate(all='ignore'):
        lp = (np.log(4*np.pi*RHO*I)-np.log(m))/n; D = np.log(c)[:, None]-np.log(Ic)-np.log(m)+np.log(I); D = np.where(c[:, None] > 0, D, -5.)
        E = [np.where(R < r, np.where(at(Mc, r)[:, None] > 0, np.log(at(Mc, r)[:, None])-np.log(m), 0), 0) for r in (R500, R200*.99999)]
    lp = np.where(m > 0, lp, np.nan); return R, lp, D, E[0], E[1]
def A_at(T, lP, outer=0):
    """A at the edge whose own P is the asked one (ln P: one number); several such edges: the smallest A; none: the end of the range whose P is nearer. Returns A, R"""
    R, lp, D, E = T[0], T[1], T[2], T[3+outer]; lR = np.log(R); x = lp-lP; s = x[:, :-1]*x[:, 1:] <= 0
    with np.errstate(all='ignore'): t = np.where(s, x[:, :-1]/(x[:, :-1]-x[:, 1:]), 0)
    t = np.where(np.isfinite(t), t, 0); f = lambda Y: Y[:, :-1]*(1-t)+Y[:, 1:]*t
    with np.errstate(all='ignore'): a = np.where(s, np.maximum(np.maximum(f(D), f(E)), 0), np.inf)
    j = np.argmin(a, 1); k = np.arange(len(a)); out = a[k, j]; r = np.exp(lR[j]+t[k, j]*(lR[1]-lR[0])); ok = np.isfinite(lp); none = ~np.isfinite(out)
    if none.any():
        i0 = np.argmax(ok, 1); i1 = len(R)-1-np.argmax(ok[:, ::-1], 1); e = np.where(abs(np.nan_to_num(x[k, i0], nan=1e9)) <= abs(np.nan_to_num(x[k, i1], nan=1e9)), i0, i1); out = np.where(none, np.maximum(np.maximum(D[k, e], E[k, e]), 0), out); r = np.where(none, R[e], r)
    return out, r
def planted_many(C, a0, n, P, ic, psi0):
    """OFC1's planted halo, many at once: ic = cluster number, n, P, psi0 arrays. Returns the mass a Newtonian observer reads on X, the edge, the cold mass"""
    b = np.log(np.array([C[k]['gas']+C[k]['star'] for k in NAMES])); ns = len(X)-1-I30; lf = L[I30]+np.arange(4*ns+1)*DL/4; lb = _d([np.interp(lf, L, y) for y in b]); N = len(P); m = np.zeros((N, ns+1)); e = np.zeros(N)
    C_.planted(N, _p(_i(ic)), _p(_d(n*np.ones(N))), _p(_d(P)), _p(_d(psi0)), F_(a0), F_(G), F_(RHO), F_(L[I30]), F_(DL), ns, _p(lb), _p(m), _p(e))
    Mc = np.concatenate([m[:, :1]*(X[:I30]/X[I30])**3, m], 1); return law(G*(np.exp(b)[ic]+Mc)/X**2, a0)*X**2/G, e, Mc
def plant(C, a0, n, Ps, target):
    """for each cluster and each P: central depth so that the cold mass inside R500 is the target; the nearest if out of reach. Returns M (cl, P, X), edge, mass over target"""
    nc, nP = len(NAMES), len(Ps); ic = np.repeat(np.arange(nc), nP); PP = np.tile(Ps, nc); lo = np.full(nc*nP, np.log(2e5)); hi = np.full(nc*nP, np.log(1e8)); tg = target[ic]; R5 = np.array([C[k]['R500'] for k in NAMES])[ic]; j5 = ((np.log(R5)-L[0])/DL).astype(int); w5 = (np.log(R5)-L[0])/DL-j5; al = np.arange(nc*nP)
    def val(lp, K):
        M, e, Mc = planted_many(C, a0, n, np.repeat(PP, K), np.repeat(ic, K), np.exp(lp.ravel())); a = np.repeat(al, K); q = np.arange(len(a)); y = Mc[q, j5[a]]*(1-w5[a])+Mc[q, j5[a]+1]*w5[a]
        with np.errstate(all='ignore'): return np.nan_to_num(np.log(y/tg[a]).reshape(-1, K), nan=9., posinf=9., neginf=-99.), M, e
    for _ in range(4):
        t = lo[:, None]+(hi-lo)[:, None]*np.linspace(0, 1, 13); v, _, _ = val(t, 13); c = v[:, :-1]*v[:, 1:] <= 0; j = np.where(c.any(1), np.argmax(c, 1), np.clip(np.argmin(abs(v), 1), 1, 11)); lo, hi = np.where(c.any(1), t[al, j], t[al, j-1]), t[al, j+1]
    v, M, e = val((.5*(lo+hi))[:, None], 1); return M.reshape(nc, nP, -1), e.reshape(nc, nP), np.exp(v[:, 0]).reshape(nc, nP)
SEED = 20261222; NODES = {n: np.geomspace(5e5, 1e8, 12) for n in NS}
def cold_target(C, a0): return np.array([float(at(cold(C[k], a0)[1], C[k]['R500'])[0]) for k in NAMES])
def null(C, a0, n, nd=300):
    """per cluster: mean and spread of A for planted standing halos of the same n and P, OFC1's errors laid on; two readings of the errors along the radius, the larger mean and the larger spread kept.
    Only halos that reach the measured cold mass to 1 per cent and end between 150 kpc and R200; between nodes straight in ln P, beyond them held. outer 0: E to R500; 1: to R200"""
    Ps = NODES[n]; M, e, q = plant(C, a0, n, Ps, cold_target(C, a0)); R2 = np.array([C[k]['R200'] for k in NAMES])[:, None]; ok = (abs(q-1) < .01) & (e > 150) & (e < R2); off = np.full((2, 12, len(Ps)), np.nan); sd = off.copy(); clean = off[0].copy()
    for i, k in enumerate(NAMES):
        for j in np.where(ok[i])[0]:
            d = dict(C[k], M=M[i, j]); clean[i, j] = A_at(tables(*cold(d, a0), n, d['R500'], d['R200']), math.log(Ps[j]))[0][0]; r = [[A_at(T, math.log(Ps[j]), o)[0] for o in (0, 1)] for T in (tables(*cold(d, a0, *draws(d, np.random.default_rng([SEED, i, z]), nd, mode)), n, d['R500'], d['R200']) for z, mode in enumerate(('smooth', 'common')))]
            for o in (0, 1): off[o, i, j] = max(r[0][o].mean(), r[1][o].mean()); sd[o, i, j] = max(r[0][o].std(), r[1][o].std())
    lp = np.log(Ps); full = lambda Y: np.array([np.interp(np.log(PG), lp[g], y[g]) if (g := np.isfinite(y)).any() else np.full(len(PG), np.nan) for y in Y]); F = [[full(Z[o]) for o in (0, 1)] for Z in (off, sd)]
    for Z in F:
        for o in (0, 1): b = ~np.isfinite(Z[o][:, 0]); Z[o][b] = np.nanmean(Z[o], 0) if (~b).any() else np.nan
    return dict(off=F[0], sd=F[1], ok=ok, edge=e, clean=clean, node_off=off[0], node_sd=sd[0])
def A_grid(c, a0, n, dr=(), outer=0, low=False):
    """A and edge on PG for one cluster, every draw: arrays (P, draw)"""
    g, Mc = cold(c, a0, *dr); lo = 1e4*law_inv(at(g, 100.)*.8, a0)/G-at(c['gas'], 100.)-at(c['star'], 100.) if low else None; T = tables(g, Mc, n, c['R500'], c['R200'], lo); q = [A_at(T, lp, outer) for lp in np.log(PG)]; return np.array([a for a, _ in q]), np.array([b for _, b in q])
def row_C(CC, a0, n, N, common=.2, outer=0, low=False, drop=()):
    """C on PG, mean A less offset, its error, and A and edge per cluster"""
    A = np.zeros((12, len(PG))); R = A.copy(); keep = [i for i, k in enumerate(NAMES) if k not in drop]
    for i, k in enumerate(NAMES):
        a, r = A_grid(CC[k], a0, n, (), outer, low); A[i], R[i] = a[:, 0], r[:, 0]
    m = (A-N['off'][outer])[keep].mean(0); e = np.sqrt((N['sd'][outer][keep]**2).sum(0)/len(keep)**2+common**2); return np.maximum(m/e, 0)**2, m, e, A, R

# ---- the two tables against mu, straight between graded values, held beyond the last
def curves_table():
    S = json.load(open(os.path.join(UP, "OPR6_heavy_galaxy_halo", "opr6_sparc.json"))); o = {}
    for f in FT: m = np.array([0.]+[float(k) for k in S[f]]); T = np.array([0.]+[(1-2*v['A'])/v['s']**2 for v in S[f].values()]); o[f] = (m, T-T.min())
    return o
AL, SA = .876, .127; ROWS = ("main", "z < 0.10", "third 0.6 dex", "|dv| < 1500", "DESI redshifts only", "held 3", "lag 0.5 Gyr", "back first", "halos times alpha")
def pairs_counts():
    """WGH1's scorer for every row, draw and mu: squared count S^2, and the same row's S^2 without any push. arrays (mu, draw, row)"""
    z = np.load(os.path.join(REPO, "_external_data", "wgh1", "score.npz")); D, p = z["D"], np.log(z["p"]); lp = p-p[:, :, :1]; J = json.load(open(os.path.join(HERE, "ofc2_pairs_runs.json"))); a, s = .5*math.log(AL), .5*SA/AL; MU = (0, .5, .76, .95, 2, 3.5, 6.3, 10); FR = ("main", "held 3", "lag 0.5 Gyr", "back first"); o = {}
    def score(x, e, q): e2 = e**2+.05**2; y = x-q; A = ((y/e2).sum()+a/s**2)/((1/e2).sum()+1/s**2); return ((y-A)**2/e2).sum()+((A-a)/s)**2
    for i, f in enumerate(FT):
        S = np.full((len(MU), 13, 9), np.nan); B = np.zeros((13, 9))
        for k in range(13):
            for r in range(9): d = D[r if r < 5 else 0, k]; B[k, r] = score(d[0], d[1], np.zeros(4))
            for t, m in enumerate(MU):
                q = [lp[i, j, t+1, k] if t < 6 else np.array(J[f"{f}|{n}|{m}"][k]) for j, n in enumerate(FR)]
                for r in range(5): S[t, k, r] = score(D[r, k, 0], D[r, k, 1], q[0])
                for j in (1, 2, 3): S[t, k, 4+j] = score(D[0, k, 0], D[0, k, 1], q[j])
                if m in (3.5, 6.3, 10): S[t, k, 8] = score(D[0, k, 0], D[0, k, 1], np.array(J[f"{f}|halos times alpha|{m}"][k]))
        o[f] = (np.array(MU, float), S, B)
    return o
def weakest(S2):
    """WGH1's rule on squared counts (mu, draw, row): smallest over rows, then the smaller of the published draw and the mean of the other twelve (mean of the roots)"""
    w = np.sqrt(np.maximum(np.nanmin(S2, 2), 0)); return np.minimum(w[:, 0], w[:, 1:].mean(1))**2
def pairs_table(subtract=True): return {f: (m, weakest(S-B if subtract else S)) for f, (m, S, B) in pairs_counts().items()}
read = lambda T, mu: np.interp(mu, *T)
word = lambda x: 'SHUT' if x >= 5 else 'WINDOW' if x < 3 else 'CANNOT TELL'
