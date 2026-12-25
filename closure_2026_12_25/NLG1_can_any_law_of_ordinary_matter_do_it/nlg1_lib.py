"""NLG1 tools: bodies, the pair rules of the two classes, the best law at all, and the chance. See FROZEN_CRITERIA.md."""
import csv, os, re
import numpy as np
from scipy.optimize import nnls, minimize
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
DW = os.path.join(ROOT, '_external_data/sdr1/lvdb_dwarf_mw.csv')
GP = os.path.join(ROOT, 'real_research/data/globular_clusters/baumgardt_gc_parameters.tsv')
GV = os.path.join(ROOT, 'real_research/data/globular_clusters/baumgardt_gc_veldisp_profiles.tsv')
ML = 2.0
ROOM = (0.3, 0.1, 0.05)      # dex in mass, size, distance
FLOOR = 0.10
BACK = [0]                   # how often the solver's fallback was used
OUT = ('lmc', 'smc', 'sagittarius_1')

def first(t):
    return float(re.match(r'\s*([-+0-9.]+)', t).group(1))
def mass(t):
    m = re.match(r'\s*([0-9.]+)\s*\+-\s*([0-9.]+)\s*\S*\s*10(\d+)', t)
    return float(m.group(1))*10**int(m.group(3))

def clusters(speeds=True):
    prof = {}
    for ln in open(GV, encoding='utf-8'):
        if ln.startswith('#') or ln.startswith('ClusterName'): continue
        p = ln.rstrip('\n').split('\t')
        if p[-1].strip() != 'RV': continue
        prof.setdefault(p[0].strip(), []).append([float(x) for x in p[1:6]])
    out = []
    for ln in open(GP, encoding='utf-8'):
        if ln.startswith('#') or ln.startswith('ClusterName'): continue
        p = ln.rstrip('\n').split('\t')
        full = p[0].strip(); nm = re.split(r'\s{2,}', full)[0]
        q = prof.get(full) or prof.get(nm) or prof.get({'Sagittarius II': 'Sgr 2'}.get(nm))
        if q is None: continue
        q = np.array(q); n = q[:, 1].sum()
        if n < 15: continue
        try: L = mass(p[7])/first(p[9])
        except Exception: continue
        d = dict(name=nm, kind='c', M=ML*L, r=first(p[11]), R=first(p[4]), n=int(n), MV=4.83-2.5*np.log10(L))
        if speeds:
            w = q[:, 1]/n; s2 = (w*q[:, 2]**2).sum(); s = np.sqrt(s2)
            up = np.sqrt(((w*q[:, 2]*q[:, 3])**2).sum())/s
            lo = np.sqrt(((w*q[:, 2]*q[:, 4])**2).sum())/s
            d.update(s=s, up=up, lo=lo)
        out.append(d)
    return out, sorted(k for k in prof if k not in [o['name'] for o in out])

def dwarfs(speeds=True):
    out = []
    for x in csv.DictReader(open(DW, encoding='utf-8')):
        if x['confirmed_galaxy'] != '1' or x['confirmed_real'] != '1' or x['key'] in OUT: continue
        if not x['vlos_sigma'] or x['vlos_sigma_ul']: continue
        MV = float(x['M_V']); el = float(x['ellipticity'] or 0)
        d = dict(name=x['key'], kind='d', M=ML*10**(-0.4*(MV-4.83)), r=float(x['rhalf_physical'])*np.sqrt(1-el),
                 R=float(x['distance_gc']), MV=MV, n=0)
        if speeds:
            s = float(x['vlos_sigma']); up = float(x['vlos_sigma_ep'] or 0); lo = float(x['vlos_sigma_em'] or 0)
            d.update(s=s, up=up or lo, lo=lo or up)
        out.append(d)
    return out

def arrays(B):
    M, r, R = (np.log(np.array([b[k] for b in B])) for k in ('M', 'r', 'R'))
    dw = np.array([b['kind'] == 'd' for b in B])
    return M, r, R, dw
def errs(B):
    e = []
    for b in B:                      # the side facing the law, in ln
        a = -np.log(max(1-b['lo']/b['s'], 0.02)) if b['kind'] == 'd' else np.log(1+b['up']/b['s'])
        e.append(np.hypot(a, FLOOR))
    return np.array(e)

def bound(M, r, R, cls, room=ROOM):
    """b[i,j]: the most ln S_i may stand above ln S_j."""
    f = (lambda x: np.maximum(x, 0)) if cls == 1 else np.abs
    b = 0.5*(f(M[:, None]-M[None]) + f(r[None]-r[:, None]) + f(R[:, None]-R[None]))
    return b + 0.5*np.log(10)*sum(room)

def best(y, e, b, start=None):
    """least chi-square s with s_i - s_j <= b_ij; pairs are added as they are broken (Lawson-Hanson LDP by NNLS)."""
    n = len(y); s = y.copy(); P = set() if start is None else set(start); chi = 0.
    for it in range(200):
        d = s[:, None]-s[None]-b; np.fill_diagonal(d, -1)
        bad = np.argwhere(d > 1e-6)
        new = [(int(i), int(j)) for i, j in bad if (int(i), int(j)) not in P]
        if not new and (it > 0 or not P): break
        if len(new) > 400:
            new = sorted(new, key=lambda t: -d[t])[:400]
        P |= set(new); pl = sorted(P)
        I = np.array([p[0] for p in pl]); J = np.array([p[1] for p in pl]); k = np.arange(len(pl))
        G = np.zeros((len(pl), n)); G[k, I] -= e[I]; G[k, J] += e[J]
        h = -(b[I, J]-(y[I]-y[J]))
        E = np.vstack([G.T, h]); f = np.zeros(n+1); f[-1] = 1
        try:
            u, _ = nnls(E, f, maxiter=20*len(pl)+500)
            rr = E@u-f; x = -rr[:n]/rr[n]
        except RuntimeError:              # rare: the active set goes round in circles; the dual by L-BFGS instead
            def dual(v):
                z = G.T@v; return 0.5*z@z-v@h, G@z-h
            u = minimize(dual, np.zeros(len(pl)), jac=True, method='L-BFGS-B', bounds=[(0, None)]*len(pl),
                         options=dict(maxiter=20000, maxfun=40000, ftol=1e-14, gtol=1e-8)).x
            x = G.T@u; BACK[0] += 1
        s = y+e*x; chi = float((x**2).sum())
        act = {pl[q] for q in np.nonzero(u > 0)[0]}
        P = act | set(new) if len(P) > 1500 else P
    return s, chi

def T(y, e, b, dw):
    s, a = best(y, e, b); t = a
    for g in (dw, ~dw):
        if g.sum() > 1: t -= best(y[g], e[g], b[np.ix_(g, g)])[1]
    return t, a, s

def chance(y, e, b, dw, n=1000, seed=1, stop=None):
    t, a, s = T(y, e, b, dw)
    if t <= 1e-9: return t, a, s, 1.0, np.zeros(1)
    rg = np.random.default_rng(seed); m = []
    for k in range(n):
        m.append(T(s+e*rg.standard_normal(len(y)), e, b, dw)[0])
        if stop and np.sum(np.array(m) >= t) >= stop: break
    m = np.array(m)
    return t, a, s, (np.sum(m >= t)+1)/(len(m)+1), m

# ---- true laws for the controls ----
G = 4.30091e-3                       # pc (km/s)^2 / Msun
PCMS2 = 1e6/3.0857e16                # (km/s)^2/pc -> m/s^2
def nus():
    return {'simple': lambda y: 0.5+np.sqrt(0.25+1/y),
            'standard': lambda y: np.sqrt(0.5+np.sqrt(0.25+1/y**2)),
            'rar': lambda y: 1/(-np.expm1(-np.sqrt(y))),
            'sharp4': lambda y: (0.5+np.sqrt(0.25+y**-4.))**0.25,
            'mls2': lambda y: (-np.expm1(-y))**-0.5}
def speed(M, r, R, nu, a0, outside=True, V=190.):
    """whole-body spread along the line of sight of a Plummer ball by the virial sum, QUMOND with an outside pull."""
    M, r, R = (np.atleast_1d(np.asarray(v, float)) for v in (M, r, R))
    u = (np.arange(400)+0.5)/400; q = u**(1/3.); x = q/np.sqrt(1-q*q)      # equal-mass shells
    rad = r[:, None]*x[None]; gN = G*M[:, None]*u[None]/rad**2*PCMS2
    if nu is None: g = gN
    else:
        ge = V*V/(R*1e3)*PCMS2; lo = np.full(len(ge), -8.); hi = np.full(len(ge), 5.)
        for _ in range(60):
            c = 0.5*(lo+hi); y = 10**c; big = y*nu(y)*a0 > ge; hi = np.where(big, c, hi); lo = np.where(big, lo, c)
        ye = 10**(0.5*(lo+hi))*(1 if outside else 0)
        y = np.sqrt((gN/a0)**2+ye[:, None]**2); g = gN*nu(y)
    return np.sqrt((rad*g/PCMS2).mean(1)/3)
