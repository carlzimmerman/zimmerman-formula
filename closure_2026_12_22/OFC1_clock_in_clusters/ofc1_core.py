#!/usr/bin/env python3
"""OFC1 core: loaders, the law, the cold mass, P1 and P2. See FROZEN_CRITERIA.md and DEPARTURES.md.
Units: kpc, Msun, km/s. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt never pooled.
information only; adopts nothing; changes no gate word"""
import json, os, re
import numpy as np
from astropy.io import fits
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.signal import savgol_filter

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
DATA = os.path.join(ROOT, 'real_research', 'data'); XC = os.path.join(DATA, 'xcop')
KPC = 3.0857e19; G = 6.674e-11*1.989e30/KPC/1e6
A0 = {'canonical': 9.3603e-11*KPC/1e6, 'alt': 1.1312e-10*KPC/1e6}
STARS = ['A1795', 'A2029', 'A2142', 'A2319', 'A644', 'A85', 'ZW1215']
NAMES = STARS + ['A1644', 'A2255', 'A3158', 'A3266', 'RXC1825']
MERGERS = ('MACS0416', 'MACS0647', 'MACS0717', 'MACS1149')
WINDOW = {'canonical': (2.28, 3.52), 'alt': (2.58, 3.35)}
END = 'information only; adopts nothing; changes no gate word'
DL = 0.01; L = np.arange(np.log(5.), np.log(3600.), DL); X = np.exp(L); X3 = X**3   # common radius grid, kpc
NDRAW = 1000; ELL = np.log(2.)       # number of draws; length in ln r over which the errors stay alike
HALF = 40; SG = 2*HALF+1             # local fit: a factor 1.5 in radius each side

def law_inv(g, a0): return g*g/(a0+g)                      # Newton's pull of all matter from the measured pull
def law(gn, a0): return 0.5*gn+np.sqrt(0.25*gn*gn+a0*gn)
def llin(r, m, x, hi='flat'):
    """log-log interpolation; below the table the first slope, above it held ('flat') or the last slope ('slope')"""
    lr, lm, lx = np.log(r), np.log(m), np.log(x); y = np.interp(lx, lr, lm)
    y = np.where(lx < lr[0], lm[0]+(lm[1]-lm[0])/(lr[1]-lr[0])*(lx-lr[0]), y)
    if hi == 'slope':
        k = -6; y = np.where(lx > lr[-1], lm[-1]+(lm[-1]-lm[k])/(lr[-1]-lr[k])*(lx-lr[-1]), y)
    return np.exp(y)
def spl(r, m, x):
    lr = np.log(r); f = CubicSpline(lr, np.log(m)); lx = np.log(x); y = f(np.clip(lx, lr[0], lr[-1]))
    y = y+np.where(lx > lr[-1], f(lr[-1], 1)*(lx-lr[-1]), 0)+np.where(lx < lr[0], f(lr[0], 1)*(lx-lr[0]), 0)
    return np.exp(y)

def load(col='M_FORW', gas_r='json', gas_hi='flat'):
    J = json.load(open(os.path.join(XC, 'xcop_r500_ettori2019.json'))); st = {}
    for n in STARS:
        t = fits.open(os.path.join(XC, n, n+'_mstar.fits'))[2].data; k = np.asarray(t['MSTAR'], float) > 0
        st[n] = llin(np.asarray(t['RADIUS'], float)[k], np.asarray(t['MSTAR'], float)[k], X)
    big = np.max(list(st.values()), axis=0); out = {}
    for n in NAMES:
        h = fits.open(os.path.join(XC, n, n+'_hydro_mass.fits'))[1].data; f = fits.open(os.path.join(XC, n, n+'_fgas_profile.fits'))[1]
        r = np.asarray(h['RADIUS'], float); m = np.asarray(h[col], float); e = np.asarray(h['E'+col], float)
        R5 = J[n]['R500']*1e3; s = f.header['R500'] if gas_r == 'header' else R5
        rg = np.asarray(f.data['RADIUS'], float)*s; mg = np.asarray(f.data['MGAS'], float)
        eg = 0.5*(np.asarray(f.data['MGAS_HI'], float)-np.asarray(f.data['MGAS_LO'], float))/mg
        out[n] = dict(name=n, M=spl(r, m, X), fe=np.interp(L, np.log(r), e/m), gas=llin(rg, mg, X, gas_hi),
                      fg=np.interp(L, np.log(rg), eg), star=st.get(n, big), measured=n in st, R500=R5, R200=J[n]['R200']*1e3,
                      M500=J[n]['M500']*1e14, M200=J[n]['M200']*1e14, rgas=rg[-1],
                      fx=float(np.interp(np.log(R5), np.log(r), np.asarray(h['EM_NFW'], float)/np.asarray(h['M_NFW'], float))))
    return out

_node = np.arange(L[0], L[-1]+0.1, 0.1)
_chol = np.linalg.cholesky(np.exp(-0.5*((_node[:, None]-_node[None])/ELL)**2)+1e-8*np.eye(len(_node)))
def smooth_noise(rng, n):
    """unit normal errors, alike over ELL in ln r"""
    with np.errstate(all='ignore'): z = rng.standard_normal((n, len(_node)))@_chol.T        # this numpy warns falsely in matrix products
    assert np.isfinite(z).all(); i = np.minimum(((L-_node[0])/0.1).astype(int), len(_node)-2); w = (L-_node[i])/0.1
    return z[:, i]*(1-w)+z[:, i+1]*w
def draws(c, rng, n=NDRAW, mode='smooth'):
    """mass, gas and star factors, each (n, grid). mode 'common': one number per cluster for the whole mass profile"""
    zm = smooth_noise(rng, n) if mode == 'smooth' else rng.standard_normal((n, 1)); zg = smooth_noise(rng, n)
    return np.exp(zm*c['fe']), np.exp(zg*c['fg']), np.exp(0.3*rng.standard_normal((n, 1)))

def cold(c, a0, fm=1., fg=1., fs=1., newton=False):
    """measured pull (held inside 30 kpc) and the cold mass; arrays (..., grid)"""
    M = np.atleast_2d(c['M']*fm); g = G*M/X**2; i30 = np.searchsorted(X, 30.); g[:, :i30] = g[:, i30][:, None]
    Mc = X**2*(g if newton else law_inv(g, a0))/G-c['gas']*fg-c['star']*fs
    return g, np.atleast_2d(Mc)
def integrals(g):
    """P(r) = pull summed from 0 to r; J(r) = sum of g s^3/3; so I(r;R) = (P(R)-P(r)) r^3/3 + J(r). Inside the grid g is constant."""
    P = cumulative_simpson(g*X, dx=DL, axis=-1, initial=0)+g[:, :1]*X[0]
    J = cumulative_simpson(g*X3*X/3, dx=DL, axis=-1, initial=0)+g[:, :1]*X[0]**4/12
    return P, J
def at(y, r):
    t = (np.log(r)-L[0])/DL; i = int(t); return y[..., i]*(1-(t-i))+y[..., i+1]*(t-i)

def P1(g, Mc, rc, Rlo, Rhi, core=None):
    """D(R) = ln[Mc(rc)/I(rc;R)] - ln[Mc(R)/I(R;R)] for every R; kindest R; core: replaces Mc(rc).
    Mc(R) <= 0: that R cannot carry a standing halo and is left out. Mc(rc) <= 0: D = -5 (no cold core at all, kind)."""
    P, J = integrals(g); k = (X >= Rlo*0.9999) & (X <= Rhi*1.0001); mc = at(Mc, rc) if core is None else core
    Ic = (P[:, k]-at(P, rc)[:, None])*rc**3/3+at(J, rc)[:, None]; IR = J[:, k]
    with np.errstate(invalid='ignore', divide='ignore'):
        D = np.log(mc)[:, None]-np.log(Ic)-np.log(Mc[:, k])+np.log(IR)
    D = np.where(Mc[:, k] > 0, D, np.inf); D = np.where(mc[:, None] > 0, D, -5.); j = np.argmin(D, axis=1); a = np.arange(len(D))
    with np.errstate(invalid='ignore'): mu = 1e3*np.sqrt(np.maximum(Mc[:, k], 0)*G/IR)            # per Mpc
    # the page: smallest D, not below 0. If D passes through 0 the kindest edge is where it does (nearest to 0); the raw minimum is returned first
    z = np.argmin(np.where(np.isfinite(D) & (D > -5), abs(D), np.inf), axis=1); j2 = np.where(D[a, j] > 0, j, z)
    return D[a, j], X[k][j2], mu[a, j2], D, X[k], mu

def P2(g, Mc, rho0, rmin=45., rmax=2000.):
    """Q = g/|dln rho_c/dr| where the cold density is rho0 (Msun/kpc^3), outermost crossing; nan if none"""
    pos = np.maximum(Mc, 1.); y = np.log(pos); f = [savgol_filter(y, SG, 3, deriv=d, delta=DL, axis=-1) for d in (0, 1, 2)]
    with np.errstate(invalid='ignore', divide='ignore'):
        lr = np.where(f[1] > 0, f[0]+np.log(np.maximum(f[1], 1e-9)/(4*np.pi*X3)), -99.); s = f[1]-3+f[2]/f[1]
    k = np.where((X > rmin) & (X < rmax))[0]; q = np.full(len(y), np.nan); rx = q.copy(); l0 = np.log(rho0)
    for i in range(len(y)):
        a = lr[i, k] >= l0; w = np.where(a[:-1] & ~a[1:])[0]
        if len(w) == 0: continue
        j = k[w[-1]]
        if np.any(Mc[i, j-HALF:j+HALF+2] <= 0): continue
        t = (lr[i, j]-l0)/(lr[i, j]-lr[i, j+1]); si = s[i, j]*(1-t)+s[i, j+1]*t; gi = g[i, j]*(1-t)+g[i, j+1]*t
        if si < -0.05: rx[i] = np.exp(L[j]+t*DL); q[i] = gi*rx[i]/-si
    return q, rx
def slope(lx, ly):
    """plain straight line through the clusters, row by row; rows with fewer than 7 clusters give nan"""
    lx = np.atleast_2d(lx)*np.ones_like(np.atleast_2d(ly)); ly = np.atleast_2d(ly); w = np.isfinite(ly); n = w.sum(1)
    x = np.where(w, lx, 0); y = np.where(w, ly, 0); mx = x.sum(1)/n; my = y.sum(1)/n
    dx = np.where(w, lx-mx[:, None], 0); dy = np.where(w, y-my[:, None], 0)
    return np.where(n >= 7, (dx*dy).sum(1)/(dx*dx).sum(1), np.nan)
def half68(x):
    x = x[np.isfinite(x)]; return 0.5*(np.percentile(x, 84.135)-np.percentile(x, 15.865))

# ---- planted halos
I30 = int(np.searchsorted(X, 30.))
def planted(c, a0, f, psi0):
    """solve psi' = -g, M_c' = 4 pi r^2 f(psi) outward with the cluster's own gas and stars, law on, for many psi(0) at once.
    Fourth-order steps of half the grid's width. Inside 30 kpc the pull is one constant, as in the program (found by iteration).
    Returns the mass a Newtonian observer reads, G M/r^2 = g, on X, and the edges."""
    p0 = np.atleast_1d(np.asarray(psi0, float)); lb = np.log(c['gas']+c['star']); r30 = X[I30]; h = DL/2
    Mb30 = np.exp(lb[I30]); g30 = law(G*Mb30/r30**2, a0)*np.ones_like(p0); s = np.linspace(0, r30, 121)
    for _ in range(200):
        y = f(np.maximum(p0[:, None]-g30[:, None]*s, 0))*4*np.pi*s**2; m30 = cumulative_simpson(y, x=s, axis=1, initial=0)[:, -1]
        new = law(G*(Mb30+m30)/r30**2, a0)
        if np.max(abs(new/g30-1)) < 1e-10: break
        g30 = 0.5*(new+g30)
    psi, m = p0-g30*r30, m30.copy(); Mc = np.zeros((len(p0), len(X))); edge = np.full(len(p0), np.nan); Mc[:, :I30] = m30[:, None]*(X[:I30]/r30)**3; Mc[:, I30] = m
    n = 2*(len(X)-1-I30); lf = L[I30]+np.arange(2*n+1)*h/2; Mb = np.exp(np.interp(lf, L, lb)); rr = np.exp(lf)
    def rhs(k, u, v): r = rr[k]; return -law(G*(Mb[k]+v)/r**2, a0)*r, 4*np.pi*r**3*f(np.maximum(u, 0))
    for i in range(n):
        k = 2*i; a1, b1 = rhs(k, psi, m); a2, b2 = rhs(k+1, psi+h/2*a1, m+h/2*b1); a3, b3 = rhs(k+1, psi+h/2*a2, m+h/2*b2); a4, b4 = rhs(k+2, psi+h*a3, m+h*b3)
        q = psi+h/6*(a1+2*a2+2*a3+a4); w = (psi > 0) & (q <= 0); edge = np.where(w, np.exp(lf[k]+np.where(w, h*psi/np.where(w, psi-q, 1), 0)), edge)
        psi, m = q, m+h/6*(b1+2*b2+2*b3+b4)
        if i % 2: Mc[:, I30+(i+1)//2] = m
    return law(G*(c['gas']+c['star']+Mc)/X**2, a0)*X**2/G, edge
def plant_to_mass(c, a0, f, Rm, Mt):
    """psi(0) chosen so that the mass read inside Rm is Mt; the nearest if the function cannot reach it"""
    lo, hi = np.log(3e5), np.log(6e7)
    for _ in range(3):
        t = np.linspace(lo, hi, 25); v = np.log(at(planted(c, a0, f, np.exp(t))[0], Rm)/Mt); w = np.where(v[:-1]*v[1:] <= 0)[0]
        j = w[0] if len(w) else int(np.clip(np.argmin(abs(v)), 1, 23)); lo, hi = (t[j], t[j+1]) if len(w) else (t[j-1], t[j+1])
    lp = 0.5*(lo+hi); M, e = planted(c, a0, f, np.exp(lp)); d = dict(c); d['M'] = M[0]; return d, float(e[0]), float(np.exp(lp))
def quad(mu): return lambda p: (mu/1e3)**2*p/(4*np.pi*G)
SIG2, RHO1 = 1.05e6, 5e3                           # the shared other function: rho = RHO1 (exp(psi/SIG2) - 1), Msun/kpc^3
king = lambda p: RHO1*np.expm1(np.minimum(p/SIG2, 60.))
def king_set(C, a0):
    """one halo of that function round the gas and stars of every real cluster, central density 5e6 to 4e7 Msun/kpc^3, deeper for heavier"""
    o = sorted(C, key=lambda n: C[n]['M500']); P, E = {}, {}
    for n, d in zip(o, np.geomspace(5e6, 4e7, len(o))):
        M, e = planted(C[n], a0, king, SIG2*np.log(1+d/RHO1)); P[n] = dict(C[n], M=M[0]); E[n] = float(e[0])
    return P, E
def nfw(M200, conc, R200):
    m = lambda x: np.log(1+x)-x/(1+x); return M200*m(conc*X/R200)/m(conc)

# ---- CLASH
def clash():
    T = {}
    for l in open(os.path.join(DATA, 'clash_rar_tian2020_fig2.tsv')):
        f = l.rstrip('\n').split('\t')
        if l.startswith('#') or len(f) < 7: continue
        try: v = [float(x) for x in f[2:7]]
        except ValueError: continue
        T.setdefault(f[1].strip(), []).append(v)
    return {n: np.array(sorted(v)).T for n, v in T.items()}
UNIT = KPC/1e6                                                # m/s^2 to km^2/s^2/kpc
def clash_fields(t, a0, rng=None, n=1, newton=False):
    r, lb, lt, eb, et = t; zb, zt = (rng.standard_normal((n, len(r))), rng.standard_normal((n, len(r)))) if rng is not None else (np.zeros((1, len(r))),)*2
    lb = lb+zb*eb; lt = lt+zt*et; lx = np.clip(L, np.log(r[0]), np.log(r[-1])); i = np.clip(np.searchsorted(np.log(r), lx, side='right')-1, 0, len(r)-2)
    w = (lx-np.log(r)[i])/(np.log(r)[i+1]-np.log(r)[i]); gt = 10**(lt[:, i]*(1-w)+lt[:, i+1]*w)*UNIT; gb = 10**(lb[:, i]*(1-w)+lb[:, i+1]*w)*UNIT
    gt = np.where(X > r[-1], gt*r[-1]/X, gt)
    return gt, X**2*((gt if newton else law_inv(gt, a0))-gb)/G
def P1_clash(g, Mc, rmax, rc=100.):
    """core against the largest radius given; the edge R runs from there to 2 Mpc"""
    P, J = integrals(g); k = (X >= rmax*0.9999) & (X <= 2000.); a = at(Mc, rc); b = at(Mc, rmax)
    I = lambda r: (P[:, k]-at(P, r)[:, None])*r**3/3+at(J, r)[:, None]
    with np.errstate(invalid='ignore', divide='ignore'): D = np.log(a)[:, None]-np.log(I(rc))-np.log(b)[:, None]+np.log(I(rmax))
    D = np.where(b[:, None] > 0, D, np.inf); D = np.where(a[:, None] > 0, D, -5.); return D.min(1)
def clash_P2(t, a0, rho0, rng=None, n=1):
    """shell densities between the points, straight line in log-log between shell middles; Q at rho0; nan if not bracketed"""
    g, Mc = clash_fields(t, a0, rng, n); r = t[0]; m = np.array([at(Mc, x*1.00001) for x in r]).T
    d = np.diff(m, axis=1)/(4*np.pi/3*np.diff(r**3)); s = np.sqrt(r[1:]*r[:-1]); q = np.full(len(m), np.nan)
    for i in range(len(m)):
        if np.any(d[i] <= 0): continue
        y = np.log(d[i]/rho0)
        for j in range(len(s)-1):
            if y[j] >= 0 > y[j+1]:
                b = (y[j+1]-y[j])/np.log(s[j+1]/s[j]); x = np.exp(np.log(s[j])-y[j]/b); q[i] = at(g[i:i+1], x)[0]*x/-b
    return q
def clash_mass():
    """M500c of Umetsu and others 2016 (on disk), 1e14 Msun with error; keyed by the number in the name"""
    p = os.path.join(ROOT, '_external_data', 'hl3', 'umetsu16', 'src', 'table3.tex'); o = {}
    if not os.path.exists(p): return o
    for l in open(p, errors='replace'):
        c = l.split('&')
        if not l.lstrip().startswith('~~') or len(c) < 4: continue
        n = c[0].replace('~', ' '); k = re.search(r'(?:Abell|A)\s*(\d+)', n) or re.search(r'(\d{4})', n); v = re.findall(r'\d+\.?\d*', c[3])
        if k and len(v) > 1: o[k.group(1)] = (float(v[0]), float(v[1]))
    return o
