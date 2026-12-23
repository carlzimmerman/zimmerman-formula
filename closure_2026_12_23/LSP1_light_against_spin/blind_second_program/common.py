"""Blind second program: constants, distances, law light, forecasts."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np, ctypes, subprocess
from scipy.special import iv, kv
from scipy.integrate import cumulative_trapezoid, trapezoid as trapz
HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
EXT = os.path.join(TOP, '_external_data')
B = os.path.join(EXT, 'lsp1_blind')
G = 4.30091e-6             # kpc (km/s)^2 / Msun
CL = 299792.458
KPC_M = 3.0856775814913673e19
A0 = {'canonical': 9.3603e-11*KPC_M/1e6, 'alt': 1.1312e-10*KPC_M/1e6}   # (km/s)^2/kpc
C24PG = CL**2/(4*np.pi*G)  # Msun/kpc
EDGES = np.array([20., 30, 45, 65, 95, 140, 205, 300, 440, 650, 1000])
NR = 10; MAIN = slice(2, 7)
# distances: flat, matter 0.3, H0 70
DZ = 1e-3
ZT = np.arange(0, 6.0, DZ)
CHIT = cumulative_trapezoid(1/np.sqrt(0.3*(1+ZT)**3+0.7), ZT, initial=0)*CL/70*1e3   # kpc
def chi(z): return np.interp(z, ZT, CHIT)
def DA(z): return chi(z)/(1+z)
RCUT = 1000.
def m_extra(M, r, a0): return M*(np.sqrt(1+4*a0*r*r/(G*M))-1)/2
def m2d_extra(M, R, a0, rcut=RCUT):
    """extra mass inside a cylinder R, the ball cut at rcut"""
    R = np.atleast_1d(R).astype(float)
    out = np.empty_like(R)
    for i, x in enumerate(R):
        if x >= rcut:
            out[i] = m_extra(M, rcut, a0)
            continue
        s = np.linspace(0, 1, 2001)**2*np.sqrt(rcut**2-x*x)
        r = np.sqrt(x*x+s*s)
        k = 4*a0/(G*M)
        dm = M*k*r/(2*np.sqrt(1+k*r*r))        # dM/dr; dr = s/r ds
        out[i] = m_extra(M, x, a0)+trapz(dm*(1-s/r)*s/r, s)
    return out
def ring_light(M, a0, edges=EDGES):
    """mean excess surface density over each ring, Msun/pc^2"""
    out = np.empty(len(edges)-1)
    for j in range(len(out)):
        l = np.linspace(np.log(edges[j]), np.log(edges[j+1]), 21)
        m = m2d_extra(M, np.exp(l), a0)
        I = 2*trapz(m, l)-(m[-1]-m[0])+2*M*(l[-1]-l[0])
        out[j] = I/(np.pi*(edges[j+1]**2-edges[j]**2))/1e6
    return out
def point_light(M, a0, R):
    """excess surface density at R (kpc), Msun/pc^2"""
    e = 1e-3
    a, b, c = (m2d_extra(M, R*np.exp(q), a0) for q in (-e, 0, e))
    return ((M+b)-(c-a)/(2*e)/2)/(np.pi*R*R)/1e6
LMG = np.arange(6.0, 14.001, 0.05)
_tab = {}
def table(a0):
    if a0 not in _tab:
        _tab[a0] = np.log(np.array([ring_light(10**m, a0) for m in LMG]))
    return _tab[a0]
def light(logM, a0):
    t = table(a0)
    return np.exp(np.stack([np.interp(logM, LMG, t[:, j]) for j in range(NR)], -1))
def law_mass(d, a0):
    """law mass (log10) of each disc from its measured speed"""
    v2 = 10**(2*d['logv'])
    ms = 10**d['logmstar_own']
    mg = 10**d['loggas']
    rad = d['kind'] == 'radio'
    out = np.empty(len(v2))
    r = 0.5*1.10*10**(0.506*d['loghi'][rad]-3.293)
    g = v2[rad]/r
    gn = g*g/(a0+g)
    s = gn*r*r/(G*(1.12*ms[rad]+1.28*mg[rad]))
    out[rad] = np.log10(s*(ms+mg)[rad])
    o = ~rad
    r = d['r_fibre_kpc'][o]
    h = d['scale_kpc'][o]
    def fr(m, h, r):
        y = r/(2*h)
        return 2*G*m/h*y*y*(iv(0, y)*kv(0, y)-iv(1, y)*kv(1, y))
    vn = fr(ms[o], h, r)+fr(mg[o], 2*h, r)
    g = v2[o]/r
    gn = g*g/(a0+g)
    s = gn*r/vn
    out[o] = np.log10(s*(ms+mg)[o])
    return out
XG = np.arange(9.5, 11.301, 0.01)
def forecast(a0, share=0.5, h=0.07):
    """mean light of discs of like star mass on XG: straight-line fit in star mass
    under a bell of sigma h, per kind; share = weight of radio"""
    d = np.load(os.path.join(B, 'discs.npz'))
    L = light(law_mass(d, a0), a0)
    x = d['logmstar_desi']
    out = 0
    for kind, f in (('radio', share), ('optical', 1-share)):
        q = d['kind'] == kind
        u = x[q][None]-XG[:, None]
        w = np.exp(-.5*(u/h)**2)
        s0, s1, s2 = w.sum(1), (w*u).sum(1), (w*u*u).sum(1)
        y0, y1 = w@L[q], (w*u)@L[q]
        out = out+f*((s2[:, None]*y0-s1[:, None]*y1)/(s0*s2-s1**2)[:, None])
    return out
def at(F, lm): return np.stack([np.interp(lm, XG, F[:, j]) for j in range(F.shape[1])], -1)
def sim_light(lm):
    d = np.load(os.path.join(B, 'simulated.npz'))
    e = d['logmstar_sim_edges']
    m = .5*(e[1:]+e[:-1])
    S = d['signal']
    out = []
    for j in range(NR):
        if (S[:, j] > 0).all(): out.append(np.exp(np.interp(lm+.04, m, np.log(S[:, j]))))
        else: out.append(np.interp(lm+.04, m, S[:, j]))
    return np.stack(out, -1)
def clib():
    so = os.path.join(B, 'pairs.so')
    c = os.path.join(HERE, 'pairs.c')
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(c):
        subprocess.check_call(['cc', '-O3', '-ffast-math', '-shared', '-fPIC', '-o', so, c])
    return ctypes.CDLL(so)
