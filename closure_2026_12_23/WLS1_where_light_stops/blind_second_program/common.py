"""WLS1 blind second program. Constants, distances, law light with a free end, disc law mass (from LSP1's blind program, checked),
and new: the ordinary halo by the same spin."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np, ctypes, subprocess
from scipy.special import iv, kv
from scipy.integrate import cumulative_trapezoid, trapezoid as trapz
HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
EXT = os.path.join(TOP, '_external_data')
B = os.path.join(EXT, 'lsp1_blind')       # read only: discs, sorted shapes
WB = os.path.join(EXT, 'wls1_blind')      # lenses, own big files
G = 4.30091e-6             # kpc (km/s)^2 / Msun
CL = 299792.458
KPC_M = 3.0856775814913673e19
A0 = {'canonical': 9.3603e-11*KPC_M/1e6, 'alt': 1.1312e-10*KPC_M/1e6}
C24PG = CL**2/(4*np.pi*G)
EDGES = np.array([20., 30, 45, 65, 95, 140, 205, 300, 440, 650, 1000])
NR = 10
DZ = 1e-3
ZT = np.arange(0, 6.0, DZ)
CHIT = cumulative_trapezoid(1/np.sqrt(0.3*(1+ZT)**3+0.7), ZT, initial=0)*CL/70*1e3
def chi(z): return np.interp(z, ZT, CHIT)
def DA(z): return chi(z)/(1+z)
# ---- law light
def m_extra(M, r, a0): return M*(np.sqrt(1+4*a0*r*r/(G*M))-1)/2
def m2d_extra(M, R, a0, rcut=1000.):
    """extra mass inside a cylinder R, the ball ended at rcut; outside it: the whole of it"""
    R = np.atleast_1d(R).astype(float)
    out = np.empty_like(R)
    for i, x in enumerate(R):
        if x >= rcut:
            out[i] = m_extra(M, rcut, a0)
            continue
        s = np.linspace(0, 1, 801)**2*np.sqrt(rcut**2-x*x)
        r = np.sqrt(x*x+s*s)
        k = 4*a0/(G*M)
        out[i] = m_extra(M, x, a0)+trapz(M*k*r/(2*np.sqrt(1+k*r*r))*(1-s/r)*s/r, s)
    return out
def ringmean(f, extra=()):
    """mean excess surface density over rings (Msun/pc^2) of a mass-in-cylinder function f(R)"""
    out = np.empty(NR)
    for j in range(NR):
        a, b = np.log(EDGES[j]), np.log(EDGES[j+1])
        l = np.unique(np.r_[np.linspace(a, b, 21), [x for x in np.log(np.array(extra, float)) if a < x < b]])
        m = f(np.exp(l))
        out[j] = (2*trapz(m, l)-(m[-1]-m[0]))/(np.pi*(EDGES[j+1]**2-EDGES[j]**2))/1e6
    return out
def ring_light(M, a0, rcut=1000.): return ringmean(lambda R: M+m2d_extra(M, R, a0, rcut), (rcut,))
def point_light(M, a0, R, rcut=1000.):
    e = 1e-3
    a, b, c = (m2d_extra(M, R*np.exp(q), a0, rcut) for q in (-e, 0, e))
    return ((M+b)-(c-a)/(2*e)/2)/(np.pi*R*R)/1e6
LMG = np.arange(6.0, 14.001, 0.1)
def table(a0, rcut=1000.):
    f = os.path.join(WB, 'tab_%.1f_%d.npy' % (a0, rcut))
    if not os.path.exists(f): np.save(f, np.log(np.array([ring_light(10**m, a0, rcut) for m in LMG])))
    return np.load(f)
def light(logM, a0, rcut=1000.):
    t = table(a0, rcut)
    return np.exp(np.stack([np.interp(logM, LMG, t[:, j]) for j in range(NR)], -1))
# ---- discs
_d = np.load(os.path.join(B, 'discs.npz'))
D_ = {k: _d[k] for k in _d.files}
RAD = D_['kind'] == 'radio'
RD = np.where(RAD, 0.5*1.10*10**(0.506*np.nan_to_num(D_['loghi'])-3.293), D_['r_fibre_kpc'])
V2 = 10**(2*D_['logv'])
MS = 10**D_['logmstar_own']
MG = 10**D_['loggas']
def fr(m, h, r):
    y = r/(2*h)
    return 2*G*m/h*y*y*(iv(0, y)*kv(0, y)-iv(1, y)*kv(1, y))
VN = G*(1.12*MS+1.28*MG)/RD          # speed^2 of stars and gas
_o = ~RAD
VN[_o] = fr(MS[_o], D_['scale_kpc'][_o], RD[_o])+fr(MG[_o], 2*D_['scale_kpc'][_o], RD[_o])
def law_mass(a0):
    g = V2/RD
    return np.log10(g*g/(a0+g)*RD/VN*(MS+MG))
# ---- ordinary halo by the same spin
RHOC = 2.77536627e11*0.7**2/1e9          # Msun/kpc^3 today
def r200(M): return (3*M/(4*np.pi*200*RHOC))**(1/3)
def conc(M): return 10**(0.905-0.101*np.log10(M*0.7/1e12))
def mu(x): return np.log1p(x)-x/(1+x)
def halo_mass():
    """log10 M200 that with stars and gas gives the disc its speed; -inf where stars and gas alone are enough"""
    need = V2-VN
    lg = np.linspace(6, 16, 1001)
    M = 10**lg
    out = np.full(len(need), -np.inf)
    c = conc(M)
    rs = r200(M)/c
    for i in np.flatnonzero(need > 0):
        out[i] = np.interp(need[i], G*M*mu(RD[i]/rs)/mu(c)/RD[i], lg)
    return out
def halo_light(lm, end=True):
    """ring light of the halo alone; density NFW times (t^2/(t^2+r^2))^2, t = 2.6 x 1.3 r200"""
    M = 10**lm
    c = conc(M)
    r2 = r200(M)
    rs = r2/c
    t = 2.6*1.3*r2
    rho0 = M/(4*np.pi*rs**3*mu(c))
    r = np.geomspace(1e-3, 1e5, 6001)
    rho = rho0/((r/rs)*(1+r/rs)**2)*((t*t/(t*t+r*r))**2 if end else 1.)
    m3 = cumulative_trapezoid(4*np.pi*rho*r**3, np.log(r), initial=0)
    def m2(R):
        o = np.empty(len(R))
        for i, x in enumerate(R):
            s = np.r_[0, np.geomspace(1e-3*x, 9e4, 500)]
            q = np.sqrt(x*x+s*s)
            o[i] = np.interp(x, r, m3)+trapz(4*np.pi*q*q*np.interp(q, r, rho)*(1-s/q)*s/q, s)
        return o
    return ringmean(m2)
HLG = np.arange(8, 16.01, .1)
def halo_table(end=True):
    f = os.path.join(WB, 'tab_halo_%d.npy' % end)
    if not os.path.exists(f): np.save(f, np.log(np.array([halo_light(m, end) for m in HLG])))
    return np.load(f)
PT = ringmean(lambda R: np.ones(len(R)))      # a point of one Msun
def disc_halo_light(end=True, lim=16):
    h = np.minimum(halo_mass(), lim)
    t = halo_table(end)
    L = np.exp(np.stack([np.interp(h, HLG, t[:, j]) for j in range(NR)], -1))*(h > 8)[:, None]
    return L+(MS+MG)[:, None]*PT
# ---- mean light of discs of like star mass
XG = np.arange(9.5, 11.301, 0.01)
def bylabel(L, share=0.5, h=0.07):
    x = D_['logmstar_desi']
    out = 0
    for q, f in ((RAD, share), (~RAD, 1-share)):
        u = x[q][None]-XG[:, None]
        w = np.exp(-.5*(u/h)**2)
        s0, s1, s2 = w.sum(1), (w*u).sum(1), (w*u*u).sum(1)
        out = out+f*((s2[:, None]*(w@L[q])-s1[:, None]*((w*u)@L[q]))/(s0*s2-s1**2)[:, None])
    return out
def at(F, lm): return np.stack([np.interp(lm, XG, F[:, j]) for j in range(NR)], -1)
def forecast(a0, rcut=1000., share=.5): return bylabel(light(law_mass(a0), a0, rcut), share)
def sim_light(lm):
    d = np.load(os.path.join(B, 'simulated.npz'))
    e = d['logmstar_sim_edges']
    m = .5*(e[1:]+e[:-1])
    S = d['signal']
    return np.stack([np.exp(np.interp(lm+.04, m, np.log(S[:, j]))) if (S[:, j] > 0).all() else np.interp(lm+.04, m, S[:, j]) for j in range(NR)], -1)
def clib():
    so = os.path.join(WB, 'pairs.so')
    c = os.path.join(HERE, 'pairs.c')
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(c):
        subprocess.check_call(['cc', '-O3', '-ffast-math', '-shared', '-fPIC', '-o', so, c])
    return ctypes.CDLL(so)
