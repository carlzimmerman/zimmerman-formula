"""TGC1 blind second program: repeats A3 (depths) and C (edge of a lit region).
Written from the frozen criteria only; none of the first program's code or numbers seen.
Footings never pooled. Information only."""
import json, os
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
G, MSUN, C, KPC = 6.6743e-11, 1.98892e30, 2.99792458e8, 3.0856775814913673e19
KB, MP = 1.380649e-23, 1.67262192e-27
h, OM = 0.674, 0.315
H0 = h*1e5/(1e3*KPC)
RHOC = 3*H0**2/(8*np.pi*G)
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
MASSES = [1e9, 3e9, 1e10, 3e10, 6e10, 1e11]
RADII = [5., 8., 20.]
ES = [0.008, 0.016]
XI = 1000.
M2 = XI*(3*H0/C)**2                       # 1/m^2
RHOB = OM/6.41*RHOC
OUT = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); OUT.append(s)

tab = json.load(open(os.path.join(HERE, '../../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT28_halo_budget/nwt28_budget.json')))
LB, LH = np.array(tab['lgMb']), np.array(tab['lgM200']['a'])
nfw = lambda x: np.log1p(x) - x/(1+x)

class Gal:
    def __init__(s, M):
        s.M = M; s.a = 1.95*(M/1e10)**0.3*KPC
        s.M200 = 10**np.interp(np.log10(M), LB, LH)
        s.R200 = (3*s.M200*MSUN/(800*np.pi*RHOC))**(1/3)
        s.c = 5.71*(s.M200/(2e12/0.7))**-0.084
    def prof(s, r): return nfw(np.minimum(r/s.R200, 1)*s.c)/nfw(s.c)
    def GMb(s, r): return G*s.M*MSUN*(r/(r+s.a))**2
    def cN(s, r): return G*s.M200*MSUN*5.41/6.41*s.prof(r)/r**2

def law(b, a0): return b/2 + np.sqrt(b*b/4 + a0*b)
def ucut(b, cN, a0):
    """extra pull; zero when locked"""
    y = np.where(cN < a0, a0*cN/np.where(cN < a0, a0-cN, 1.), np.inf)
    return np.maximum(law(np.maximum(b, 0), a0) - y, 0.)
def bend(e, a0): return e*e/(1+e)*a0      # law(b) = e a0

def integ(f, r1, r2, n=4000):
    """Int f dr on a log grid, Gauss-Legendre 4 per cell"""
    if r2 <= r1: return 0.
    x, w = np.polynomial.legendre.leggauss(4)
    ed = np.linspace(np.log(r1), np.log(r2), n//4+1)
    d = np.diff(ed)[:, None]/2; m = (ed[1:]+ed[:-1])[:, None]/2
    r = np.exp(m + d*x)
    return float(np.sum(f(r)*r*w*d))

def rend(g, e, a0):
    return brentq(lambda lr: np.log(g.GMb(np.exp(lr))/np.exp(2*lr)/bend(e, a0)), np.log(3*KPC), np.log(1e5*KPC))
def depth_cut(g, r, e, a0):
    Re = np.exp(rend(g, e, a0))
    return integ(lambda x: ucut(g.GMb(x)/x**2, g.cN(x), a0), r*KPC, Re)

# ---------- range term: shooting on eta(r0), RK4 in ln r, many trial values at once
def shoot(g, a0, N=2000, r0=0.05, r1=3e5, m2=M2, ntry=200, rounds=8):
    lr = np.linspace(np.log(r0*KPC), np.log(r1*KPC), N+1); dl = lr[1]-lr[0]
    R = np.exp(np.linspace(lr[0], lr[-1], 2*N+1)); cN = g.cN(R); gb = g.GMb(R)
    # state: E = c^2 (eta - eta_far) in m^2/s^2, S = Int (m^2/2) E r^2 dr
    def rhs(i, E, S):
        r = R[i]
        return ucut((gb[i]+S)/r**2, cN[i], a0)*r, 0.5*m2*E*r**3
    def step(k, E, S):
        i = 2*k
        a, b = rhs(i, E, S); a2, b2 = rhs(i+1, E+dl/2*a, S+dl/2*b)
        a3, b3 = rhs(i+1, E+dl/2*a2, S+dl/2*b2); a4, b4 = rhs(i+2, E+dl*a3, S+dl*b3)
        return E+dl/6*(a+2*a2+2*a3+a4), S+dl/6*(b+2*b2+2*b3+b4)
    lo, hi = 1e6, 1e12                    # |E(r0)|: lo too shallow, hi too deep
    for q in range(rounds):
        D = np.geomspace(lo, hi, ntry) if q == 0 else np.linspace(lo, hi, ntry)
        E, S = -D.copy(), np.zeros(ntry); st = np.zeros(ntry, int)
        for k in range(N):
            E, S = step(k, E, S)
            st = np.where((st == 0) & (E > 0), 1, st)
            st = np.where((st == 0) & (gb[2*k+2]+S < 0), -1, st)
            E = np.where(st == 0, E, 0.); S = np.where(st == 0, S, 0.)
            if (st != 0).all(): break
        sh = np.where(st == 1)[0]; dp = np.where(st != 1)[0]
        j = sh.max(); assert (st[:j+1] == 1).all() and len(dp)
        lo, hi = D[j], D[j+1]
        if hi-lo < 1e-13*hi: break
    E, S = np.array([-0.5*(lo+hi)]), np.zeros(1); tr = [E[0]]; Pf = [gb[0]]
    for k in range(N):
        E, S = step(k, E, S); tr.append(E[0]); Pf.append(gb[2*k+2]+S[0])
        if E[0] > -1e-6*lo or Pf[-1] < 0: break
    rr = R[::2][:len(tr)]
    return rr, np.array(tr), np.array(Pf)
def depth_at(sol, r): return -float(np.interp(np.log(r*KPC), np.log(sol[0]), sol[1]))

kms = lambda D: np.sqrt(max(D, 0))/1e3
RES = {'depth_kms': {}, 'C': {}, 'checks': {}}

# ---------- checks
P('TGC1 blind repeat (A3, C). All depths printed as sqrt(depth) in km/s.')
P('\nChecks')
a0 = A0['canonical']; GM = G*1e10*MSUN; r0 = np.sqrt(GM/a0)
F = lambda s: -(1+np.sqrt(1+4*s*s))/(2*s) + np.arcsinh(2*s)
exact = a0*r0*(F(484*KPC/r0)-F(5*KPC/r0))
num = integ(lambda r: law(GM/r**2, a0), 5*KPC, 484*KPC)
P(f' closed form, bare point mass 1e10, Int law dr from 5 to 484 kpc: exact {exact:.8e}, numeric {num:.8e}, ratio-1 {num/exact-1:.1e}')
RES['checks']['closed_form_ratio_minus_1'] = num/exact-1
P(f' deep-law value sqrt(G M a0) ln(484/5) over the exact one: {np.sqrt(GM*a0)*np.log(484/5)/exact:.4f} (K2-like; from 50 kpc: {np.sqrt(GM*a0)*np.log(484/50)/(a0*r0*(F(484*KPC/r0)-F(50*KPC/r0))):.4f})')
for M in (1e10, 1e11):
    P(f' end of law, canonical e 0.008, M {M:.0e}: point mass {np.sqrt(G*M*MSUN/bend(.008,a0))/KPC:.1f} kpc, with the spread of the mass {np.exp(rend(Gal(M),.008,a0))/KPC:.1f} kpc (criteria: 484, 1531)')
g = Gal(1e10); s1 = shoot(g, a0); s2 = shoot(g, a0, N=4000)
P(f' range-term solver, 1e10 canonical, 5 kpc: 2000 steps {kms(depth_at(s1,5)):.4f}, 4000 steps {kms(depth_at(s2,5)):.4f} km/s')
# independent integration (adaptive) from r0 with the shot value: must follow the same curve to 1 Mpc
def f(l, y):
    r = np.exp(l); return [float(ucut((g.GMb(r)+y[1])/r**2, g.cN(r), a0))*r, .5*M2*y[0]*r**3]
iv = solve_ivp(f, [np.log(s2[0][0]), np.log(1000*KPC)], [s2[1][0], 0], rtol=1e-10, atol=[1e-2, 1e-2*GM/1e10], method='DOP853', max_step=.02)
P(f' same start, adaptive integrator, |eta| c^2 at 1 Mpc: RK4 {depth_at(s2,1000):.5e}, adaptive {-iv.y[0,-1]:.5e}')
# Gauss identity in the outer region is built in; energy-free check: xi -> tiny must deepen the well
P(f' xi 1000 -> 10 at 5 kpc: {kms(depth_at(shoot(g,a0,m2=M2/100),5)):.2f} km/s (must be deeper than {kms(depth_at(s1,5)):.2f})')

# ---------- halos
P('\nHalos: M, lg M200, R200 kpc, c, a kpc')
for M in MASSES:
    g = Gal(M); P(f' {M:.0e} {np.log10(g.M200):.3f} {g.R200/KPC:.0f} {g.c:.2f} {g.a/KPC:.2f}')

# ---------- A3
DEP = {}
for ft, a0 in A0.items():
    P(f'\nA3 {ft}: sqrt(depth) km/s at 5 / 8 / 20 kpc')
    P('   M        (i) range term        (ii) e 0.008          (iii) e 0.016       r where (i) has half its 5 kpc depth, end of (i) in kpc')
    RES['depth_kms'][ft] = {}
    for M in MASSES:
        g = Gal(M); sol = shoot(g, a0)
        d = {'i': [depth_at(sol, r) for r in RADII]}
        for e, n in zip(ES, ('ii', 'iii')): d[n] = [depth_cut(g, r, e, a0) for r in RADII]
        DEP[ft, M] = d
        rh = sol[0][np.argmax(sol[1] > -d['i'][0]/2)]/KPC
        re = sol[0][np.argmax(sol[1] > -1e-3*d['i'][0])]/KPC
        P(f' {M:.0e} ' + '  '.join('/'.join(f'{kms(x):6.2f}' for x in d[n]) for n in ('i', 'ii', 'iii')) + f'   {rh:.0f}, {re:.0f}')
        RES['depth_kms'][ft][f'{M:.0e}'] = {n: [round(kms(x), 3) for x in d[n]] for n in d}
        # where is the extra pull locked?
        rr = np.geomspace(.5, 3000, 4000)*KPC
        lk = ucut(g.GMb(rr)/rr**2, g.cN(rr), a0) == 0
        if lk.any(): P(f'          locked (no range term) between {rr[lk][0]/KPC:.1f} and {rr[lk][-1]/KPC:.1f} kpc, {lk.sum()} of 4000 points')

# ---------- limits for A
c2 = lambda T: KB*T/(0.6*MP)
XH = 0.76
nb = RHOB/MP; nH = XH*nb
P('\nLimits of A (km/s)')
kind = {}
for nm, n in (('hydrogen only', nH), ('all baryons', nb)):
    P(f' kind: T 2e4, n2 0.3, n1 = mean at z 4.2 ({nm}) = {n*1e-6*5.2**3:.3e} per cm^3: {kms(c2(2e4)*np.log(0.3/(n*1e-6*5.2**3))):.2f}')
    kind[nm] = c2(2e4)*np.log(0.3/(n*1e-6*5.2**3))
for zt in (5, 7, 10, 15, 20, 30):
    P(f' main if z_t = {zt}: n1 (hydrogen) {nH*1e-6*(1+zt)**3:.2e}: {kms(c2(1e4)*np.log(0.02/(nH*1e-6*(1+zt)**3))):.2f}')
RES['kind_limit_kms'] = {k: kms(v) for k, v in kind.items()}
for ft in A0:
    for ir, r in enumerate(RADII):
        s = {M: min(DEP[ft, M][n][ir] for n in ('i', 'ii', 'iii')) for M in MASSES}
        ab = [f'{M:.0e}' for M in MASSES if M >= 1e10 and s[M] > max(kind.values())]
        P(f' {ft}, {r:.0f} kpc: smallest of the three depths ' + ' '.join(f'{kms(v):.1f}' for v in s.values()) + f'; above the kind limit at 1e10 or more: {ab}')
        RES.setdefault('A_above_kind', {}).setdefault(ft, {})[str(int(r))] = ab
for ft in A0:
    dv = min(DEP[ft, 6e10][n][1] for n in ('i', 'ii', 'iii'))
    P(f' B, for information, {ft}: m_p x smallest depth of 6e10 at 8 kpc = {MP*dv/1.602176634e-19:.2e} eV (line 1e-6)')

# ---------- C
g = Gal(1e10)
def Mfed(R):
    return g.M*MSUN + max(0., g.M200*MSUN/6.41*float(g.prof(R)) - g.M*MSUN) + 4/3*np.pi*R**3*RHOB
def E(R, e, a0, n=1200):
    GMf = G*Mfed(R); Re = np.sqrt(GMf/bend(e, a0))
    return integ(lambda r: ucut(GMf/r**2, g.cN(r), a0), R, Re, n), Re
RT = [5, 10, 20, 50, 100, 200, 300, 500, 700, 1000, 1500, 2000, 3000, 5000, 7000, 10000]
grid = np.geomspace(20, 1e5, 1500)
for ft, a0 in A0.items():
    for e, n in zip(ES, ('ii', 'iii')):
        key = f'{ft} e {e}'
        P(f'\nC {key}: 1e10 Msun. R kpc: sqrt(E) km/s (R_e kpc)')
        t = {R: E(R*KPC, e, a0) for R in RT}
        P('  ' + '  '.join(f'{R}: {kms(v[0]):.1f} ({v[1]/KPC:.0f})' for R, v in t.items()))
        Ev = np.array([E(R*KPC, e, a0)[0] for R in grid])
        im = np.argmin(Ev)
        zero = grid[Ev <= 0]
        P(f'  smallest E beyond 20 kpc: {kms(Ev[im]):.2f} km/s at {grid[im]:.0f} kpc; E = 0 on ' + (f'{zero[0]:.0f} to {zero[-1]:.0f} kpc' if len(zero) else 'no radius'))
        P(f'  mean gas alone keeps the law on beyond {bend(e,a0)/(4/3*np.pi*G*RHOB)/KPC:.0f} kpc')
        o = {'table_kms': {str(R): round(kms(v[0]), 3) for R, v in t.items()}, 'min_kms': kms(Ev[im]), 'min_at_kpc': grid[im]}
        for dn, MD in (('1e9', 1e9), ('1e10', 1e10)):
            D = DEP[ft, MD][n][0]; ok = Ev <= D
            fr = lambda i: brentq(lambda R: E(R*KPC, e, a0)[0]-D, grid[i-1], grid[i]) if i > 0 else grid[0]
            i0 = np.argmax(ok) if ok.any() else None
            stop = fr(i0) if ok.any() else None
            j = np.where(ok)[0].max()+1 if ok.any() else None
            nev = fr(j) if ok.any() and j < len(grid) else (20. if not ok.any() else None)
            w = 'RUNS AWAY' if stop is None else ('HOLDS' if stop < 1000 else 'UNDECIDED')
            P(f'  D = {dn} at 5 kpc = {kms(D):.2f} km/s: E(20 kpc) {kms(Ev[0]):.2f}; edge stops at ' + (f'{stop:.0f} kpc' if stop else 'NO radius') + f'; never stops from {nev if nev is None else round(nev)} kpc outward (grid to 100 Mpc); word {w}')
            cr = [round(fr(i)) for i in range(1, len(grid)) if ok[i] != ok[i-1]]
            P(f'      all crossings of E = D beyond 20 kpc: {cr} kpc')
            o['D_'+dn] = {'crossings_kpc': cr, 'D_kms': kms(D), 'stop_kpc': stop, 'never_from_kpc': nev, 'word': w}
        RES['C'][key] = o
json.dump(RES, open(os.path.join(HERE, 'tgc1_blind.json'), 'w'), indent=1, default=float)
open(os.path.join(HERE, 'tgc1_blind.out'), 'w').write('\n'.join(OUT)+'\n')
