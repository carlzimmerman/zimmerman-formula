"""NWT9R step 3: own code (nothing imported from the lane). xi in the waves; reach; lensing loss; DESI P1D by the record's recipe (SS1/FRZ1)."""
import os, io, tarfile, math, warnings
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.linalg import eig, cho_factor, cho_solve
warnings.filterwarnings('ignore')
G, MS, C, MPC = 6.6743e-11, 1.98892e30, 2.99792458e8, 3.0856775814913673e22
Om, h, fb, X = .315, .674, 1/6.41, 5.41; H0 = h*1e5/MPC
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
E2 = lambda a: Om/a**3 + 1 - Om
W = lambda y: np.sqrt(.25 + 1/y) - .5
Wm = lambda y: W(y) - 1/y/(6*np.sqrt(.25 + 1/y))

print('== A. xi term inside the wave analysis (static background, 16 pi G = c = rho = 1, H^2 = 1/6, etabar = Omega_c/(3 xi))')
zz = sp.symbols('z U F e f Sb Sc'); dz = sp.symbols('zd Ud Fd ed fd Sbd Scd')
z, U, F, e, f, Sb, Sc = zz; zd, Sbd, Scd = dz[0], dz[5], dz[6]
k, la, w, pb, pc, xi, H, eb = sp.symbols('k la w pb pc xi H eb', positive=True)
dK = 3*zd - k*U
L = (-6*zd**2 + 4*zd*k*U - la*dK**2 + 2*k**2*z**2 + 4*k**2*z*F + 4*k**2*F*e - 2*k**2*e**2 - 4*k**2*e*f + 2*w*k**2*f**2
     + pb*(Sbd + U)**2/2 + pc*(Scd + U)**2/2 + pb*k*Sb*F + pc*k*Sc*(F - e) - xi*(9*H**2*e**2 + 12*H*eb*e*dK + eb**2*dK**2))
A_ = sp.hessian(L, dz); B_ = sp.Matrix(7, 7, lambda i, j: sp.diff(L, dz[i], zz[j])); C_ = sp.hessian(L, zz)
fn = [sp.lambdify((k, la, w, pb, pc, xi, H, eb), m, 'numpy') for m in (A_, B_ - B_.T, C_)]
rng = np.random.default_rng(1); worst = {}
for _ in range(3000):
    l_, w_ = 10**rng.uniform(-3.1, -2), 10**rng.uniform(-2, 2.5); lk = rng.uniform(1, 7); kk = math.sqrt(10**lk/l_)
    for nm, x_ in (('xi 0', 0), ('xi = 2 x bound', 8/9/l_*(1 - fb)**2), ('xi 1e6', 1e6), ('xi 3e7', 3e7)):
        a, b, c = [np.array(m(kk, l_, w_, fb, 1 - fb, x_, math.sqrt(1/6), (1 - fb)/3/x_ if x_ else 0), float) for m in fn]
        n = 7; I = np.eye(n)
        ev = eig(np.block([[0*I, I], [c, -b]]), np.block([[I, 0*I], [0*I, a]]), right=False); ev = ev[np.isfinite(ev)]
        ev = ev[abs(ev) < 1e3*kk]; g2 = max(ev.real.max(), 0)**2/(.25*(1 + w_*fb))
        worst[nm] = max(worst.get(nm, 0), g2)
print('  fastest growth^2 over clumping with the full law, 3000 cases, lambda 8e-4..1e-2, W 0.01..300:', {q: round(v, 4) for q, v in worst.items()})

def profile(M, X_, a0, z=0., n=1500):
    """baryon mass left as the law's source, s(r); eta -> 0 far out"""
    c = 4.5*X_*(H0/C)**2*E2(1/(1+z)); r = np.geomspace(5e-3, 30, n)*MPC; u = np.log(r)
    def rhs(t, y):
        R = math.exp(t); g = G*y[0]/R**2; return [R**3*c*y[1]/G, R*W(g/a0)*g if g > 1e-24 else 0.]
    def shoot(e0):
        e1 = lambda t, y: y[0] - 1e-6*M; e1.terminal = True; e2 = lambda t, y: y[1]; e2.terminal = True
        return solve_ivp(rhs, (u[0], u[-1]), [M, e0], events=[e1, e2], rtol=1e-8, atol=[1e-9*M, 1e-3], dense_output=True)
    lo, hi = -1e13, 0.
    for _ in range(60):
        m = .5*(lo + hi); s = shoot(m)
        if len(s.t_events[1]) or (s.status == 0 and s.y[1, -1] > -1): hi = m
        else: lo = m
    s = shoot(lo); return r, np.where(u <= s.t[-1], s.sol(np.minimum(u, s.t[-1]))[0], 1e-9*M)
def left(ro, X_, a0, z=0.): r, s = profile(1e11*MS, X_, a0, z); return float(np.interp(ro*MPC, r, s))/(1e11*MS)
def xmax(ro, a0): return 10**brentq(lambda l: left(ro, 10**l, a0) - .81, 3, 9, xtol=.02)

kv = np.geomspace(1e-5, 200, 8000); itg = lambda F_: float(np.sum(.5*(F_[1:] + F_[:-1])*np.diff(kv)))
q = kv/(Om*h*h); T = np.log(1 + 2.34*q)/(2.34*q)*(1 + 3.89*q + (16.1*q)**2 + (5.46*q)**3 + (6.71*q)**4)**-.25; Pk = kv**.965*T**2
xw = kv*8/h; Pk *= .81**2/itg(Pk*(3*(np.sin(xw) - xw*np.cos(xw))/xw**3)**2*kv**2/2/np.pi**2)
grms = 1.5*H0**2*Om*math.sqrt(itg(Pk/2/np.pi**2))*MPC
def growth(a0, kM, X_, std=None, fac=1.):
    def rhs(t, y):
        a = math.exp(t); e2 = E2(a); om = Om/a**3/e2; qq = 2 - 1.5*om; g = 1.5*om*((1-fb)*y[0] + fb*y[1]); ex = 0
        if std is not None:
            d = std(t); D = ((1-fb)*d[0] + fb*d[1])/((1-fb)*std(0)[0] + fb*std(0)[1]); dn = max(y[1]/max(d[1], 1e-30), 1e-3)
            y_ = max(fac*fb*grms*D/a**2*dn/a0, 1e-9); kp = kM/a
            ex = 1.5*om*fb*y[1]*kp**2/(kp**2/Wm(y_) + 4.5*X_*(H0/C*MPC)**2*e2)
        return [y[2], y[3], g - qq*y[2], g + ex - qq*y[3]]
    return solve_ivp(rhs, (math.log(1e-3), 0), [1, 0, 1, 0], rtol=1e-7, atol=1e-10, dense_output=True).sol
STD = growth(1, 1, 0); tot = lambda s, a: (1-fb)*s(math.log(a))[0] + fb*s(math.log(a))[1]
mat = lambda a0, kM, X_, a, fac=1.: tot(growth(a0, kM, X_, STD, fac), a)/tot(STD, a)
gas = lambda a0, kM, X_, a, fac=1.: float(growth(a0, kM, X_, STD, fac)(math.log(a))[1]/STD(math.log(a))[1])
worst_l = lambda a0, X_: max(mat(a0, kM, X_, a) - 1 for kM in (.05, .2) for a in (1/3, 1))

print('\n== B. How far the law may reach, by the LISTED growth line (2 per cent, k 0.05 and 0.2, z = 2 and today)')
XI = {}
for ft, a0 in A0.items():
    for ro in (.3, 1.): XI[ft, ro] = xmax(ro, a0)
    print(f'[{ft}] xi for the pull right to 10 per cent at 0.3 / 1 Mpc: {XI[ft,.3]:.2e} / {XI[ft,1.]:.2e}; excess at the listed points: {100*worst_l(a0, XI[ft,.3]):.2f} / {100*worst_l(a0, XI[ft,1.]):.2f} per cent')
    for bud, nm in ((.02, 'law alone'), (.006, "after lambda's own 1.4")):
        xn = 10**brentq(lambda l: worst_l(a0, 10**l) - bud, 3, 8, xtol=.02)
        ro = brentq(lambda r_: left(r_, xn, a0) - .81, .03, 3, xtol=.005); print(f'    budget {100*bud:.1f} per cent ({nm}): xi >= {xn:.1e}, so the law is right to 10 per cent only out to {ro:.2f} Mpc')

print('\n== C. Lensing: ESD of one 1e11 Msun galaxy + its cold halo (6.41 x, NFW c 7), z 0.2, with xi over without')
def esd(r, M, R):
    rho = np.gradient(M, r)/(4*np.pi*r**2); out = []
    for R_ in R:
        Sig = lambda x: 2*np.trapz(np.interp(np.sqrt(x*x + l_*l_), r, rho, right=0), l_)
        l_ = np.concatenate([[0], np.geomspace(1e-4, 25, 1500)])*MPC; xs = np.geomspace(1e-2*MPC, R_, 80)
        s_ = np.array([Sig(x) for x in xs]); inner = np.interp(xs[0], r, M)/(np.pi*xs[0]**2)*1.
        mean = (inner*xs[0]**2 + 2*np.trapz(s_*xs, xs))/R_**2; out.append(mean - s_[-1])
    return np.array(out)
R_ = np.array([.1, .2, .35, .5, .75, 1.1])*MPC
for ft, a0 in A0.items():
    M = 1e11*MS; rv = (3*M*(1+X)/(800*np.pi*3*H0**2*E2(1/1.2)/(8*np.pi*G)))**(1/3); m = lambda t: np.log(1+t) - t/(1+t)
    base = None
    for X_ in (0., XI[ft, 1.], 2e5, XI[ft, .3], 2.8e7):
        r, s = profile(M, X_, a0, .2) if X_ else (np.geomspace(5e-3, 30, 1500)*MPC, np.full(1500, M))
        g = G*s/r**2; nf = X*M*m(np.minimum(r, rv)/rv*7)/m(7); Mt = M + nf + r**2*W(g/a0)*g/G
        Mt = np.maximum.accumulate(Mt) if not X_ else Mt
        v = esd(r, Mt, R_); base = v if base is None else base
        print(f'[{ft}] xi {X_:.1e}: ratio at 0.1 0.2 0.35 0.5 0.75 1.1 Mpc', np.round(v/base, 2), ' dex', np.round(np.log10(np.maximum(v/base, 1e-3)), 2))

print('\n== D. The forest against DESI DR1 P1D errors (record recipe: d = (r-1) P_data, line 4; gas ratio in place of matter ratio)')
from astropy.io import fits
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
with tarfile.open(os.path.join(REPO, '_external_data/desi_dr1_p1d_qmle/raw/data_points.tar')) as tf:
    HD = fits.open(io.BytesIO(tf.extractfile('desi_y1_baseline_p1d_sb1subt_qmle_power_estimate_contcorr_v3.fits').read()))
D = HD['P1D_BLIND'].data; Z, K, P = [np.asarray(D[c], float) for c in ('Z', 'K', 'PLYA')]; Cf = np.asarray(HD['COVARIANCE'].data, float); Z = np.round(Z, 2)
km = .5*math.pi/(C/1e3*.8/((1+Z)*1215.67)); sel = (K > .001) & (K < km); Z, K, P = Z[sel], K[sel], P[sel]; Cv = Cf[np.ix_(sel, sel)]; CF = cho_factor(.5*(Cv + Cv.T)); ZB = np.unique(Z)
Hz = lambda z_: 100*h*math.sqrt(E2(1/(1+z_)))
print(f'  {len(Z)} points, z {ZB[0]} to {ZB[-1]}, largest k at z 3: {K[Z==3.0].max():.3f} s/km = {K[Z==3.0].max()*Hz(3)/4:.2f} per Mpc comoving')
def p1(kp, Pz): ff = kv*Pz; seg = .5*(ff[1:] + ff[:-1])*np.diff(kv); return np.interp(kp, kv, np.concatenate([np.cumsum(seg[::-1])[::-1], [0]]))
kg = np.geomspace(.02, 100, 14)
def ratio(Rfun, kF):
    r = np.empty(len(Z))
    for z_ in ZB:
        s_ = Z == z_; kp = K[s_]*Hz(z_)/(1+z_); cut = np.exp(-2*(kv/kF)**2); r[s_] = p1(kp, Pk*Rfun(z_)**2*cut)/p1(kp, Pk*cut)
    return r
def chis(r):
    d = (r - 1)*P; c0 = d @ cho_solve(CF, d)
    T_ = np.array([(Z == z_)*P*K**p for z_ in ZB for p in (0, 2)]).T; T_ = T_/np.abs(T_).max(0); CT = cho_solve(CF, T_)
    b = np.linalg.solve(T_.T @ CT, CT.T @ d); dd = d - T_ @ b; return c0, dd @ cho_solve(CF, dd)
for ft, a0 in A0.items():
    for X_, nm in ((XI[ft, 1.], '1 Mpc'), (XI[ft, .3], '0.3 Mpc'), (2.8e7, '0.1 Mpc')):
        sols = [growth(a0, k_, X_, STD) for k_ in kg]
        Rf = lambda z_: np.interp(np.log(kv), np.log(kg), [float(s(-math.log(1+z_))[1]/STD(-math.log(1+z_))[1]) for s in sols])
        o = []
        for kF in (15., 7.): r = ratio(Rf, kF); c = chis(r); o.append(f'filter {kF:.0f}/Mpc: r {r.min():.2f}..{r.max():.2f}, dchi2 {c[0]:.0f}, after free amplitude and k^2 slope per z {c[1]:.1f}')
        print(f'  [{ft}] law to {nm} (xi {X_:.1e}): ' + '; '.join(o))
for ft, a0 in A0.items(): print(f'  [{ft}] gas at k 3, z 3, web field x 1/3, 1, 3, 10:', [round(gas(a0, 3., XI[ft, .3], .25, q_), 2) for q_ in (1/3, 1, 3, 10)], ' k 1:', [round(gas(a0, 1., XI[ft, .3], .25, q_), 2) for q_ in (1/3, 1, 3, 10)])
