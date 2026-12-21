"""SHO32: two-sided bounds on kappa.  Runs from any folder.  First argument MUTATE uses a wrong scaling of a0 (s^2 for s): must fail."""
import sys, json, os
import numpy as np
from scipy.optimize import brentq; from scipy.integrate import solve_ivp
MUT = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
res = []
def ck(name, ok, note=''):
    res.append(bool(ok)); print(('PASS ' if ok else 'FAIL ') + name + (f'  | {note}' if note else ''))
def head(t): print('\n== ' + t)
print('MUTATE RUN (a0 scaled by s^2)' if MUT else 'NORMAL RUN')

G, c, hbar, MPC, MSUN = 6.6743e-11, 2.99792458e8, 1.054571817e-34, 3.0856775814913673e22, 1.98841e30
PC = MPC/1e6
H0, OL = 67.4e3/MPC, 0.6847
OM = 1 - OL; OB = 0.0493
rc = 3*H0**2/(8*np.pi*G); rL = OL*rc
H = H0*np.sqrt(OL)
FOOT = {'canonical': rL, 'alt': rc}
U = {f: c*np.sqrt(G*r) for f, r in FOOT.items()}
MEAS = {'canonical': (0.386, 0.735), 'alt': (0.320, 0.608)}
def two(f): return '  '.join(f'{k} {f(k):.4g}' for k in FOOT)
print('U (m/s^2):', two(lambda f: U[f]), ' eps/kappa:', two(lambda f: U[f]/(c*H)), f' c H = {c*H:.4e}')
ck('U matches SHO15 (1.8720e-10 / 2.2624e-10)', abs(U['canonical']/1.87205e-10-1) < 3e-4 and abs(U['alt']/2.2624e-10-1) < 3e-4)

def law(y, a):                       # pull from Newtonian pull, any sign; mu = x/(1+x)
    s = np.sign(y); y = abs(y); return s*0.5*(y + np.sqrt(y*y + 4*a*y))

# ---------------------------------------------------------------- scaling
head('B2-B5: the weak-field sector under lengths s, masses s^3, a0 s, times fixed')
def balance(m, a, h=1.0):            # comoving reading: law pull = push
    f = lambda lr: law(m/np.exp(2*lr), a) - h*h*np.exp(lr)
    return np.exp(brentq(f, -60, 60, xtol=1e-14))
def modes(m, a, reading, h=1.0, n=4001):
    """extreme squared rates (units h^2) of the slow clock mode inside the balance radius; beta+lambda = 0"""
    rN = (m/h**2)**(1/3)
    rmax = rN if reading == 'static' else balance(m, a, h)
    r = np.geomspace(1e-3*rmax, rmax*(1-1e-6), n)
    y = m/r**2 - (h*h*r if reading == 'static' else 0)
    g = np.array([law(v, a) for v in y]); x = np.abs(g)/a
    dy = -2*m/r**3 - (h*h if reading == 'static' else 0)
    dgdy = 0.5*(1 + (y + 2*a)/np.sqrt(y*y + 4*a*y))
    p = g - y; dp = (dgdy - 1)*dy
    rho = dp + 2*p/r                 # 4 pi G rho_ph
    Aac, Aal = 2/(1+x), 2/(1+x)**2
    w = np.concatenate([rho*(2-Aac)/Aac, rho*(2-Aal)/Aal])
    neg = r[rho < 0]
    return w.min(), w.max(), (neg[0]/rN if len(neg) else np.nan), Aal.min(), Aac.max()
ref = [(1e-6, 1.0), (1.0, 1.0), (1e6, 1.0)]
worst = 0; worstb = 0
for s in (1e-3, 0.1, 7.0, 1e4):
    fa = s*s if MUT else s
    for m, a in ref:
        worstb = max(worstb, abs(balance(m*s**3, a*fa)/(s*balance(m, a)) - 1))
        for rd in ('comoving', 'static'):
            A = modes(m, a, rd); B = modes(m*s**3, a*fa, rd)
            worst = max(worst, abs(B[0]/A[0]-1), abs(B[1]/A[1]-1))
ck('balance radius scales by s for every s, mass', worstb < 1e-9, f'worst {worstb:.1e}')
ck('mode rates unchanged by the scaling (both readings)', worst < 1e-6, f'worst {worst:.1e}')
allw = {rd: [modes(m, 1.0, rd) for m in np.logspace(-9, 9, 19)] for rd in ('comoving', 'static')}
mc = min(w[0] for w in allw['comoving']); ms = min(w[0] for w in allw['static']); mS = max(w[0] for w in allw['static'])
ck('comoving reading: slow mode never grows, any mass', mc > 0, f'smallest omega^2/H^2 = {mc:.3g}')
ck('static reading: slow mode grows near the balance radius, any mass', mS < 0,
   f'omega^2/H^2 between {ms:.3g} and {mS:.3g}; starts at {min(w[2] for w in allw["static"]):.3f} to {max(w[2] for w in allw["static"]):.3f} of (GM/H^2)^(1/3)')
ck('0 < A < 2 on all profiles', all(w[3] > 0 and w[4] < 2 for v in allw.values() for w in v))
x = np.logspace(-8, 8, 2001); e = 2*np.log1p(x) - 2*x/(1+x)
ck('B5 field part of the energy density >= 0 at every field', (e >= -1e-15).all())
print('   So changing kappa at fixed rho equals changing the mass at fixed kappa; asked for every mass, B2-B5 cannot see kappa.')

# ---------------------------------------------------------------- one body, relativistic
head('B6, B7, B8, B16: G M a0 < c^4 (upper bounds on kappa, need a mass)')
Mhor = c**3/(G*H); MN = Mhor/np.sqrt(27)
masses = {'heaviest hole de Sitter allows, c^3/(sqrt27 G H)': MN,
          'matter inside the de Sitter horizon today': 4*np.pi/3*OM*rc*(c/H)**3,
          'baryons inside the de Sitter horizon today': 4*np.pi/3*OB*rc*(c/H)**3,
          'heaviest known clusters, 3e15 Msun': 3e15*MSUN}
def kmax(M, f): return c**4/(G*M*U[f])
for k, M in masses.items():
    print(f'   {k}: M = {M/MSUN:.3g} Msun; kappa < ' + two(lambda f: kmax(M, f)))
print('   order-one factors on G M a0/c^4: B6 1; B7 1 (M a0 R/2 against c^4 R/2G); B8 1/(2 ln(r_t/r))^2, with r = 1e-3 r_t:', f'{1/(2*np.log(1e3))**2:.3g}')
ck('B7 energy identity: (4 pi/3) rho_DE c^2 (c/H)^3 = c^4 (c/H)/(2G)', abs(4*np.pi/3*rL*c**2*(c/H)**3/(c**5/(2*G*H)) - 1) < 1e-12)
ck('kappa_max for the heaviest hole = sqrt27 sqrt(8 pi/3) = 15.04 (canonical)', abs(kmax(MN, 'canonical')/(np.sqrt(27)*np.sqrt(8*np.pi/3)) - 1) < 1e-12)

head('B9: drift of the cold component (added law, CFG893; not in the adopted action)')
yy = np.logspace(-4, 4, 200001); nu = 1/(-np.expm1(-np.sqrt(yy))); cnu = (yy*(nu-1)).max()
fb = OB/OM
for nm, D in (('9.96', 9.96), ('1', 1.0), ('f_b', fb), ('0.01', 0.01)):
    row = [f'{kn}: ' + two(lambda f: 1/(cn*np.sqrt(FOOT[f]/(4*np.pi*D*OM*rc)))) for kn, cn in (('RAR kernel', cnu), ('simple', 1.0))]
    print(f'   local density {nm} x mean matter, alpha = 1: kappa < ' + ' ; '.join(row))
print('   kappa_max goes as 1/alpha and as sqrt(density): alpha free, density has an epoch and no lower end. No bound follows.')

head('B10: subluminal window, kappa < sqrt(beta/(eta/gamma_L)) c^2/(L* U)')
Lst = {'canonical': 21.7*PC, 'alt': 22.9*PC}
chk = 1.25*(9.3603e-11*24*PC/c**2)**2
ck('reproduces CONE1 beta > 7.4e-19 at L* = 24 pc', abs(chk/7.4e-19-1) < 0.02, f'{chk:.3g}')
B10 = {}
for f in FOOT:
    B10[f] = [np.sqrt(b/q)*c**2/(Lst[f]*U[f]) for b, q in ((1e-3, 1.25), (0.1, 1.0))]
    print(f'   {f}: kappa < {B10[f][0]:.3g} (beta 1e-3, ratio 1.25) to {B10[f][1]:.3g} (beta 0.1, ratio 1)')
print('   L* is free from above; a larger L* lowers this. L* is itself read from the Solar System at the fitted a0.')

head('B11, B12: added premise with hbar')
lP = np.sqrt(hbar*G/c**3)
B11 = {f: lP*H**2/U[f] for f in FOOT}
B12 = {f: c**2/(lP*U[f]) for f in FOOT}
print('   B11 lower:', two(lambda f: B11[f]), '| order-one factor on the action enters as its square root')
print('   B12 upper, Planck length:', two(lambda f: B12[f]), '; 16.2 micrometres:', two(lambda f: c**2/(16.2e-6*U[f])))

# ---------------------------------------------------------------- observations
head('B13: mean field energy against the dark energy, static law on the web')
def xof(y): return 0.5*(y + np.sqrt(y*y + 4*y))
def b13(f, frac, v):
    gN = 1.5*OM*H0*v/0.53
    F = lambda lk: (np.exp(lk)*U[f])**2/(8*np.pi*G)*(2*np.log1p(xof(gN/(np.exp(lk)*U[f]))) - 2*xof(gN/(np.exp(lk)*U[f]))/(1+xof(gN/(np.exp(lk)*U[f])))) - frac*rL*c**2
    return np.exp(brentq(F, np.log(1e-3), np.log(1e8)))
B13 = {f: (b13(f, 0.03, 6e5), b13(f, 0.1, 3e5)) for f in FOOT}
print('   kappa <', {f: [round(v, 0) for v in B13[f]] for f in FOOT}, '(3 % with 600 km/s flows; 10 % with 300 km/s)')

head('B14: baryons alone, region bound against the push (lower, uses mass and epoch)')
B14 = {}
for M, z in ((1e11, 0), (1e11, 2), (1e14, 0), (1e14, 0.5)):
    r = (3*M*MSUN/(4*np.pi*OB*rc*(1+z)**3))**(1/3); gN = G*M*MSUN/r**2
    out = []
    for h2 in (H**2, H0**2*(OM*(1+z)**3 + OL)):
        g = h2*r; out.append(max(g*g/gN - g, 0))
    B14[(M, z)] = out
    print(f'   M = {M:.0e} Msun, z = {z}: kappa > ' + '; '.join(two(lambda f: a/U[f]) for a in out) + '   (vacuum push; whole Hubble rate)')
print('   Holds only without a cold component. The adopted theory has one, so no lower bound follows for it.')

head('B15: static law on the linear web (SV5: floors nu(y_max)^2 at z 1 and z 0.25)')
B15 = {}
nu2 = 1 + 0.072; ylim = 1/(nu2 - np.sqrt(nu2))
for f, fl in (('canonical', (15.2, 24.9)), ('alt', (17.9, 29.5))):
    B15[f] = [0.5/(q - np.sqrt(q))/ylim for q in fl]
    print(f'   {f}: kappa < {B15[f][0]:.2g} (z 1), {B15[f][1]:.2g} (z 0.25)')
ck('B15 under this reading contradicts the measured kappa', all(max(B15[f]) < MEAS[f][0] for f in FOOT))
print("   Action's own linear theory (GRW1 T-A): a0 enters only through a factor within 1 % of 1. No bound.")

head('B18: cluster ceiling, the law on the baryons may not exceed the measured pull at R500 (LCR1)')
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../LCR1_looks_like_a_cluster/lcr1.json')))['res']
def ceil(d, bias=0.0, nsig=0.0):     # kappa in units of the footing, a0 = U/2 used by LCR1
    f = lambda ly: (d['R']*xof(np.exp(ly)))**2/((1+d['R']*xof(np.exp(ly)))*np.exp(ly)) - d['need']
    y = np.exp(brentq(f, -9, 5)); w = d['R']*xof(y); sg = (w - xof(y))/d['sig']
    w = (w + nsig*sg)*(1+bias); return 0.5*(w*w/y - w)
B18 = {}
for f in FOOT:
    k0 = np.array([ceil(v[f]) for v in D.values()]); k2 = np.array([ceil(v[f], 0, 2) for v in D.values()]); kb = np.array([ceil(v[f], .2, 2) for v in D.values()])
    B18[f] = (k0.min(), np.median(k0), k2.min(), kb.min())
    print(f'   {f}: central values {k0.min():.2f} to {k0.max():.2f}, median {np.median(k0):.2f}; lowest 2-sigma ceiling {k2.min():.2f}; with masses 20 % higher {kb.min():.2f}')
r = np.array([ceil(v['canonical'])/ceil(v['alt'])*U['canonical']/U['alt'] for v in D.values()])
ck('both footings give the same a0 for each cluster', abs(r-1).max() < 0.02, f'worst {abs(r-1).max():.1e}')
ck('ceiling lies above the measured range', all(B18[f][2] > MEAS[f][1] for f in FOOT))
head('Saturation, rounds 1 and 2')
T = {}
T['S1'] = {f: kmax(MN, f) for f in FOOT}
T['S1b'] = {f: kmax(masses['matter inside the de Sitter horizon today'], f) for f in FOOT}
gNh = G*MN*H**2/c**2
T['S2a'] = {f: ((c*H)**2/gNh - c*H)/U[f] for f in FOOT}
T['S2b, 600 km/s'] = {f: b13(f, 1.0, 6e5) for f in FOOT}
T['S2b, 300 km/s'] = {f: b13(f, 1.0, 3e5) for f in FOOT}
for k, v in T.items(): print(f'   {k}: kappa = ' + '  '.join(f'{f} {v[f]:.4g}' for f in FOOT))
xx = np.logspace(-12, 12, 4001)
ck('S2c: neither A = 0 nor A = 2 at a finite field', (2*xx/(1+xx) > 0).all() and (2*xx*(2+xx)/(1+xx)**2 > 0).all() and (2/(1+xx)**2 > 0).all())

head('Saturation, round 3: heaviest body with its own halo (weak-field form, an estimate)')
R = np.geomspace(1e-3, 3, 6000)
def fmax(m, e):                      # units c = H = 1, m = G M H/c^3, e = a0/(c H)
    y = m/R**2; p = 0.5*(np.sqrt(y*y + 4*e*y) - y)
    Rb = balance(m, e); I = np.concatenate([[0], np.cumsum(0.5*(p[1:]+p[:-1])*np.diff(R))])
    psi = np.minimum(I - np.interp(Rb, R, I), 0)      # halo potential, zero at the balance radius
    return (1 - 2*m/R - R*R + 2*psi).max()
ks = np.logspace(-4, 4, 41); mm = []
for k in ks:
    e = k*U['canonical']/(c*H)
    mm.append(np.exp(brentq(lambda l: fmax(np.exp(l), e), np.log(1e-9), np.log(0.5), xtol=1e-10)))
mm = np.array(mm)
print('   kappa:  ', '  '.join(f'{k:.3g}' for k in ks[::5])); print('   m_max:  ', '  '.join(f'{v:.4g}' for v in mm[::5]))
ck('limit kappa -> 0 is 1/sqrt27', abs(mm[0]*np.sqrt(27) - 1) < 0.01, f'{mm[0]*np.sqrt(27):.4f}')
ck('S3a: m_max falls steadily, no extremum', (np.diff(mm) < 0).all())
ck('S3b: m_max kappa rises steadily, no extremum', (np.diff(mm*ks) > 0).all(), f'largest G M a0/c^4 on the grid {(mm*ks).max()*U["canonical"]/(c*H):.3g}')
T['S3c'] = {f: np.sqrt(B11[f]*B12[f]) for f in FOOT}
print('   S3c: kappa = ' + '  '.join(f'{f} {T["S3c"][f]:.4g}' for f in FOOT) + ' (repeat: a0 = c H)')

head('Saturation, round 4: does evolution move towards equality?')
print('   S4a: G M a0/c^4 for 3e15 Msun at kappa = 1/2:', two(lambda f: 0.5/kmax(3e15*MSUN, f)))
E2 = lambda a: OM/a**3 + OL
def rhs(N, Y):                       # linear growth in N = ln a
    a = np.exp(N); q = -1.5*OM/a**3/E2(a)
    return [Y[1], -(2+q)*Y[1] + 1.5*OM/a**3/E2(a)*Y[0]]
N = np.linspace(np.log(0.1), np.log(20), 400)
s = solve_ivp(rhs, (np.log(1e-3), N[-1]), [1e-3, 1e-3], t_eval=N, rtol=1e-9, atol=1e-12); g = s.y[0]/np.exp(2*N)
ck('S4b: web pull D/a^2 falls at all times, so its ratio to the dark energy only falls', (np.diff(g) < 0).all(), f'pull at a = 20 is {g[-1]/np.interp(0, N, g):.2g} of today')
grow = s.y[0][-1]/np.interp(0, N, s.y[0])
ck('S4a: linear growth still to come is below a factor 2', grow < 2, f'{grow:.2f}')

head('The band')
for f in FOOT:
    lo, hi = MEAS[f]
    print(f'   {f}: true requirements of the adopted action: 0 < kappa < infinity')
    print(f'      with an added quantum premise: {B11[f]:.1e} to {B12[f]:.1e} ({np.log10(B12[f]/B11[f]):.0f} powers of ten)')
    print(f'      with observations, no rotation curve: 0 < kappa < {B18[f][2]:.2f} to {B18[f][3]:.2f} (clusters)')
    print(f'      measured (SHO15, 95 %): {lo} to {hi}')
inwin = [k for k, v in T.items() if any(MEAS[f][0] <= v[f] <= MEAS[f][1] for f in FOOT)]
ck('no saturated bound lands in the measured range', not inwin, f'{len(T)} fixed values')
print(f'\n{sum(res)} of {len(res)} pass'); sys.exit(0 if all(res) else 1)
