"""BHS1 A2 numerics (units G = M = a0 = 1, K P = p, law p = sigma/(1 + |sigma|); r in r_M = sqrt(GM/a0)).
Usage: python3 bhs1_a2.py [MUTATE]   (MUTATE: M-a flips the cosmic tidal term q -> -q; M-b uniform drift medium)
Sections:
  D  drift (Q1, first order in v) on the held AQUAL halo: (r^2 c f')' = 2 c f, c = rho_ph = m'/r^2 (l = 1)
  S  class-(W) static shell family: Newton inside R, law outside, phantom shell at R; K^2 integral near R
  O  class-(W) spherical proxy of a flowing exterior: held halo to R2, P-flux jump up to m, free exterior
  L  class-(L) Lambda junctions: held H(sigma) = 1/r^2 - h^2 r inside r_j, free exterior (m const) outside
"""
import sys, json, math
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

MUT = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
out = {'mutate': MUT}

def p_of(s):            # K P / a0 as a function of the clock acceleration sigma (law)
    return s/(1 + abs(s))
def s_of(p):            # inverse, |p| < 1
    return p/(1 - abs(p))
def Hf(s):              # sigma - K P(sigma) = s|s|/(1 + |s|)  (strictly increasing)
    return s*abs(s)/(1 + abs(s))
def Hinv(q):            # solve Hf(s) = q
    a = abs(q); s = (a + math.sqrt(a*a + 4*a))/2
    return math.copysign(s, q)

# ---------------- D: drift on the held AQUAL halo (h = 0) ----------------
def m_held(r, h=0.0):
    return r*r*p_of(Hinv(1/r**2 - h*h*r))
def c_held(r, h=0.0):   # rho_ph (x 4 pi) = m'/r^2, central difference in ln r
    e = 1e-5
    return (m_held(r*math.exp(e), h) - m_held(r*math.exp(-e), h))/(2*e*r)/r**2

def drift(cfun, r0=1e-5, r1=1e5):
    # y1 = f, y2 = r^2 c f'; t = ln r
    def rhs(t, y):
        r = math.exp(t); c = cfun(r)
        return [y[1]/(r*c), 2*r*c*y[0]]
    c0 = cfun(r0)
    # launch on the regular local power law f = r^s0 with s0 from the local exponent k0 of c
    k0 = -(math.log(cfun(r0*1.01)) - math.log(c0))/math.log(1.01)
    s0 = ((k0 - 1) + math.sqrt((k0 - 1)**2 + 8))/2
    y0 = [r0**s0, r0*r0*c0*s0*r0**(s0 - 1)]
    sol = solve_ivp(rhs, [math.log(r0), math.log(r1)], y0, method='LSODA', rtol=1e-10, atol=1e-300, dense_output=True)
    rows = []
    for lr in np.linspace(math.log10(r0), math.log10(r1), 21):
        t = lr*math.log(10); r = math.exp(t); y = sol.sol(t); c = cfun(r)
        rows.append({'log10 r': round(lr, 2), 'local exponent of f': y[1]/(r*c*y[0]),
                     'local exponent k of rho_ph': -(math.log(cfun(r*1.01)) - math.log(c))/math.log(1.01)})
    return {'k at launch': k0, 's at launch': s0, 'rows': rows}

if not MUT:
    out['D_drift_held_AQUAL'] = drift(c_held)
else:
    out['D_drift_MUTATE_Mb_uniform_medium'] = drift(lambda r: 1.0)
for row in (out.get('D_drift_held_AQUAL') or out['D_drift_MUTATE_Mb_uniform_medium'])['rows'][::4]:
    print('D', row)

# ---------------- S: class-(W) static shell family ----------------
S = {}
for R in [0.1, 1.0, 10.0, 100.0, 650.0]:
    sig = Hinv(1/R**2); pR = p_of(sig); ms = R*R*pR
    # Gauss check outside: g(r) = (1 + m(r))/r^2 equals the held sigma(r) (the law) for r > R
    gauss = max(abs((1 + m_held(r))/r**2 - Hinv(1/r**2))/Hinv(1/r**2) for r in np.geomspace(R*1.001, R*1e3, 50))
    # inside: D = 1/r - 1/R >= 0, u = sqrt(2D); K^2 integral  int r^2 u'^2 dr  from R/2 to R(1 - delta)
    def u2p(r):   # (u')^2 with u = sqrt(2(1/r - 1/R)): u' = -(1/r^2)/sqrt(2(1/r - 1/R))
        return (1/r**4)/(2*(1/r - 1/R))
    ints = []
    for d in [1e-2, 1e-4, 1e-6, 1e-8]:
        val = quad(lambda x: (R*(1 - x))**2*u2p(R*(1 - x))*R, d, 0.5, limit=400, points=[d*10])[0]
        ints.append({'delta': d, 'int r^2 u_r^2 dr': val})
    slope = (ints[-1]['int r^2 u_r^2 dr'] - ints[-2]['int r^2 u_r^2 dr'])/math.log(100)
    S[str(R)] = {'shell phantom mass m_s / M': ms, 'law sigma(R)': sig, 'Newton g_N(R)': 1/R**2,
                 'jump g_out - g_in at R': sig - 1/R**2, 'Gauss residual outside (max rel)': gauss,
                 'min D inside (r in [R/100, R))': min(1/r - 1/R for r in np.geomspace(R/100, R*(1 - 1e-9), 200)),
                 'K^2 integral': ints, 'slope per ln(1/delta) (expect GM/2 = 0.5)': slope}
    print('S', R, 'm_s', round(ms, 6), 'Gauss', f'{gauss:.1e}', 'slope', round(slope, 6))
out['S_shell_family'] = S

# ---------------- O: class-(W) flowing exterior (spherical proxy) ----------------
O = {}
for R2 in [1.0, 10.0, 100.0]:
    mh = m_held(R2)
    lo = max(mh, math.sqrt(max(R2*R2 - 0.25, 0)) - 0.5)  # D'(R2+) >= 0 needs m^2 + m >= R2^2
    lo = max(mh, (-1 + math.sqrt(1 + 4*R2*R2))/2)
    def Dinf(m):  # closed form: (sqrt m/2) ln((R+sqrt m)/(R-sqrt m)) - (m+1)/R
        sm = math.sqrt(m)
        return sm/2*math.log((R2 + sm)/(R2 - sm)) - (m + 1)/R2
    grid = [lo + (R2*R2 - lo)*f for f in [0.0, 0.5, 0.9, 0.99, 0.999999]]
    # numeric check of the closed form at one m
    mt = grid[2]
    num = quad(lambda r: (mt/r**2)**2/(1 - mt/r**2) - 1/r**2, R2, np.inf, limit=400)[0]
    m_E0 = brentq(Dinf, lo, R2*R2*(1 - 1e-12)) if Dinf(lo) < 0 < Dinf(R2*R2*(1 - 1e-12)) else None
    O[str(R2)] = {'m_held(R2)': mh, 'm lower bound (D increases at R2)': lo,
                  'E_inf(m)': [{'m': g, 'E_inf': Dinf(g)} for g in grid],
                  'closed form vs quad at m': [mt, Dinf(mt), num], 'm giving E_inf = 0': m_E0}
    print('O', R2, 'm_held', round(mh, 5), 'E_inf range', round(Dinf(grid[0]), 4), '->', round(Dinf(grid[-1]), 4), 'm(E_inf=0)', m_E0)
out['O_flowing_exterior'] = O

# ---------------- L: class-(L) Lambda junctions ----------------
L = {}
sgn = -1.0 if MUT else 1.0
for h in [0.0, 1e-2, 3e-3, 1e-3, 1e-4, 6e-6]:
    h2 = sgn*h*h
    q = lambda r: 1/r**2 - h2*r
    sig_h = lambda r: Hinv(q(r))
    m_h = lambda r: r*r*p_of(sig_h(r))
    r0 = h2**(-1/3) if h2 > 0 else None
    scale = r0 if r0 else 1.0
    rjs = list(np.geomspace(0.02*scale, 20*scale, 61)) if r0 else list(np.geomspace(0.1, 1e3, 41))
    res = []
    for rj in rjs:
        m = m_h(rj)
        if abs(m)/rj**2 >= 1: continue
        Phi_j = -(1 + m)/rj - h2*rj*rj/2
        # D(r) = int_rj^r [sigma_f - (1 + m)/r^2 + h2 r] dr  ; sample on a log grid
        rr = rj*np.geomspace(1.0, (1e3*scale)/rj if r0 else 1e4, 4001)
        sf = np.array([s_of(m/x**2) for x in rr])
        Dp = sf - (1 + m)/rr**2 + h2*rr
        D = np.concatenate([[0.0], np.cumsum(0.5*(Dp[1:] + Dp[:-1])*np.diff(rr))])
        ok = bool(np.all(D[1:] > -1e-14*np.maximum(1, rr[1:]**2*abs(h2))))
        # E_inf = Phi(r_j) + int sigma_f = -1/r_j - h2 r_j^2/2 + int (sigma_f - p) dr  (the m/r terms cancel exactly;
        # summing them numerically loses the answer to cancellation, so use the exact rearrangement)
        Einf = -1/rj - h2*rj*rj/2 + quad(lambda x: s_of(m/x**2) - m/x**2, rj, np.inf, limit=500)[0]
        # held-side phantom density sign at rj
        e = 1e-5; mprime = (m_h(rj*(1 + e)) - m_h(rj*(1 - e)))/(2*e*rj)
        res.append({'r_j': rj, 'r_j/r0': rj/scale if r0 else None, 'm(r_j)': m, 'rho_ph sign at r_j': math.copysign(1, mprime),
                    'D >= 0 to 1e3 r0': ok, 'min D': float(D[1:].min()), 'E_inf': Einf})
    good = [x for x in res if x['D >= 0 to 1e3 r0']]
    rec = {'h': h, 'q sign': sgn, 'r0': r0, 'n launches': len(res), 'n joined (D >= 0)': len(good),
           'window r_j/r0': [min(x['r_j/r0'] for x in good), max(x['r_j/r0'] for x in good)] if (good and r0) else None,
           'E_inf range over window': [min(x['E_inf'] for x in good), max(x['E_inf'] for x in good)] if good else None,
           'all joined have rho_ph <= 0 at r_j': all(x['rho_ph sign at r_j'] < 0 for x in good) if good else None,
           'm(r0) (held)': m_h(r0) if r0 else None, 'sigma(r0)': sig_h(r0) if r0 else None,
           'Phi(r0) = -(3/2) h^(2/3)': (-1.5*h2**(1/3)) if r0 else None, 'launches': res}
    if r0:
        from scipy.optimize import minimize_scalar
        pk = minimize_scalar(lambda r: -m_h(r), bounds=(0.3*r0, r0), method='bounded', options={'xatol': 1e-10*r0})
        rec['r_pk/r0 (max of held m; rho_ph < 0 beyond)'] = pk.x/r0
        rec['deep closed form 0.4^(1/3)'] = 0.4**(1/3)
        rec['E_inf all < 0'] = all(x['E_inf'] < 0 for x in good)
    L[str(h)] = rec
    print('L h', h, 'r0', r0, 'r_pk/r0', rec.get('r_pk/r0 (max of held m; rho_ph < 0 beyond)'), 'Einf<0', rec.get('E_inf all < 0'), 'joined', len(good), '/', len(res), 'window', rec['window r_j/r0'], 'E_inf', rec['E_inf range over window'])
out['L_lambda_junctions'] = L
json.dump(out, open('bhs1_a2_MUTATE.json' if MUT else 'bhs1_a2.json', 'w'), indent=1, default=float)
