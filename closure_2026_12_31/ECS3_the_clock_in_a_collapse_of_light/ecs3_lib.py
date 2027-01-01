"""
ECS3 library.  G = c = 1.

Slices: unit normal nn, unit tangent ee (outward).  n = nn(r), E = ee(r), E^2 - n^2 = A = 1 - 2m/r.
For A > 0:  n = sqrt(A) sinh(nu), E = sqrt(A) cosh(nu).
K = 0:  d(r^2 n)/dl = -4 pi r^3 T(nn,ee)   (flux; constant in empty space, there r^2 n = -C).

A stream of massless particles with angular momentum: every particle moves at one radial rapidity sig,
   dr/dtau = sqrt(A) sinh(sig),  ee_r(r) = r g = sqrt(A) cosh(sig),   g = E/J = 1/(impact parameter),
   Ci = 4 pi r^2 * (energy density seen by the stream) = 8 pi r^2 * (angular pressure).
   8 pi r^2 T(nn,ee) = sum Ci sinh 2(nu - sig),   clock's source r^2 q = 6 n^2 + 2 sum Ci cosh^2(nu - sig).

Self-similar metric in one chart for all regions, x = ln r, y = the paper's radial variable, used as time at fixed r:
   ds^2 = r^2 [ -V dx^2 + 2 Q dx dy - A dy^2 + dOmega^2 ],   Q^2 = 1 + A V.
   (paper: r = e^{-s}/R(y), l = -R'/R = A/(1+Q), P = (1+Q)/2, k = V'/2)
"""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

E0 = np.sqrt(3.0)                       # the paper's e_0
CMAX = 3.0*np.sqrt(3.0)/4.0             # last slice of a hole of mass 1
GX, GW = np.polynomial.legendre.leggauss(40)


def gl(f, a, b, npan=1):
    """Gauss-Legendre, 40 points on each of npan panels"""
    ed = np.linspace(a, b, npan+1)
    s = 0.0
    for i in range(npan):
        h = 0.5*(ed[i+1]-ed[i]); c = 0.5*(ed[i+1]+ed[i])
        s = s + h*np.sum(GW*f(c+h*GX))
    return s


def graded(f, a, b):
    """the same with panels that shrink towards a: at small shifts the outermost shell is almost at rest there (r = 3m), and f has a peak"""
    L = b-a; n = max(1, int(abs(L)/0.5)+1); w = L/n
    ed = np.concatenate(([0.0], w*2.0**-np.arange(14, 0, -1), w*np.arange(1, n+1)))+a
    return sum(gl(f, p, q) for p, q in zip(ed[:-1], ed[1:]))


def ode(f, t0, t1, y0, rtol=1e-12, atol=1e-14, events=None, dense=False, max_step=np.inf):
    s = solve_ivp(f, (t0, t1), y0, method='DOP853', rtol=rtol, atol=atol, events=events,
                  dense_output=dense, max_step=max_step)
    if s.status < 0:
        raise RuntimeError(s.message)
    return s


# ------------------------------------------------------------------ empty outside (Schwarzschild, mass M)
def rstar(r, M):
    return r + 2*M*np.log(np.abs(r/(2*M)-1.0)) if M > 0 else r


def vac_T(r, n, M):
    """T - t_S(r) for the even slice that leaves the event (t_S, r), r > 2M, with nn(r) = n.  C = -r^2 n"""
    C = -r*r*n
    def f(x):
        ff = 1-2*M*x
        return -C/(ff*np.sqrt(ff+C*C*x**4))
    xs = 1.0/r
    # panels graded towards x = 0 on the scale where C x^2 = 1
    xc = 1.0/np.sqrt(abs(C)+1e-300)
    ed = [0.0] + [xs*2.0**(-k) for k in range(24, -1, -1)]
    s = 0.0
    for a, b in zip(ed[:-1], ed[1:]):
        s += gl(f, a, b)
    return s


def vac_dTdC(r, n, M):
    """d(T - t_S)/dC at fixed event = - int dr/(r^2 E^3)"""
    C = -r*r*n
    def f(x):
        ff = 1-2*M*x
        return -1.0/(ff+C*C*x**4)**1.5
    xs = 1.0/r
    ed = [0.0] + [xs*2.0**(-k) for k in range(24, -1, -1)]
    return sum(gl(f, a, b) for a, b in zip(ed[:-1], ed[1:]))


# ------------------------------------------------------------------ region 1: flat ball, turn, both streams, up to p's past cone
def alg1(V, zp, zm, Hp, Hm_zm, Hm, e=E0):
    """l, k, A, Q from the constraints; Hm_zm = H_-/z_-"""
    N = e*(Hp-Hm)
    w = 2*(Hp/zp-Hm_zm)                                  # C - V D
    l = (1-w)/((1+N)+np.sqrt((1+N)**2+V*(1-w)))
    k = -(1+V*l)+N
    A = 2*l+V*l*l
    return l, k, A, 1+V*l


def region1(h0, e=E0, half=1.0, dens=False, zend=1e-11, rtol=1e-13, with_slice=True):
    """from the sheet of turning (d = 0) to p's past cone (d = e).  d = sqrt(e^2 - V).
    state: y, ln R, ln H+, ln H-, x = ln r and n of the even slice with a smooth centre at t = -1,
    and along the incoming edge of the last shell: x_e = ln r, th_e = swept angle of the outgoing stream there"""
    yt = -1-np.sqrt(1+e*e)
    LH = np.log(h0) if h0 > 0 else -np.inf

    def rhs_d(d, Y, zm):
        y, LR, LHp, LHm, x, n, xe, th = Y
        zp = e+d; V = zp*zm
        Hp = np.exp(LHp); Hm = np.exp(LHm); Hmz = np.exp(LHm-np.log(zm))
        l, k, A, Q = alg1(V, zp, zm, Hp, Hmz, Hm, e)
        dy = -d/k
        out = [dy, -l*dy, -(2/k)*(1/zp-d*l), -(2/k)*(-1/zm-d*l)]
        sA = np.sqrt(A)
        nu = np.arcsinh(n/sA); E = sA*np.cosh(nu)
        sp = np.log(zp*sA/(1+Q)); sm = np.log(zm*sA/(1+Q))
        fac = -(1/k)*A/(Q+np.tanh(nu))                   # d * dx/dd
        Sm = 0.5*(np.exp(2*(nu-sm)+LHm)-np.exp(-2*(nu-sm)+LHm))
        flux = (Hp*np.sinh(2*(nu-sp))+Sm)/(2*E)
        out.append(fac*d)
        out.append(fac*(-2*n*d-half*flux))
        # incoming edge, ds = dd/(k zm)
        ds = 1/(k*zm)
        # dx/ds along the minus branch: rdot * zm,  rdot = zm l/2 - P/zm
        P = 0.5*(1+Q)
        out.append((zm*l/2-P/zm)*zm*ds)
        out.append((zp*zp+zm*zm)/(2*zp)*ds)
        return out

    rt = 1.0/np.sqrt(1+e*e)
    Y0 = [yt, np.log(-yt), LH, LH, np.log(rt), 0.0, 0.0, 0.0]
    d1 = 0.8*e
    a = ode(lambda d, Y: rhs_d(d, Y, e-d), 0.0, d1, Y0, rtol=rtol, dense=dens)
    # last part in zeta = -ln(e-d)
    z1 = -np.log(e-d1); z2 = -np.log(zend)
    def rhs_z(z, Y):
        zm = np.exp(-z)
        return [zm*q for q in rhs_d(e-zm, Y, zm)]
    b = ode(rhs_z, z1, z2, a.y[:, -1], rtol=rtol, dense=dens)
    Y = b.y[:, -1]
    Hp = np.exp(Y[2]); N = e*Hp
    lc = (1-Hp/e)/(2*(1+N))
    res = dict(h0=h0, e=e, c=Y[0], LRc=Y[1], Hp=Hp, kap=1-N, lc=lc, xH=Y[4], nH=Y[5], a=a, b=b,
               tail=np.exp(Y[3]), z1=z1, d1=d1)
    return res


def kappa_of(h0, e=E0):
    """kappa_0 for an amount h0 (= 9 a_turn for e = sqrt 3); nan if V does not reach 0.  Steps in d, then in y"""
    def f(d, Y):
        LHp, LHm = Y
        zp = e+d; zm = e-d; V = zp*zm
        l, k, A, Q = alg1(V, zp, zm, np.exp(LHp), np.exp(LHm)/zm, np.exp(LHm), e)
        return [-(2/k)*(1/zp-d*l), -(2/k)*(-1/zm-d*l)]
    L = np.log(h0)
    d1 = 0.4*e
    s = ode(f, 0.0, d1, [L, L], rtol=1e-12)
    def pieces(Y):
        V, LHp, LHm = Y
        V = max(V, 1e-300)
        d = np.sqrt(e*e-V); zp = e+d; zm = V/zp
        l, k, A, Q = alg1(V, zp, zm, np.exp(LHp), np.exp(LHm-np.log(zm)), np.exp(LHm), e)
        return V, d, zp, zm, l, k
    def g(y, Y):
        V, d, zp, zm, l, k = pieces(Y)
        return [2*k, 2*(1/(d*zp)-l), 2*(-1/(d*zm)-l)]
    e1 = lambda y, Y: Y[0]-1e-11
    e2 = lambda y, Y: pieces(Y)[5]
    e1.terminal = True; e2.terminal = True
    q = ode(g, 0.0, 1e4, [e*e-d1*d1, s.y[0, -1], s.y[1, -1]], events=[e1, e2], rtol=1e-12)
    if len(q.t_events[0]):
        return 1-e*np.exp(q.y[1, -1]), q.y[0, -1]
    return np.nan, q.y[0, -1]


def amount_for(kap, e=E0, hi=None):
    """h0 with p's past cone at shift kap"""
    def f(h):
        k = kappa_of(h, e)[0]
        return (-1.0 if np.isnan(k) else k)-kap
    lo = 1e-6
    if hi is None:
        hi = 0.3 if abs(e-E0) < 1e-9 else 1.0
    # bisection to get inside the crossing range, then the secant-type search
    a, b = lo, hi
    for _ in range(200):
        m = 0.5*(a+b); k = kappa_of(m, e)[0]
        if np.isnan(k): b = m
        elif k < kap: b = m; break
        else: a = m
        if b-a < 1e-15: break
    return brentq(f, a, b, xtol=1e-16, rtol=1e-14)


# ------------------------------------------------------------------ one outgoing stream with labels b, self-similar (case A outside p's past cone)
class StreamA:
    """shell b crosses p's past cone at r = b, t_S = -r*(b) there (so that cone is v = 0).  m = mu_c b/2, 1/g = b/G"""
    def __init__(s, kap, e=E0):
        s.e = e; s.kap = kap
        N = 1-kap; Cc = N/e**2
        s.lc = (1-Cc)/(2*(1+N)); s.muc = 1-2*s.lc
        s.G = e*s.lc+1/(2*e)
        s.M = s.muc/2                                     # with the cut at b = 1

    def rd(s, X):
        """dr/dtau of the shell at X = r/b"""
        return np.sqrt(X*X*s.G**2-1+s.muc/X)

    def rhs(s, lb, Y, half=1.0):
        """d/d ln b of (ln X, X^2 n)"""
        lX, p = Y
        X = np.exp(lX); A = 1-s.muc/X; sA = np.sqrt(A); n = p/X**2
        nu = np.arcsinh(n/sA)
        r_ = s.G*X; rd = s.rd(X)
        sg = np.arcsinh(rd/sA)
        dx = (1+s.e*rd)*np.cosh(nu)/(np.cosh(nu-sg)*np.cosh(sg))
        return [dx-1, -2*p-half*(s.muc/(2*s.G))*np.sinh(nu-sg)]

    def tS(s, X):
        """Schwarzschild time of the outermost shell b = 1 at r = X"""
        def f(u):                                         # u = 1/X'
            X1 = 1/u; ff = 1-s.muc*u
            return 1/(ff*np.sqrt(1-ff*u*u/s.G**2))/u**2
        t0 = -rstar(1.0, s.M)
        if X == 1.0: return t0
        # integrate in ln X for uniform accuracy
        g = lambda q: np.exp(q)*(1/((1-s.muc*np.exp(-q))*np.sqrt(1-(1-s.muc*np.exp(-q))*np.exp(-2*q)/s.G**2)))
        return t0+graded(g, 0.0, np.log(X))

    def T(s, X, n):
        """far time of the even slice that crosses the outermost shell at r = X with nn(r) = n  (unit: b_0 = 1)"""
        return s.tS(X)+vac_T(X, n, s.M)

    def cone(s):
        """even cone through p: fixed point of rhs"""
        from scipy.optimize import fsolve
        def f(Y):
            with np.errstate(all='ignore'): return s.rhs(0.0, Y)      # trial places may be out of bounds
        best = None
        for lX0 in np.linspace(0.02, 3.0, 25):
            for p0 in (-0.3, 0.0, 0.3, 1.0):
                sol, info, ok, _ = fsolve(f, [lX0, p0], full_output=True, xtol=1e-14)
                if ok == 1 and np.max(np.abs(f(sol))) < 1e-11 and sol[0] > 0:
                    if best is None: best = []
                    if all(abs(sol[0]-q[0]) > 1e-6 for q in best): best.append(sol)
        return best


# ------------------------------------------------------------------ power of the clock on an even cone
def s_of(r2q, mu, k2):
    """s(s+1) = r^2 q/(1 - mu + k^2), q = the source in the clock's equation"""
    return 0.5*(-1+np.sqrt(1+4*r2q/(1-mu+k2)))


def s_light(mu, k2):
    """any massless matter: S = E in every frame"""
    return s_of(mu+2*k2, mu, k2)


def s_no_pressure(mu, k2):
    """sabotage S2 (and the closed form for cold matter on the frozen page): S left out"""
    return s_of(0.5*mu+4*k2, mu, k2)


def s_cold(mu, n):
    """cold matter of zero energy at infinity: S = E tanh^2(lean), since the matter leans against the slice"""
    v = np.sqrt(mu); E = np.sqrt(1-mu+n*n)
    th = (n+v*E)/(E+v*n)
    return s_of(6*n*n+0.5*(mu-4*n*n)*(1+th*th), mu, n*n)
