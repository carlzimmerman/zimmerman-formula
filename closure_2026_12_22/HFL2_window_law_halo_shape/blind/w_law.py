"""Window law, own solver (blind repeat). Lengths in any unit L, visible mass 1; eta = G M/(L^2 a0), so the argument of H is eta mu/R^2.
Balls: the density of the extra part is written without any numerical derivative,
  rho_l(x) = -(C/2) Int dR/R^3 Int_-1^1 dnu n.grad[F_l P_l],  F = mu (H-1),  z = x + R n  (surface of the ball round x; divergence theorem).
Soft windows: rho_l(x) = -(C/4pi) Int dR/R^5 Int z^2 dz F_l(z,R) 2pi Int dc P_l(c) (Lap w)."""
import numpy as np
from scipy.special import eval_legendre as Pl, gamma, loggamma
from scipy.interpolate import CubicSpline
np.seterr(divide="ignore", over="ignore", invalid="ignore", under="ignore")   # the Apple matmul raises false flags; results are checked for finiteness in w_predict.py
GL = np.polynomial.legendre.leggauss
def panels(edges, n):
    """composite Gauss-Legendre; edges: array (..., k+1)"""
    a, w = GL(n); e = np.asarray(edges, float)
    h = (e[..., 1:]-e[..., :-1])/2; m = (e[..., 1:]+e[..., :-1])/2
    return ((m[..., None]+h[..., None]*a).reshape(*e.shape[:-1], -1), (h[..., None]*w).reshape(*e.shape[:-1], -1))
nuk = lambda y: .5+np.sqrt(.25+1/y)
# ---------- the function H, as h = H-1, G = d(u h)/du, Q = u dG/du ----------
class Hball:
    C = 1/np.pi; ball = True
    def __init__(s, weak=.75, newton=False): s.weak = weak; s.newton = newton
    def f(s, u):
        u = np.maximum(u, 1e-280)
        if s.newton: return 1+0*u, 1+0*u, 0*u
        q = np.sqrt(u+16); r = np.sqrt(u); f = s.weak/.75          # weak != 3/4: whole non-Newtonian part scaled (deliberately wrong)
        h = -.5+q/(2*r)-4/(r*q)-16/(r*q**3)
        d1 = 1/(2*q*r)-q/(2*r**3)+2/(r**3*q)+2*2/(r*q**3)*.5+8/(r**3*q**3)+24/(r*q**5)   # h'
        d1 = (1/(4*q*r)-q/(4*r**3))+(2/(r**3*q)+2/(r*q**3))+(8/(r**3*q**3)+24/(r*q**5))
        t = 1/u; Q2 = np.sqrt
        # h'' by the same rule: d/du [A r^a q^b] = A(a/2 r^(a-2) q^b + b/2 r^a q^(b-2))
        T = [(.5, -1, 1), (-4., -1, -1), (-16., -1, -3)]
        def D(T): return [(A*a/2, a-2, b) for A, a, b in T]+[(A*b/2, a, b-2) for A, a, b in T]
        ev = lambda T: sum(A*r**float(a)*q**float(b) for A, a, b in T)
        d1 = ev(D(T)); d2 = ev(D(D(T)))
        hb = u > 1e7
        h = np.where(hb, 0*u, h)
        return f*h, f*(h+u*d1), f*(2*u*d1+u*u*d2)
class Hsoft:
    """H from the point-mass condition by Mellin transform. A power u^-p gives a pull T(p) x^(2p-2)."""
    ball = False
    def __init__(s, kind):
        s.kind = kind; s.C = 1/np.pi**2 if kind == 'gauss' else 16/np.pi**3
        s.L = np.linspace(-60, 60, 6001); u = np.exp(s.L)
        N = lambda p: 2*.25*4**p/(2*p)*np.exp(loggamma(1-p)+loggamma(p-.5)-loggamma(.5))   # Mellin of nu-1
        if kind == 'gauss':
            def T(p): b = (1-p)/(2-p); return s.C*(2*np.pi/(2-p))**1.5*(2/b)**(.5-p)*np.exp(loggamma(1.5-p))
            tau, dt = np.linspace(-60, 60, 12001, retstep=True); p = .75+1j*tau; R = N(p)/T(p)
            lad = [R, (1-p)*R, -p*(1-p)*R]; out = []
            for q in lad: out.append(np.array([(q*np.exp(-p*l)).sum().real*dt/(2*np.pi) for l in s.L]))
            lo = s.L < -12; rt = 1/T(.5)                            # weak side: series, a_p = 1 at p=1/2, -1/2 at p=0, 1/8 at p=-1/2
            c = [(1/T(.5), .5), (-.5/T(0.), 0.), (.125/T(-.5), -.5)]
            for k, g in enumerate((lambda p: 1, lambda p: 1-p, lambda p: -p*(1-p))): out[k] = np.where(lo, sum(a*g(p_)*u**-p_ for a, p_ in c), out[k])
            s.join = [float(sum(a*np.exp(-12*-p_*1.) for a, p_ in c)), 0]
        else:
            w = u <= 1; ul = np.where(w, u, 1.); ug = np.where(w, 1., u)
            c = [(np.pi/4, .5), (-.5, 0.), (np.pi/24, -.5)]; out = []
            for g in (lambda p: 1, lambda p: 1-p, lambda p: -p*(1-p)): out.append(sum(a*g(p_)*ul**-p_ for a, p_ in c))
            hi = [0, 0, 0]; l = np.log(ug); K = 11/3+2*np.log(2)
            hi[0] = (l+K)/(12*ug); hi[1] = 1/(12*ug); hi[2] = -1/(12*ug)
            for k in range(2, 4000):
                a = (-1)**(k-1)*np.sqrt(np.pi)/16/(k*(1-k)*(k*k-.25))/_gg(k); q = a*ug**-float(k)
                hi[0] = hi[0]+q; hi[1] = hi[1]+(1-k)*q; hi[2] = hi[2]-k*(1-k)*q
            out = [np.where(w, a, b) for a, b in zip(out, hi)]
        s.sp = [CubicSpline(s.L, a*np.exp(np.minimum(s.L, 0)*.5)) for a in out]
    def f(s, u):
        l = np.clip(np.log(np.maximum(u, 1e-290)), -60, 60); k = np.exp(-np.minimum(l, 0)*.5); d = np.exp(np.maximum(-60-np.log(np.maximum(u, 1e-290)), 0)*.5)
        return [q(l)*k*d for q in s.sp]
def _gg(k):
    """(k-1)! Gamma(3/2-k), finite product"""
    v = np.sqrt(np.pi)                                              # k=1: Gamma(1/2)
    for m in range(1, k): v = v*m/(.5-m)
    return v
# ---------- light ----------
class Body:
    """radial multipoles rho_l on a log grid (x, list l, array)"""
    def __init__(s, x, ls, rho, rmax=3000., rmin=1e-5):
        s.lx = np.linspace(np.log(x[0]), np.log(x[-1]), 40001); s.ls = list(ls); s.rmax = rmax; s.rmin = rmin
        s.g = [CubicSpline(np.log(x), r*x**3)(s.lx) for r in rho]
        m = 4*np.pi*CubicSpline(s.lx, s.g[0]).antiderivative()(s.lx)+4*np.pi*s.g[0][0]/3; s.g = [g/m[-1] for g in s.g]; s.m = m/m[-1]
    def rho3(s, l, r): return np.interp(np.log(r), s.lx, s.g[s.ls.index(l)], left=0, right=0)   # r^3 rho_l
# ---------- balls ----------
def nodes(x, eps, nR=24, nz=24, big=30.):
    """R and z nodes for one x. returns R[k], s[k,m], z, c, weight including (1/R^3) dR dnu"""
    A = lambda v: np.arcsinh(v/eps); T = lambda q: eps*np.sinh(q)
    # R from Rmin to x, clustered where the ball's far edge passes the centre (R = x/2)
    R0 = x*2e-3; a, b, m = A(2*R0-x), A(x), 0.
    q, w = panels(np.concatenate([np.linspace(a, m, 5), np.linspace(m, b, 5)[1:]]), nR//2); d = T(q); R1 = (x+d)/2; W1 = w*eps*np.cosh(q)/2
    v, wv = panels(np.log([1, 2, 5, 15, 60, max(400., 400*big/x)]), nR); R2 = x*np.exp(v); W2 = wv*R2
    v3, w3 = panels([0., 1/np.exp(np.log(max(400., 400*big/x)))], 8); R3 = x/v3; W3 = w3*R3**2/x
    R = np.concatenate([R1, R2, R3]); W = np.concatenate([W1, W2, W3])
    lo = np.abs(x-R)-R; hi = np.full_like(R, x); la, ha = A(lo), A(hi); mid = np.clip(0., la, ha)
    f = np.linspace(0, 1, 3); e = np.concatenate([la[:, None]+(mid-la)[:, None]*f, mid[:, None]+(ha-mid)[:, None]*f[1:]], 1)
    t, wt = panels(e, nz); s = T(t); ds = wt*eps*np.cosh(t); z = R[:, None]+s
    c = np.clip((x*x+z*z-R[:, None]**2)/(2*x*z), -1, 1)
    big_ = R[:, None] > 1e3*x                                       # stable form of c for huge balls: s^2+2Rs+x^2
    c = np.where(big_, np.clip((x*x+s*(2*R[:, None]+s))/(2*x*z), -1, 1), c)
    return R[:, None], s, z, c, W[:, None]*ds*z/(x*R[:, None])/R[:, None]**3
def mu_ball(B, R, s, z, nr=24, npan=4):
    """mu_l and dmu_l/dz for the ball of radius R centred at z = R+s"""
    lo = np.clip(np.abs(s), B.rmin, B.rmax); hi = np.clip(R+z, B.rmin*1.0000001, B.rmax); L, H = np.log(lo), np.log(np.maximum(hi, lo*1.0000001))
    f = np.linspace(0, 1, npan+1); q, w = panels(L[..., None]+(H-L)[..., None]*f, nr); r = np.exp(q)
    zz, RR, ss = z[..., None], R[..., None], s[..., None]
    c0 = np.clip((ss*(zz+RR)+r*r)/(2*zz*r), -1, 1); dc = (ss*0+zz*zz-r*r+RR*RR)/(2*zz*zz)   # r dc0/dz
    P = {l: Pl(l, c0) for l in range(0, max(B.ls)+2)}; out = []; k = (np.abs(s) < B.rmax)[..., None]
    for l in B.ls:
        g = B.rho3(l, r)*w*k
        K = 2*np.pi*(1-c0) if l == 0 else 2*np.pi*(P[l-1]-P[l+1])/(2*l+1)
        m = (g*K).sum(-1); d = -2*np.pi*(g*P[l]*dc/r).sum(-1)
        if l == 0: m = m+np.where(s < 0, np.interp(np.log(np.maximum(np.abs(s), 1e-300)), B.lx, B.m, left=0, right=1), 0)
        out.append((m, d))
    return out
def dP(l, c): return np.zeros_like(c) if l == 0 else np.polynomial.legendre.legval(c, np.polynomial.legendre.legder([0]*l+[1]))
class Ball:
    """stores mu on the nodes of every x; then any eta is quick"""
    def __init__(s, B, X, eps=.02, fine=1, **k):
        s.B, s.X, s.d = B, X, []
        for x in X:
            R, S, z, c, W = nodes(x, eps, nR=24*fine, nz=24*fine); s.d.append((R, S, z, c, W, mu_ball(B, R, S, z, nr=24*fine)))
    def geo(s, i, l):
        R, S, z, c, W, _ = s.d[i]; x = s.X[i]
        return -H_C(s)/2*W*Pl(l, c)*(z-x*c)/R, H_C(s)/2*W*dP(l, c)*x*(1-c*c)/(R*z)
    def linear(s, H, etas):
        """extra rho_0, rho_2 (linear response), arrays [eta, x]"""
        s.C = H.C; o = np.zeros((2, len(etas), len(s.X)))
        for i in range(len(s.X)):
            R, S, z, c, W, mu = s.d[i]; (m0, d0), (m2, d2) = mu; m0 = np.maximum(m0, 1e-60)
            a0, b0 = s.geo(i, 0); a2, b2 = s.geo(i, 2)
            for j, e in enumerate(etas):
                h, G, Q = H.f(e*m0/R**2)
                o[0, j, i] = (a0*G*d0).sum(); o[1, j, i] = (a2*(G*d2+Q*d0/m0*m2)+b2*G*m2).sum()
        return o
    def full(s, H, eta, lout=(0, 2, 4), nang=16):
        s.C = H.C; ca, wa = GL(2*nang); ca, wa = ca[nang:], 2*wa[nang:]; o = np.zeros((len(lout), len(s.X)))
        for i in range(len(s.X)):
            R, S, z, c, W, mu = s.d[i]; m = 0; d = 0; F = {l: [0, 0] for l in lout}
            for a, w in zip(ca, wa):
                m = sum(q[0]*Pl(l, a) for l, q in zip(s.B.ls, mu)); d = sum(q[1]*Pl(l, a) for l, q in zip(s.B.ls, mu)); ok = m > 1e-60; m = np.where(ok, m, 1e-60)
                h, G, Q = H.f(eta*m/R**2)
                for l in lout: k = (2*l+1)/2*w*Pl(l, a); F[l][0] = F[l][0]+k*h*m*ok; F[l][1] = F[l][1]+k*G*d*ok
            for j, l in enumerate(lout): a_, b_ = s.geo(i, l); o[j, i] = (a_*F[l][1]+b_*F[l][0]).sum()
        return o
def H_C(s): return s.C
# ---------- soft windows ----------
def angk(kind, a, b, ls, lap, n=40):
    """2 pi Int dc P_l(c) w(d)  (or of Laplacian of w), d^2 = a^2+b^2-2abc, window radius 1"""
    a, b = np.broadcast_arrays(a, b); D0 = (a-b)**2; D1 = (a+b)**2; e = 1.
    lo, hi = np.log(e+D0), np.log(e+D1)                             # nodes even in ln(1+d^2)
    if kind == 'gauss': hi = np.minimum(hi, np.log(e+D0+90.))
    q, w = panels(np.stack([lo, (lo+hi)/2, hi], -1), n//2); q1 = np.exp(q); d2 = q1-e
    P4 = np.maximum(4*a*b, 1e-300)[..., None]; y = np.clip((d2-D0[..., None])/P4, 0, 1)*2   # 1-c
    jac = w*q1*2/P4; c = 1-y
    if kind == 'gauss': f = np.exp(-d2/2)*((d2-3) if lap else 1)
    else: f = (12/q1**3-24/q1**4) if lap else 1/q1**2
    return [2*np.pi*(f*Pl(l, c)*jac).sum(-1) for l in ls]
def safe_angk(kind, a, b, ls, lap, n=40):
    out = angk(kind, a, b, ls, lap, n); a, b = np.broadcast_arrays(a, b)
    small = 4*a*b/(1+(a-b)**2) < .5                                 # slowly varying in c: plain Gauss-Legendre in c is exact enough
    if small.any():
        c, w = GL(24); d2 = (a[small]**2+b[small]**2)[:, None]-2*(a[small]*b[small])[:, None]*c
        if kind == 'gauss': f = np.exp(-d2/2)*((d2-3) if lap else 1)
        else: f = (12/(1+d2)**3-24/(1+d2)**4) if lap else 1/(1+d2)**2
        for o, l in zip(out, ls): o[small] = 2*np.pi*(f*Pl(l, c)*w).sum(-1)
    return out
class Soft:
    """log grids: R with step h, z with step h/sub"""
    def __init__(s, B, kind, h=.08, lo=-9., hi=14., n=40):
        s.B, s.h, s.kind = B, h, kind; b = s.b = 1 if kind == 'gauss' else 3
        s.l = np.arange(round((hi-lo)/h)+1)*h+lo; s.x = np.exp(s.l); s.N = len(s.l)
        s.z = np.exp(np.arange((s.N-1)*b+1)*h/b+lo); s.NZ = len(s.z); s.cut = 1.2*h if kind == 'gauss' else 1.05*h
        # mu_l[z, R]: r on a log grid of step h/rb aligned with the others, so the kernel is one table of index differences; r is as fine as the narrowest window kept
        rb = 2 if kind == 'gauss' else 3; j0 = int(np.floor((np.log(B.rmin)-lo)/h*rb)); j1 = int(np.ceil((np.log(B.rmax)-lo)/h*rb)); jr = np.arange(j0, j1+1); r = np.exp(jr*h/rb+lo)
        dz = np.arange(-(s.N-1)*b, s.NZ); dr = np.arange(j0-(s.N-1)*rb, j1+1); s.mu = []; s.LK = {}
        K = safe_angk(kind, np.exp(dz*h/b)[:, None], np.exp(dr*h/rb)[None], B.ls, False, n); j = np.arange(s.N)
        for l, k in zip(B.ls, K):
            g = B.rho3(l, r)*h/rb; m = np.zeros((s.NZ, s.N))
            for i in j: m[:, i] = k[(s.N-1-i)*b:(s.N-1-i)*b+s.NZ, (s.N-1-i)*rb:(s.N-1-i)*rb+len(r)]@g
            s.mu.append(m)
    def lap(s, l):
        if l not in s.LK:
            a = np.exp(np.arange(-(s.N-1), s.N)*s.h); c = np.exp(np.arange(-(s.NZ-1), s.NZ)*s.h/s.b)
            K = np.zeros((len(a), len(c))); ok = a < 1/s.cut        # a = x/R; the sum is not trusted where the window is narrower than the z grid
            K[ok] = safe_angk(s.kind, a[ok][:, None], c[None], [l], True)[0]; s.LK[l] = K
        return s.LK[l]
    def rho(s, F, l, C, ix):
        """extra density from F_l[z,R]"""
        K = s.lap(l); N = s.N; o = np.zeros(len(ix)); j = np.arange(N); zi = np.arange(s.NZ); h = s.h
        T = F*(s.z[:, None]**3)*s.x[None]**-6./s.b                  # dR/R^5 z^2 dz R^-2 in logs
        for n, i in enumerate(ix):
            v = (K[(i-j+N-1)[None], (zi[:, None]-s.b*j[None]+s.NZ-1)]*T).sum(0); q = np.exp((j-i)*h); k = np.where(q > s.cut)[0][0]; o[n] = v.sum()
            m = k+max(1, round((.5 if s.kind != 'gauss' else .2)/h))                               # smaller windows: local, a q^2 + b q^3, q = R/x, matched at the cut
            a, b = np.linalg.solve([[q[k]**2, q[k]**3], [q[m]**2, q[m]**3]], [v[k], v[m]])
            if s.complete: o[n] += a*q[k]**2/(np.exp(2*h)-1)+b*q[k]**3/(np.exp(3*h)-1)
        return -C/(4*np.pi)*o*h*h
    complete = True
    def linear(s, H, etas, ix):
        o = np.zeros((2, len(etas), len(ix))); m0 = np.maximum(s.mu[0], 1e-280)
        for j, e in enumerate(etas):
            h, G, Q = H.f(e*m0/s.x[None]**2); o[0, j] = s.rho(h*m0, 0, H.C, ix); o[1, j] = s.rho(G*s.mu[1], 2, H.C, ix)
        return o
    def full(s, H, eta, ix, lout=(0, 2, 4), nang=16):
        ca, wa = GL(2*nang); ca, wa = ca[nang:], 2*wa[nang:]; F = {l: 0 for l in lout}
        for a, w in zip(ca, wa):
            m = np.maximum(sum(q*Pl(l, a) for l, q in zip(s.B.ls, s.mu)), 1e-280); h, G, Q = H.f(eta*m/s.x[None]**2)
            for l in lout: F[l] = F[l]+(2*l+1)/2*w*Pl(l, a)*h*m
        return np.array([s.rho(F[l], l, H.C, ix) for l in lout])
# ---------- projection ----------
def P4m2(c): return 7.5*(7*c*c-1)*(1-c*c)
def project(x, ls, rho, R, sini=1., ng=500, nu=400, xin=None):
    """axis tilted by i to the line of sight. returns S0, S2 (cos 2phi from the LONG side of an oblate body), DS, A.
    rho_l on grid x is continued by power laws at both ends."""
    lx = np.log(x); g = np.linspace(np.log(max(x[0], 1e-3*min(R))), np.log(max(R)*1.01), ng); rr = np.exp(g)
    q, w = panels(np.linspace(0, 14, 15), nu//14); ch = np.cosh(q); ci = np.sqrt(1-sini**2); cl = np.tanh(q)   # cos(angle to line of sight)
    S0 = 0; S2 = 0; a = g[:, None]+np.log(ch)
    for l, y in zip(ls, rho):
        f = y*x**2; sp = CubicSpline(lx, f); v = sp(np.clip(a, lx[0], lx[-1])); k = np.polyfit(lx[-4:], np.log(np.abs(f[-4:])+1e-300), 1)[0]
        k0 = np.polyfit(lx[:4], np.log(np.abs(f[:4])+1e-300), 1)[0]
        v = v*np.exp(np.clip(k, -9, .9)*np.maximum(a-lx[-1], 0))*np.exp(np.clip(k0, 0, 4)*np.minimum(a-lx[0], 0))
        base = 2*v/ch*w; S0 = S0+(base*Pl(l, ci)*Pl(l, cl)).sum(1)/rr
        if l == 2: S2 = S2+(base*2/24*3*sini**2*3*(1-cl**2)).sum(1)/rr
        if l == 4: S2 = S2+(base*2*2/720*P4m2(ci)*P4m2(cl)).sum(1)/rr
    S2 = -S2                                                        # cos 2phi of the short axis -> of the long side
    c = lambda f: CubicSpline(g, f).antiderivative()(g)
    Sb = 2*(c(S0*rr**2)+S0[0]*rr[0]**2/2)/rr**2; I3 = (c(S2*rr**4)+S2[0]*rr[0]**4/4)/rr**4
    f = lambda v: CubicSpline(g, v*rr**2)(np.log(R))/np.asarray(R)**2
    return f(S0), f(S2), f(Sb-S0), f(6*I3-S2)
# ---------- Sersic ----------
from scipy.special import gammaincinv
SX = np.exp(np.linspace(np.log(1e-5), np.log(1e5), 4001))
def sersic3(n, X=SX):
    """deprojected Sersic, half-light radius 1, mass 1"""
    b = gammaincinv(2*n, .5); S0 = 1/(2*np.pi*n*gamma(2*n)*b**(-2*n)); q, w = panels(np.linspace(0, 16, 17), 24); R = X[:, None]*np.cosh(q)
    return (S0*np.exp(-b*R**(1/n))*b/n*R**(1/n-1)*w).sum(1)/np.pi
def oblate(n, a, q, lmax=8, nang=48):
    """constant axis ratio q, major-axis half-light radius a"""
    c, w = GL(nang); lr = CubicSpline(np.log(SX), np.log(np.maximum(sersic3(n), 1e-300))); m = SX[:, None]*np.sqrt(1-c*c+c*c/q**2)/a
    r = np.exp(lr(np.clip(np.log(m), np.log(SX[0]), np.log(SX[-1]))))/a**3/q; ls = range(0, lmax+1, 2)
    return Body(SX, ls, [(2*l+1)/2*(r*Pl(l, c)*w).sum(1) for l in ls], rmax=3000*a, rmin=1e-5*a)
