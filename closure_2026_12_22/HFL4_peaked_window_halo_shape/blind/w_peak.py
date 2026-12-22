"""Peaked windows. rho_s = a, L = Lap a, u = eta a sqrt(s), c = -s L/(3a), extra energy density a^2 e(u) w(c), w = max(c,0)^m.
 P1 = d/da = a [2 e w + u e' w - c e w'],  P2 = d/dL = -(s/3) a e w',  rho_extra = -(1/2) Int ds [ (Lap G_s)*P1 + (Lap Lap G_s)*P2 ].
Lengths in any unit, visible mass 1, eta = G M/(L^2 a0). R = sqrt(s)."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../HFL2_window_law_halo_shape/blind'))
from w_law import *
C0 = (2*np.pi)**-1.5
class EU:
    """e(u) from the point-mass condition: a power u^-p gives a pull T(p) x^(2p-2); Mellin transform of nu-1"""
    def __init__(s, m, tau=30., n=6001):
        s.m = m; top = 9. if m == 0 else np.sqrt(3.); s.z, s.w = panels(np.linspace(0, top, 13), 24)
        t, dt = np.linspace(-tau, tau, n, retstep=True); s.p0 = .75; p = s.p0+1j*t
        N = 2*.25*4**p/(2*p)*np.exp(loggamma(1-p)+loggamma(p-.5)-loggamma(.5)); Rr = N/s.T(p); s.tail = np.abs(Rr[0])/np.abs(Rr).max()
        s.l = np.linspace(-60, 40, 4001); K = [Rr, -p*Rr, p*p*Rr]; o = []
        ph = np.exp(-np.outer(s.l, 1j*t))
        for k in K: o.append((ph@k).real*np.exp(-s.p0*s.l)*dt/(2*np.pi))
        lo = s.l < -10; u = np.exp(s.l); co = [(1/s.T(np.array([.5+0j]))[0].real, .5), (-.5/s.T(np.array([0j]))[0].real, 0.), (.125/s.T(np.array([-.5+0j]))[0].real, -.5)]; s.weak = co
        S = [sum(a*(-q)**k*u**-q for a, q in co) for k in range(3)]; i = np.argmin(np.abs(s.l+10)); s.join = [float(a[i]/b[i]-1) for a, b in zip(o, S)]
        s.sp = [CubicSpline(s.l, np.where(lo, b, a)*np.exp(s.l/2)) for a, b in zip(o, S)]
    def T(s, p):
        z = s.z; t = z*z; p = np.asarray(p, complex)[:, None]; b = 1-p; m = s.m; c = 1-t/3
        if m == 0: Q = (2-p)*np.exp(-b*t/2)
        else:
            f1 = -b/2*c**(m-1)-(m-1)/3*c**(m-2); f2 = b*b/4*c**(m-1)+b*(m-1)/3*c**(m-2)+((m-1)*(m-2)/9*c**(m-3) if m > 2 else 0)
            Q = np.exp(-b*t/2)*((2-p)*c**m-m*c**m-m/3*(6*f1+4*t*f2))
        Q = Q*C0**b; y = t/2; al = .5-p
        # exp(-y) 1F1(al; 3/2; y) = 1F1(3/2-al; 3/2; -y); the first form has the milder series here
        S = np.ones(np.broadcast_shapes(al.shape, y.shape), complex); q = S.copy()
        for k in range(1, 260): q = q*(al+k-1)/(1.5+k-1)*y/k; S = S+q
        return 4*np.pi*C0*2**al[:, 0]*np.exp(loggamma(1.5-p[:, 0]))*(4*np.pi*t*Q*np.exp(-y)*S*s.w).sum(1)
    def f(s, u):
        l = np.log(np.maximum(u, 1e-300)); k = np.exp(-l/2); i = np.clip(l, -60, 40); return [q(i)*k for q in s.sp]
class Newt:
    """known answer: e = 1, m = 0 returns the visible mass itself"""
    m = 0
    def f(s, u): return [1+0*u, 0*u, 0*u]
def kern(a, b, ls, k, n=40):
    """2 pi Int dc P_l(c) times w, Lap w, Lap Lap w (k = 0, 1, 2), w = exp(-d^2/2)"""
    a, b = np.broadcast_arrays(a, b); D0 = (a-b)**2; lo = np.log(1+D0); hi = np.minimum(np.log(1+(a+b)**2), np.log(1+D0+90.)); poly = (lambda d: 1, lambda d: d-3, lambda d: d*d-10*d+15)[k]
    q, w = panels(np.stack([lo, (lo+hi)/2, hi], -1), n//2); q1 = np.exp(q); d2 = q1-1; P4 = np.maximum(4*a*b, 1e-300)[..., None]; y = np.clip((d2-D0[..., None])/P4, 0, 1)*2; f = np.exp(-d2/2)*poly(d2)*w*q1*2/P4
    out = [2*np.pi*(f*Pl(l, 1-y)).sum(-1) for l in ls]; sm = 4*a*b/(1+D0) < .5
    if sm.any():
        c, w = GL(24); d2 = (a[sm]**2+b[sm]**2)[:, None]-2*(a[sm]*b[sm])[:, None]*c; f = np.exp(-d2/2)*poly(d2)*w
        for o, l in zip(out, ls): o[sm] = 2*np.pi*(f*Pl(l, c)).sum(-1)
    return out
class Peak:
    def __init__(s, B, h=.08, lo=-7., hi=12., cut=1.2):
        s.B, s.h = B, h; s.N = N = round((hi-lo)/h)+1; s.x = np.exp(np.arange(N)*h+lo); s.cut = cut*h; s.K = {}
        j0 = int(np.floor((np.log(B.rmin)-lo)/h*2)); j1 = int(np.ceil((np.log(B.rmax)-lo)/h*2)); r = np.exp(np.arange(j0, j1+1)*h/2+lo); dz = np.exp(np.arange(-(N-1), N)*h); dr = np.exp(np.arange(j0-(N-1)*2, j1+1)*h/2); s.f = []
        for k in (0, 1):                                            # a_l[z,R] and L_l[z,R]
            K = kern(dz[:, None], dr[None], B.ls, k); q = []
            for l, kk in zip(B.ls, K):
                g = B.rho3(l, r)*h/2; m = np.zeros((N, N))
                for i in range(N): m[:, i] = kk[N-1-i:2*N-1-i, (N-1-i)*2:(N-1-i)*2+len(r)]@g
                q.append(C0*m*s.x[None]**(-3.-2*k))
            s.f.append(q)
        s.R2 = s.x[None]**2
    def lap(s, l, k):
        if (l, k) not in s.K:
            a = np.exp(np.arange(-(s.N-1), s.N)*s.h); M = np.zeros((len(a), len(a))); ok = a < 1/s.cut; M[ok] = kern(a[ok][:, None], a[None], [l], k)[0]; s.K[l, k] = M
        return s.K[l, k]
    def rho(s, P1, P2, l, ix):
        N = s.N; j = np.arange(N); z = np.arange(N)[:, None]; o = np.zeros(len(ix)); T1, T2 = P1*s.x[:, None]**3*s.x[None]**-3., P2*s.x[:, None]**3*s.x[None]**-5.; K1, K2 = s.lap(l, 1), s.lap(l, 2)
        for n, i in enumerate(ix):
            I = (i-j+N-1)[None], z-j[None]+N-1; v = (K1[I]*T1+K2[I]*T2).sum(0); o[n] = v.sum(); q = np.exp((j-i)*s.h); k = np.where(q > s.cut)[0][0]; m = k+max(1, round(.2/s.h))
            a, b = np.linalg.solve([[q[k]**2, q[k]**3], [q[m]**2, q[m]**3]], [v[k], v[m]]); s.small = (a*q[k]**2/(np.exp(2*s.h)-1)+b*q[k]**3/(np.exp(3*s.h)-1))/v.sum(); o[n] *= 1+s.small
        return -C0*s.h**2*o
    def terms(s, E, eta, a, L):
        """local P1, P2 and the pieces for a small change; zero where the density has run out"""
        ok = a > 1e-250; a = np.where(ok, a, 1.); c = np.where(ok, np.minimum(-s.R2*L/(3*a), 1.), -1.); m = E.m; e, e1, e2 = E.f(eta*a*s.x[None])
        if m == 0: w, w1, w2 = ok*1., 0*c, 0*c
        else: q = np.maximum(c, 0)*ok; w, w1, w2 = q**m, m*q**(m-1), m*(m-1)*q**(m-2)
        return a*ok, c, w, w1, w2, e, e1, e2
    def linear(s, E, etas, ix):
        (a0, a2), (L0, L2) = s.f; o = np.zeros((2, len(etas), len(ix)))
        for j, eta in enumerate(etas):
            a, c, w, w1, w2, e, e1, e2 = s.terms(E, eta, a0, L0); d = a2*(a > 0); dc = (-s.R2*L2/3-c*a2)*(a > 0)      # dc = a x change of c
            o[0, j] = s.rho(a*(2*e*w+e1*w-c*e*w1), -s.R2/3*a*e*w1, 0, ix)
            o[1, j] = s.rho(d*(2*e*w+e1*w-c*e*w1)+d*(2*e1*w+e2*w-c*e1*w1)+dc*(e*w1+e1*w1-c*e*w2), -s.R2/3*(d*(e+e1)*w1+dc*e*w2), 2, ix)
        return o
    def full(s, E, eta, ix, lout=(0, 2, 4), nang=16):
        ca, wa = GL(2*nang); ca, wa = ca[nang:], 2*wa[nang:]; F = {l: [0, 0] for l in lout}; s.over = 0.
        for t, wt in zip(ca, wa):
            A = sum(q*Pl(l, t) for l, q in zip(s.B.ls, s.f[0])); LL = sum(q*Pl(l, t) for l, q in zip(s.B.ls, s.f[1]))
            a, c, w, w1, w2, e, e1, e2 = s.terms(E, eta, A, LL); p1 = a*(2*e*w+e1*w-c*e*w1); p2 = -s.R2/3*a*e*w1
            for l in lout: k = (2*l+1)/2*wt*Pl(l, t); F[l][0] = F[l][0]+k*p1; F[l][1] = F[l][1]+k*p2
        return np.array([s.rho(*F[l], l, ix) for l in lout])
def pick(S, a, b, st=1): return np.where((S.x > a*.999) & (S.x < b*1.001))[0][::st]
