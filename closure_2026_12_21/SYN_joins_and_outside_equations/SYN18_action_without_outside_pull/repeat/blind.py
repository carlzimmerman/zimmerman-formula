"""Independent program for the size-by-size filtered law. Units G = a0 = 1.
usage: blind.py nu | mu | disc | balls | force   (add 'fine' for a finer grid; 'check' = one-ball test of the 2D code)

nu : exact Mellin inversion. For E(x) = x^p the point mass gives extra = H(p) g^p with H closed form (2F1),
     and the wanted extra T = g(sqrt(1/4+1/g)-1/2) has Mellin transform Gamma(1-2p)Gamma(1+p)/(p Gamma(2-p)),
     so E(x) = (1/2 pi i) Int M(p)/H(p) x^p dp on Re p = 1/4.
2D : curl-free part of P_l F = -sqrt2 l^2 grad div (F smoothed over l): local, so each point needs only a box of
     a few l; Gauss-Legendre panels with modified Bessel kernels, split at the source planes.
"""
import sys, os, tempfile
import numpy as np
from scipy.special import ive, erfcx, erfc, j1
from scipy.interpolate import CubicSpline, BSpline
np.seterr(all='ignore')   # this numpy build raises empty floating-point flags in matmul
S2 = np.sqrt(2.0)
FINE = 'fine' in sys.argv
LX = np.array([-8., -6, -4, -2, 0, 2, 4, 6])
Text = lambda g: 2.0/(1+np.sqrt(1+4/g))            # = g(sqrt(1/4+1/g)-1/2)
alg = lambda g: g+Text(g)

# ---------- nu ----------
def H(p):
    import mpmath as mp
    c = 2/mp.sqrt(mp.pi); A = (4+p)/2
    J = 4*mp.pi*mp.sqrt(2)/6*(2/p)**A*mp.gamma(A)*2**(2-p)*mp.gamma(3-p)*mp.hyp2f1(A, 3-p, 2.5, -1/p)
    return c**p/(2*mp.pi**2)*J*mp.sqrt(mp.pi)*2**(2*p-2)*mp.gamma(p+0.5)/mp.gamma(2-p)

def table():
    import mpmath as mp
    f = os.environ.get('BLIND_TAB', os.path.join(tempfile.gettempdir(), 'blind_E.npz'))
    if not os.path.exists(f):
        mp.mp.dps = 25
        dw = 0.05; w = np.arange(0, 20.0, dw)
        R = []
        for wi in w:
            p = mp.mpc(0.25, wi)
            R.append(complex(mp.gamma(1-2*p)*mp.gamma(1+p)/(p*mp.gamma(2-p))/H(p)))
        R = np.array(R)
        np.savez(f, w=w, R=R, H0=float(H(mp.mpf('1e-9'))), H5=float(H(mp.mpf('0.5'))))
    d = np.load(f); w, R = d['w'], d['R']
    lx = np.arange(-30, 30.01, 0.1)
    wt = np.full(len(w), w[1]); wt[0] /= 2
    E = np.array([np.sum(wt*(R*np.exp((0.25+1j*w)*v)).real)/np.pi for v in lx])
    return lx, E, d
_sp = None
def lnE(lx):
    global _sp
    if _sp is None:
        t, E, d = table(); _sp = CubicSpline(t, np.log(E)), float(d['H0']), float(d['H5'])
    s, h0, h5 = _sp
    r = s(np.clip(lx, -28, 28))
    r = np.where(lx < -28, 0.5*lx-np.log(h5), r)
    return np.where(lx > 28, -np.log(h0), r)

def radial_matrix(du, lo=-11., hi=3.5):
    """W[u,u']: (P_l f)(u) = sum W f(u'), radial vector field, lengths in l, log grid (derivative of the l=1 heat kernel)"""
    lu = np.arange(lo, hi, du); u = np.exp(lu); z = np.outer(u, u)
    zz = np.maximum(z, 1e-3)
    i1 = np.where(z > 1e-3, np.exp(-zz)*0+(0.5*(1+np.exp(-2*zz))/zz-0.5*(1-np.exp(-2*zz))/zz**2), z/3*np.exp(-z))
    i0 = np.where(z > 1e-3, 0.5*(1-np.exp(-2*zz))/zz, np.exp(-z))
    small = z < 0.05                                   # series where the closed form cancels
    i1 = np.where(small, z/3*(1+z**2/10+z**4/280)*np.exp(-z), i1)
    U, V = u[:, None], u[None, :]
    G = (2*np.pi)**-1.5*np.exp(-0.5*(U-V)**2)
    # l d/dl [l^-3 e^{-(r^2+r'^2)/2l^2} i1(z)] ; z i1' = z i0 - 2 i1
    W = -S2*4*np.pi*V**3*du*G*((-3+U**2+V**2)*i1-2*(z*i0-2*i1))
    return lu, u, W

def cmd_nu():
    t, E, d = table()
    print('NU: H(0)=%.8f  H(1/2)=%.8f ; tail of integrand |M/H| at w=5,10,15,19.9: %s' % (
        d['H0'], d['H5'], ' '.join('%.1e' % abs(d['R'][int(round(v/0.05))]) for v in (5, 10, 15, 19.9))))
    print('deep limit E/sqrt(x)=%.6f  strong limit E=%.6f' % (1/d['H5'], 1/d['H0']))
    x = np.exp(LX); print('ln x      ', ' '.join('%9.0f' % v for v in LX))
    print('E/simple  ', ' '.join('%9.6f' % v for v in np.exp(lnE(LX))/Text(x)))
    tt = np.linspace(-13.8, 13.8, 2000); print('E increasing on 1e-6..1e6:', bool(np.all(np.diff(lnE(tt)) > 0)))
    for du in (0.06, 0.03):
        lu, u, W = radial_matrix(du); lg = np.linspace(np.log(1e-4), np.log(1e4), 41); res = []
        ju = np.where(u < 22)[0]
        for g in np.exp(lg):                                # r=1, M=g, l=1/u
            lS = np.log(2/np.sqrt(np.pi))+lu[None, :]-0.5*u[None, :]**2+np.log(g)+2*lu[ju][:, None]
            res.append(du*np.sum(W[ju]*np.exp(lnE(lS)))/Text(g)-1)
        res = np.array(res); g = np.exp(lg)
        print('real-space check du=%.2f: max |residual| of extra %.2e, of total a %.2e' % (du, abs(res).max(), abs(res*Text(g)/alg(g)).max()))

# ---------- mu ----------
def cmd_mu():
    out = []
    for du, dk in ((0.05, 0.7), (0.04, 0.7), (0.04, 0.5)):
        lu, u, W = radial_matrix(du); n = len(lu); ju = np.where(u < 22)[0]
        n0 = int(round(lu[0]/du))
        lr = np.arange(-7.5, 9.0, 0.3); ir = np.round(lr/du).astype(int); lr = ir*du
        lmin = ir.min()-(n0+n); lmax = ir.max()-n0+1
        cache = {}
        def Sl(il):                                          # P_l a (inward positive) on the u grid, l = exp(il*du)
            if il not in cache:
                l = np.exp(il*du); r = l*u
                cache[il] = 2/np.sqrt(np.pi)*u*np.exp(-u*u/2)/l**2+W@Text(1/r**2)
            return cache[il]
        kn = np.arange(-20, 20+dk/2, dk); nb = len(kn)       # cubic B-splines for ln b(ln x)
        tk = np.concatenate([[kn[0]-dk*(3-i) for i in range(3)], kn, [kn[-1]+dk*(i+1) for i in range(3)]])
        nb = len(tk)-4
        rows = []; smin = 1e9
        for i, r in zip(ir, np.exp(lr)):
            X = np.array([Sl(i-(n0+j)) for j in ju]); smin = min(smin, (X/abs(X).max(axis=1)[:, None])[:, u < 5].min())
            w = W[ju]*du
            k = abs(w) > 1e-16
            rows.append((1/r**2, X[k], w[k]))
        def bfun(c, lx): 
            return np.exp(BSpline(tk, c, 3)(np.clip(lx, kn[0], kn[-1])))
        c = np.full(nb, 0.0)
        for it in range(25):
            A = []; y = []
            for g, X, w in rows:
                ax = np.abs(X)+1e-300; lx = np.clip(np.log(ax), kn[0], kn[-1]-1e-9)
                b = bfun(c, lx); f = (lx-kn[0])/dk; q = f.astype(int); f -= q
                sg = np.sign(X)
                if g > 1: val = np.sum(w*sg*ax*b/(b+ax)); r0 = (val-Text(g))/Text(g); dv = w*sg*ax**2/(b+ax)**2*b/Text(g)
                else:     val = np.sum(w*sg*ax**2/(b+ax)); r0 = val/g-1; dv = -w*sg*ax**2/(b+ax)**2*b/g
                B = [(1-f)**3/6, (3*f**3-6*f**2+4)/6, (-3*f**3+3*f**2+3*f+1)/6, f**3/6]
                A.append(sum(np.bincount(q+m, dv*B[m], nb) for m in range(4))); y.append(r0)
            A = np.array(A); y = np.array(y)
            reg = 1e-5*np.diff(np.eye(nb), 2, axis=0)
            dc = np.linalg.lstsq(np.vstack([A, reg]), -np.concatenate([y, reg@c]), rcond=None)[0]
            c = c+np.clip(dc, -1, 1)
            if abs(dc).max() < 1e-9: break
        gg = np.array([q[0] for q in rows]); ok = (gg > 0.99e-4) & (gg < 1.01e4)
        tot = np.where(gg > 1, y*Text(gg), y*gg)/alg(gg)
        x = np.exp(LX); mu = x/(bfun(c, LX)+x)
        t = np.linspace(-12, 12, 4001); Q = np.exp(2*t)/(bfun(c, t)+np.exp(t))
        print('MU du=%.2f knots %.1f: iterations %d; smallest S/Smax for u<5: %.1e' % (du, dk, it+1, smin))
        print('  max residual, g 1e-4..1e4: %.2e of the smaller of (extra, g_N); %.2e of total a' % (abs(y[ok]).max(), abs(tot[ok]).max()))
        print('  ln x     ', ' '.join('%10.0f' % v for v in LX)); print('  mu       ', ' '.join('%10.6f' % v for v in mu))
        print('  mu(1+x)/x', ' '.join('%10.6f' % v for v in mu*(1+x)/x)); print('  1-mu     ', ' '.join('%10.6f' % v for v in 1-mu))
        ds = np.diff(np.log(Q))/np.diff(t)
        print('  x mu strictly increasing: %s; d ln(x mu)/d ln x between %.4f and %.4f' % (bool(ds.min() > 0), ds.min(), ds.max()))

# ---------- 2D machinery ----------
def panels(edges, h, n):
    """Gauss-Legendre nodes on [edges] cut at every edge and into pieces no longer than h"""
    xg, wg = np.polynomial.legendre.leggauss(n); X = []; Wt = []
    for a, b in zip(edges[:-1], edges[1:]):
        if b-a <= 1e-12*max(1, abs(b)): continue
        m = int(np.ceil((b-a)/h)); e = np.linspace(a, b, m+1); d = (b-a)/m/2
        X.append(((e[:-1]+d)[:, None]+d*xg).ravel()); Wt.append(np.tile(d*wg, m))
    return np.concatenate(X), np.concatenate(Wt)
NG = 10 if FINE else 7; HP = 1.0 if FINE else 1.4; CUT = 7.5; DL = 0.1 if FINE else 0.2

def unit(SR, SZ):
    S = np.sqrt(SR**2+SZ**2)+1e-300; e = np.exp(lnE(np.log(S)))/S
    return e*SR, e*SZ

def extra_l(F, R, z, s, zcuts):
    """-sqrt2 s^2 grad div (F smoothed over s) at (R,z); returns (a_R, a_z). F(R',z') -> (F_R,F_z) on the tensor grid"""
    lo, hi = z/s-CUT, z/s+CUT
    e = [lo]+sorted(q/s for q in zcuts if lo < q/s < hi)+[hi]
    zp, wz = panels(e, HP, NG); r = R/s
    rp, wr = panels([max(0, r-CUT), r+CUT], HP, NG)
    FR, FZ = F(rp*s, zp*s)
    d = z/s-zp; g = np.exp(-d*d/2)/np.sqrt(2*np.pi)*wz
    q = r*rp; I0 = ive(0, q); I1 = ive(1, q); k = wr*rp*np.exp(-0.5*(r-rp)**2)
    aR = (k*((r*r+rp*rp)*I1-2*q*I0))@(FR@g)+(k*(rp*I1-r*I0))@(FZ@(-d*g))
    aZ = (k*(rp*I0-r*I1))@(FR@(-d*g))+(k*I0)@(FZ@((d*d-1)*g))
    return -S2*aR, -S2*aZ

def ballS(l, M, eps, z0):
    s2 = l*l+eps*eps; c = 4*np.pi*S2*l*l*M/(2*np.pi*s2)**1.5/s2
    def f(R, z):
        e = -c*np.exp(-R*R/2/s2)[:, None]*np.exp(-(z-z0)**2/2/s2)[None, :]
        return R[:, None]*e, (z-z0)[None, :]*e
    return f

def combo(l, balls, minus):
    """extra field source for all balls together, less that of each group in 'minus'"""
    fs = [ballS(l, *b) for b in balls]
    def F(R, z):
        s = [f(R, z) for f in fs]
        a, b = unit(sum(q[0] for q in s), sum(q[1] for q in s))
        for i in minus:
            p, q = unit(*s[i]); a = a-p; b = b-q
        return a, b
    return F

def lgrid(lo, hi): 
    n = int(np.ceil(np.log(hi/lo)/DL)); g = np.linspace(np.log(lo), np.log(hi), n+1); w = np.full(n+1, g[1]-g[0]); w[[0, -1]] /= 2
    return np.exp(g), w

def sphere_avg(balls, minus, lo, hi, na):
    c, wc = np.polynomial.legendre.leggauss(na); L, wl = lgrid(lo, hi); tot = 0; cuts = [b[2] for b in balls]
    for l, w in zip(L, wl):
        F = combo(l, balls, minus)
        for ci, wi in zip(c, wc):
            si = np.sqrt(1-ci*ci); aR, aZ = extra_l(F, si, ci, l, cuts); tot += w*wi/2*(-(aR*si+aZ*ci))
    return tot

def cmd_check():
    for y in (0.01, 1., 100.):
        v = sphere_avg([(y, 0.02, 0.)], [], 0.003, 1000., 2)
        print('CHECK one ball (softening 0.02) g_N=%g: extra/wanted-1 = %.2e' % (y, v/Text(y)-1), flush=True)

def cmd_balls():
    na = 24 if FINE else 14
    print('BALLS (per cent change of the body\'s own averaged extra pull at r=1)')
    for y, Hh, D in ((.01, 1, 10), (.01, 10, 30), (1, 1, 10), (1, 10, 10), (1, 10, 30), (1, 10, 100)):
        M = Hh*y*D*D
        own = sphere_avg([(y, .05, 0.)], [], .0075, 200., 2)
        ch = sphere_avg([(y, .05, 0.), (M, .05*D, float(D))], [0, 1], .0075, 200.*D, na)
        print('y=%5.2f H=%3g D=%4g : own extra %.6f (point %.6f)  change %+.4f per cent' % (y, Hh, D, own, Text(y), 100*ch/own), flush=True)

def cmd_force():
    print('FORCE'); D = 1.0; eps = .02*D
    for q in (1., .1, .01):
        M = 1e-8*D*D; m = q*M; balls = [(M, eps, 0.), (m, eps, D)]; f = []
        L, wl = lgrid(.003*D, 300*D)
        for mass, z, me in ((m, D, 1), (M, 0., 0)):   # 'me': a ball's own field exerts no net force on itself, drop it
            t = 0
            for l, w in zip(L, wl):
                s = np.hypot(l, eps); t += w*(l/s)**2*extra_l(combo(l, balls, [me]), 0., z, s, [0., D])[1]
            f.append(mass*t)
        N = m*M/D**2; fm = -f[0]+N; fM = f[1]+N; ref = 2/3*((M+m)**1.5-M**1.5-m**1.5)/D
        print('m/M=%5.2f : force on m / formula = %.5f ; on M / formula = %.5f ; sum/force = %+.1e ; Newton share %.1e' % (q, fm/ref, fM/ref, (fm-fM)/fm, N/ref), flush=True)

def cmd_disc():
    h = .15; Rp = np.array([.5, 1, 2, 3, 5, 8]); L, wl = lgrid(.02, 1500.)
    k = np.arange(5e-4, 2000, 1e-3); dk = 1e-3
    gN1 = np.array([np.sum(k*j1(k*R)/(1+k*k)**1.5/(1+k*h))*dk for R in Rp])
    print('DISC gN R^2/M :', ' '.join('%.6f' % v for v in gN1*Rp**2))
    def discS(l, M):
        def f(R, z):
            r = R/l; X = 45./l; dR = np.zeros((len(R))); rho = dR.copy()
            for i, ri in enumerate(r):
                a, b = max(0, ri-8), min(ri+8, X)
                if a >= b: continue
                p, w = panels([a, b], min(1., 3./l), 10); kk = w*p*np.exp(-p*l-.5*(ri-p)**2)/(2*np.pi); I0 = ive(0, ri*p); I1 = ive(1, ri*p)
                rho[i] = kk@I0; dR[i] = kk@(p*I1-ri*I0)/l
            # vertical: exp(-|z|/h)/2h smoothed over l
            az = np.abs(z); t = l/h
            G = np.exp(-az**2/2/l**2)
            A1 = (t-az/l)/S2; A2 = (t+az/l)/S2
            e1 = np.where(A1 > 0, G*erfcx(np.maximum(A1, 0)), np.exp(np.minimum(t*t/2-az/h, 700)*(A1 <= 0))*erfc(np.minimum(A1, 0)))
            e2 = G*erfcx(A2)
            Z = (e1+e2)/(4*h); dZ = np.sign(z)*(e2-e1)/(4*h*h)
            c = 4*np.pi*S2*l*l*M
            return c*np.outer(dR, Z), c*np.outer(rho, dZ)
        return f
    a = np.zeros(len(Rp))                               # with E(x) = x the filters must give back Newton's field
    for l, w in zip(L, wl):
        a += w*np.array([-extra_l(discS(l, 1.), R, 0., l, [0.])[0] for R in Rp])
    print('check, E(x)=x returns g_N to:', ' '.join('%+.1e' % v for v in a/gN1-1), flush=True)
    for y0 in (.1, 1., 10.):
        a = np.zeros(len(Rp))
        for l, w in zip(L, wl):
            S = discS(l, y0); F = lambda R, z: unit(*S(R, z))
            a += w*np.array([-extra_l(F, R, 0., l, [0.])[0] for R in Rp])
        g = gN1*y0
        print('y0=%4g R/Rd %s : log10 v ratio %s' % (y0, ' '.join('%g' % v for v in Rp), ' '.join('%+.5f' % v for v in .5*np.log10((g+a)/alg(g)))), flush=True)

if __name__ == '__main__':
    globals()['cmd_'+sys.argv[1]]()
