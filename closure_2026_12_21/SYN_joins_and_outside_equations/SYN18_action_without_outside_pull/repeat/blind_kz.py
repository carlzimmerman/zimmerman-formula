"""Form Q: extra vertical and in-plane pull above an exponential disc, with the filter code and nu table of blind.py.
Internal units: lengths in Rd, G = a0 = 1."""
import numpy as np
from scipy.special import j0, j1, ive, erfc, erfcx
import blind as B
G = 4.30091e-6; KPC = 3.0857e19; Rd, hk, Sig0 = 2.5, 0.3, 800e6
R, z, h = 8.122/Rd, 1.1/Rd, hk/Rd
S2 = B.S2

def disc(l, M):
    """P_l g_N (inward) of rho = M/(2 pi) e^-R e^{-|z|/h}/(2h)"""
    def f(Rg, zg):
        rho = np.zeros(len(Rg)); dR = np.zeros(len(Rg))
        for i, ri in enumerate(Rg/l):
            a, b = max(0, ri-8), min(ri+8, 45/l)
            if a >= b: continue
            p, w = B.panels([a, b], min(1., 3/l), 10); k = w*p*np.exp(-p*l-.5*(ri-p)**2)/(2*np.pi)
            i0, i1 = ive(0, ri*p), ive(1, ri*p); rho[i] = k@i0; dR[i] = k@(p*i1-ri*i0)/l
        az = np.abs(zg); t = l/h; g = np.exp(-az**2/2/l**2); A = (t-az/l)/S2
        e1 = np.where(A > 0, g*erfcx(np.maximum(A, 0)), np.exp(np.where(A > 0, 0, t*t/2-az/h))*erfc(np.minimum(A, 0)))
        e2 = g*erfcx((t+az/l)/S2); c = 4*np.pi*S2*l*l*M
        return c*np.outer(dR, (e1+e2)/(4*h)), c*np.outer(rho, np.sign(zg)*(e2-e1)/(4*h*h))
    return f

def run(lo, hi, ys):
    L, w = B.lgrid(lo, hi); out = np.zeros((1+len(ys), 2))
    for l, wl in zip(L, w):
        S = disc(l, 1.)
        store = {}
        def src(y):
            def F(a, b):
                if 'S' not in store: store['S'] = S(a, b)
                q = store['S']; return q if y is None else B.unit(y*q[0], y*q[1])
            return F
        for i, y in enumerate([None]+ys): out[i] -= wl*np.array(B.extra_l(src(y), R, z, l, [0.]))
    return out                                          # toward the centre, toward the plane

M = 2*np.pi*Sig0*Rd**2
a0 = np.array([9.3603e-11, 1.1312e-10])*KPC/1e6         # (km/s)^2/kpc
ys = list(G*M/Rd**2/a0); u = G*M/Rd**2; pc = 1/(2*np.pi*G)/1e6
dk = 5e-4; k = np.arange(dk/2, 1500, dk); d = 1-(k*h)**2; s = (1+k*k)**-1.5
gz = np.sum(j0(k*R)*s*k*(np.exp(-k*z)-np.exp(-z/h))/d)*dk*u
gR = np.sum(j1(k*R)*s*k*(np.exp(-k*z)-k*h*np.exp(-z/h))/d)*dk*u
print('M/Rd^2 in a0: canonical %.5f alt %.5f' % tuple(ys))
print('direct Newton: vertical %.4f Msun/pc^2 ; in-plane %.3f (km/s)^2/kpc' % (gz*pc, gR))
for name, ng, hp, dl, lo, hi in (('coarse', 7, 1.4, .2, .008, 1000.), ('fine', 10, 1., .1, .008, 1000.), ('fine, wider sizes', 10, 1., .1, .003, 4000.)):
    B.NG, B.HP, B.DL = ng, hp, dl; o = run(lo, hi, ys)
    print('%s (l %.4g to %.4g kpc)' % (name, lo*Rd, hi*Rd))
    print('  E(x)=x    : vertical %.4f ; in-plane %.3f' % (o[0, 1]*u*pc, o[0, 0]*u))
    for i, n in enumerate(('canonical', 'alt')):
        print('  %-10s: extra vertical %.4f Msun/pc^2 ; extra in-plane %.3f (km/s)^2/kpc' % (n, o[i+1, 1]*a0[i]*pc, o[i+1, 0]*a0[i]), flush=True)
