"""OPT-023: is the push's energy the information in a noisy reading of the pull? python3 -B OPT-023.py
Units: energy a0^2/(4 pi G), pull E = g/a0, flux D = E/(1+E). Reading: Y = sqrt(snr) X + unit noise. dI/dsnr = mmse/2 (nats)."""
import numpy as np
from scipy.special import ndtr
np.seterr(all="ignore")
target = lambda g: 1/(1+np.sqrt(g))**2
w = lambda E: np.log1p(E)-E/(1+E)
print("A. Error function asked for: I = w(E), snr = E^2  ->  mmse = 2 dw/d(E^2) = 1/(1+E)^2")
for E in (.01, 1., 30.):
    h = 1e-3*E; print(f"   E = {E:5.2f}: slope {2*(w(E+h)-w(E-h))/((E+h)**2-(E-h)**2):.6f}, formula {target(E*E):.6f}, upper bound for a signal of variance 1: {1/(1+E*E):.6f}")
print("   Other choices fail at once: snr = E gives 2E/(1+E)^2, snr = D gives 2D/(1-D), snr = D^2 gives 1/(1-D): all grow from zero load, an error never does.")
print("   The partner E - ln(1+E) with snr = E^2 gives 1/(1+E), above the bound 1/(1+E^2) for E > 1.")
s = np.geomspace(1e-6, 1e6, 4001); q = np.sqrt(s); J = (q+2)/(q*(1+q)**2); d1 = np.exp(2*(np.log1p(q)-1/(1+q)))*J
print(f"   Smoothed signal (noise s = 1/snr, q = sqrt(s)): Fisher information (q+2)/(q(1+q)^2); entropy power concave in s, as Costa's theorem asks: {bool(np.all(np.diff(d1) <= 0))}")
print("\nB. A signal built by hand to have that error: even density, straight lines between nodes plus steps, all weights >= 0")
nod = np.concatenate([[0.], np.geomspace(.02, 1500, 75)]); jm = np.geomspace(.03, 5, 16); nk = len(nod)-1
phi = lambda z: np.exp(-z*z/2)/np.sqrt(2*np.pi)
gs = np.geomspace(1e-4, 1e4, 49)
def ygrid(sg):
    b = np.concatenate([[0], np.geomspace(1e-3, 1500+12*max(sg, 1), 900)]); f = [b, np.arange(0, 60)*sg/6]+[a+np.arange(-48, 49)*sg/6 for a in jm]
    y = np.unique(np.concatenate(f)); y = y[(y >= 0) & (y <= b[-1])]; W = np.zeros_like(y); dy = np.diff(y); W[1:] += dy/2; W[:-1] += dy/2; return y, 2*W
def seg(y, a, b, fa, fb, sg):              # line from fa at a to fb at b, smoothed: value and derivative
    za, zb = (y-a)/sg, (y-b)/sg; m = (fb-fa)/(b-a); dP = np.where(za+zb > 0, ndtr(-zb)-ndtr(-za), ndtr(za)-ndtr(zb)); dp = phi(za)-phi(zb)
    return (fa+m*(y-a))*dP+m*sg*dp, m*dP+(fa*phi(za)-fb*phi(zb))/sg
def hats(k): return [(i, l, r) for i, l, r in ((k-1, 0., 1.), (k, 1., 0.)) if i >= 0]
def basis(y, sg):
    A, Bm = [], []
    for k in range(nk):
        v, d = 0, 0
        for i, l, r in hats(k):
            for a, b, fa, fb in ((nod[i], nod[i+1], l, r), (-nod[i+1], -nod[i], r, l)): V, G = seg(y, a, b, fa, fb, sg); v = v+V; d = d+G
        A.append(v); Bm.append(d)
    for a in jm: V, G = seg(y, -a, a, 1., 1., sg); A.append(V); Bm.append(G)
    return np.array(A).T, np.array(Bm).T
def mom(p):                                # moment p of each piece
    out = []; xg, wg = np.polynomial.legendre.leggauss(4)
    for k in range(nk):
        t = 0
        for i, l, r in hats(k): a, b = nod[i], nod[i+1]; z = (a+b)/2+(b-a)/2*xg; t += 2*(wg*(b-a)/2*(l+(r-l)*(z-a)/(b-a))*z**p).sum()
        out.append(t)
    return np.array(out+[2*a**(p+1)/(p+1) for a in jm])
m0 = mom(0); nrm = 1/m0; m2 = mom(2)*nrm; S = []
for g in gs: sg = 1/np.sqrt(g); y, W = ygrid(sg); A, Bm = basis(y, sg); S.append((sg, y, W, A*nrm, Bm*nrm))
def mm(c):                                 # mmse and its slope in the weights
    V = c@m2; out, jac = [], []
    for sg, y, W, A, Bm in S:
        p = A@c; ok = p > 1e-19; r = np.where(ok, (Bm@c)/np.where(ok, p, 1), 0); g = 1/sg**2
        if sg < 1: out.append(sg**2*(1-sg**2*(W@(r*r*p)))); jac.append(-sg**4*((W*2*r)@Bm-(W*r*r)@A))
        else: m = np.where(ok, y+sg**2*r, 0); out.append(V-W@(m*m*p)); jac.append(m2-(W*2*m*sg**2)@Bm-(W*(m*m-2*m*sg**2*r))@A)
    return np.array(out), np.array(jac)
tg = target(gs)
def res(u):
    e = np.exp(u-u.max()); c = e/e.sum(); return np.concatenate([(mm(c)[0]/tg-1)*300, [(c@m2-1)*300], 1e-3*np.diff(u[:nk], 2)])
def jacf(u):
    e = np.exp(u-u.max()); c = e/e.sum(); C = np.diag(c)-np.outer(c, c); D2 = np.zeros((nk-2, len(u)))
    for i in range(nk-2): D2[i, i:i+3] = (1, -2, 1)
    return np.vstack([mm(c)[1]@C/tg[:, None]*300, (m2@C)[None]*300, 1e-3*D2])
pc = np.concatenate([1/(1+nod[:-1]**2)**2, .02*np.ones(len(jm))]); u0 = np.log(pc*m0/(pc*m0).sum())
u, lam = u0, 1e4; R = res(u); cost = R@R
for it in range(400):                      # damped least squares with short steps in the logarithm of the weights
    K = jacf(u); H = K.T@K; du = -np.linalg.solve(H+lam*np.eye(len(u)), K.T@R); du *= min(1, .7/np.max(abs(du))); Rn = res(u+du); cn = Rn@Rn
    if cn < cost: u, R, cost, lam = u+du, Rn, cn, max(lam/3, 1e-9)
    else: lam *= 5
    if lam > 1e12: break
c = np.exp(u-u.max()); c /= c.sum(); M = mm(c)[0]
print(f"   variance {c@m2:.6f}; worst relative miss of the error function over snr 1e-4 to 1e4 (pulls 0.01 to 100 a0): {np.max(abs(M/tg-1)):.1e}")
def dens(x): x = abs(x); return np.interp(x, nod, np.append(c[:nk]*nrm[:nk], 0.))+sum(cc*n*(x < a) for cc, n, a in zip(c[nk:], nrm[nk:], jm))
print("   density at x = .05 .2 .5 1 2 5 20 100:", *(f"{float(dens(v)):.2e}" for v in (.05, .2, .5, 1, 2, 5, 20, 100)))
print("   steps kept (place: height):", *(f"{a:.2f}: {cc*n:.3f};" for a, cc, n in zip(jm, c[nk:], nrm[nk:]) if cc*n > 5e-3))
print("   second way, by drawing: 300,000 signals and noises, best guess from direct sums over the density")
rng = np.random.default_rng(5); ed = np.unique(np.concatenate([np.linspace(0, 6, 1501), np.geomspace(6, 1500, 1000), jm])); xm = (ed[1:]+ed[:-1])/2; pm = dens(xm)*np.diff(ed); pm /= pm.sum()
N = 300000; ix = rng.choice(len(xm), N, p=pm); X = (xm[ix]+(rng.random(N)-.5)*np.diff(ed)[ix])*rng.choice((-1, 1), N)
for E in (.1, .3, 1., 3., 10.):
    sg = 1/E; Y = X+sg*rng.normal(size=N); yy = np.unique(np.concatenate([np.arange(0, 12, min(sg, 1)/12), np.geomspace(12, 1600, 1000)])); est = np.empty_like(yy)
    for i in range(0, len(yy), 200):
        z = yy[i:i+200, None]; lp = -(z-xm)**2/(2*sg*sg); lm = -(z+xm)**2/(2*sg*sg); mx = np.maximum(lp, lm).max(1, keepdims=True); a, b = np.exp(lp-mx)*pm, np.exp(lm-mx)*pm; est[i:i+200] = ((a-b)@xm)/(a+b).sum(1)
    e2 = (X-np.sign(Y)*np.interp(abs(Y), yy, est))**2; print(f"     E = {E:5.2f}: {e2.mean():.5f} +- {e2.std()/N**.5:.5f}   asked for {target(E*E):.5f}")
print("\nC. Energy that stays in the vacuum: readings, in units a0^2/(4 pi G), and the kappa of each")
for nm, v in (("error left in the pull, E^2 mmse/2 = D^2/2, at zero load", 0.), ("the same at full load", .5), ("error per unit of signal-to-noise, mmse/2, at zero load", .5), ("the spread of the signal, mmse, at zero load", 1.), ("information short of a bell-curve signal's, at full load", 1.)):
    print(f"   {nm:58s} {v:4.1f}  kappa " + (f"{np.sqrt(4*np.pi/v):.2f}" if v else "none"))
E = 1e7; print(f"   check of the last line at E = 1e7: {.5*np.log1p(E*E)-w(E):.5f}")
print("D. The noise: a steady pull read for a time T with noise density N0 has snr = g^2 T/N0, so a0^2 = N0/T.  a0 after 1, 4, 16 times T:", *(f"{T**-.5:.2f}" for T in (1., 4., 16.)))
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
