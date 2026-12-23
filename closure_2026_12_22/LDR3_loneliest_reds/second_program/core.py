"""The law, the Jeans step for any number profile, and the one-line fit. No data is read here.
Law: g^2/(a0+g) = gN, held mass a point. Isotropic orbits: S(R) sig^2(R) = 2 int_R n(r) g(r) sqrt(r^2-R^2) dr, S(R) = 2 int_R n(r) r dr/sqrt(r^2-R^2).
Fit: dv ~ (1-f) Gauss(0, sig_i^2+e^2) + f/(2V); sig_i from M_i = exp(a + b (m_i-11)) H_i M*_i; f free in 4 rings x 3 star masses; weight of a pair 1/(pairs of its host)."""
from lib import *
from scipy.optimize import minimize
from scipy.special import erf
V = 2000.; RINGS = np.array([30., 75., 130., 200., 300.]); LM = np.arange(8.6, 15.21, .05); RG = np.exp(np.linspace(np.log(25.), np.log(320.), 28))
def lawg(M, r, a0): y = G*M*MSUN/(r*KPC)**2; return y/2 + np.sqrt(y*y/4 + a0*y)
def dens(p):
    """number density; p = (g,) one power, or (g1, g2, rb, s) smooth break"""
    if len(p) == 1: return lambda r: (r/100.)**-p[0]
    g1, g2, rb, s = p; return lambda r: (r/rb)**-g1*(1 + (r/rb)**s)**(-(g2 - g1)/s)
def table(p, a0, beta=0., rout=1e6, law=None):
    """ln sig_los (km/s) on RG x LM"""
    n = dens(p); T = np.zeros((len(RG), len(LM))); M = 10**LM; x = np.linspace(0, 1, 801); w = np.full(801, 1.); w[1:-1:2] = 4; w[2:-1:2] = 2; law = law or lawg
    if beta:
        lr = np.linspace(np.log(20.), np.log(rout), 3001); r = np.exp(lr); gg = law(M[:, None], r[None], a0); y = n(r)*r**(2*beta + 1)*gg*KPC/1e6; cum = np.cumsum((y[:, 1:] + y[:, :-1])[:, ::-1]/2*np.diff(lr), 1)[:, ::-1]; cum = np.c_[cum, 0*cum[:, :1]]; s2 = cum/(n(r)*r**(2*beta))
    for k, R in enumerate(RG):
        tm = np.arccosh(rout/R); t = tm*x**2; jac = tm*2*x/800/3*w; ch = np.cosh(t); r = R*ch; q = n(r); S = (q*r*jac).sum()
        if not beta: T[k] = ((q*(R*np.sinh(t))**2*jac)[None]*law(M[:, None], r[None], a0)).sum(1)*KPC/1e6/S
        else: T[k] = np.array([((q*r*jac)*(1 - beta/ch**2)*np.interp(np.log(r), lr, z)).sum() for z in s2])/S
    return .5*np.log(T)
def sr_draw(p, R, M, a0, rng):
    """for invented speeds: 3-D radius drawn for each pair from the profile, then a one-dimensional speed there (isotropic Jeans)"""
    key = (p, a0); lr = np.linspace(np.log(20.), np.log(3e4), 1200); r = np.exp(lr); n = dens(p)
    if key not in _sr:
        rr = np.exp(np.linspace(np.log(20.), np.log(1e6), 3000)); gg = lawg((10**LM)[:, None], rr[None], a0); y = n(rr)*gg*rr*KPC/1e6; d = np.log(rr[1]/rr[0]); cum = np.cumsum((y[:, 1:] + y[:, :-1])[:, ::-1]/2*d, 1)[:, ::-1]; cum = np.c_[cum, 0*cum[:, :1]] ; s2 = cum/n(rr); _sr[key] = np.array([np.interp(lr, np.log(rr), z) for z in .5*np.log(np.maximum(s2, 1e-3))])
    A = _sr[key]; tg = np.linspace(0, 1, 400)[1:]**1.5*np.arccosh(3e4/30.); out = np.empty(len(R)); u = rng.random(len(R))
    ch = np.cosh(tg)[None]; rad = R[:, None]*ch; w = n(rad)*rad*np.gradient(tg)[None]; c = np.cumsum(w, 1); c /= c[:, -1:]; j = (c < u[:, None]).sum(1); r3 = rad[np.arange(len(R)), np.minimum(j, 398)]
    x = np.clip((np.log(r3) - lr[0])/(lr[1] - lr[0]), 0, 1198.999); i = x.astype(int); fx = x - i; y = np.clip((np.log10(M) - LM[0])/.05, 0, len(LM) - 1.001); k = y.astype(int); fy = y - k
    s = (1 - fy)*((1 - fx)*A[k, i] + fx*A[k, i + 1]) + fy*((1 - fx)*A[k + 1, i] + fx*A[k + 1, i + 1]); return np.exp(s)*rng.normal(size=len(R))
_sr = {}
def rows(T, R):
    """table rows interpolated at each pair's R: pairs x LM"""
    x = np.clip((np.log(R) - np.log(RG[0]))/np.log(RG[1]/RG[0]), 0, len(RG) - 1.0001); i = x.astype(int); f = (x - i)[:, None]; return ((1 - f)*T[i] + f*T[i + 1]).astype("f4")
def cells(R, m, cuts): return np.clip(np.searchsorted(RINGS, R, "right") - 1, 0, 3) + 4*np.digitize(m, cuts)
def solve_f(Gd, w, c, f, nc, U=1/(2*V)):
    for _ in range(60):
        q = (U - Gd)/(Gd + f[c]*(U - Gd)); d1 = np.bincount(c, w*q, nc); d2 = np.bincount(c, w*q*q, nc) + 1e-30; fn = f + d1/d2; fn = np.where(fn < 1e-5, f/5, np.where(fn > .9999, (f + 1)/2, fn)); done = np.abs(fn - f).max() < 2e-5; f = fn
        if done: break
    return np.maximum(f, 1e-9)
def fit(x, m, H, h, TT, c, e2=0., pw=None, mult=None, start=(-.3, 0.), full=False, line=True, nc=12, vmax=V, u=None):
    """x speeds, m log star mass, H held star masses, h host index 0.., TT rows(), c cells, mult: times each host is drawn (bootstrap); pw: extra host weight; u: shape of the floor at each pair (1 = flat). Returns a, b"""
    u = np.ones(len(x)) if u is None else u
    n = np.bincount(h); w = 1./n[h]
    if pw is not None: w = w*pw
    if mult is not None: w = w*mult[h]; k = w > 0; x, m, H, TT, c, w, u = x[k], m[k], H[k], TT[k], c[k], w[k], u[k]; e2 = e2 if np.ndim(e2) == 0 else e2[k]
    l0 = m + np.log10(H); mm = (m - 11)/np.log(10); idx = np.arange(len(x)); x2 = x*x; U = u/(2*vmax); st = [np.full(nc, .2)]
    def dens_(p):
        y = np.clip((l0 + p[0]/np.log(10) + p[1]*mm - LM[0])/.05, 0, len(LM) - 1.001); j = y.astype(int); fy = y - j; s2 = np.exp(2*((1 - fy)*TT[idx, j] + fy*TT[idx, j + 1])) + e2; s = np.sqrt(s2); return np.exp(-x2/2/s2)/(np.sqrt(2*np.pi)*s*erf(vmax/np.sqrt(2)/s)), s2
    def nll(p):
        if line is False: p = (p[0], 0.)
        if abs(p[0]) > 6 or abs(p[1]) > 12: return 1e9
        g, _ = dens_(p); f = solve_f(g, w, c, st[0], nc, U); st[0] = np.clip(f, 1e-4, .99); ff = f[c]; return -np.dot(w, np.log((1 - ff)*g + ff*U))
    s0 = np.array(start, float); s0 = s0[:1] if not line else s0; sx = np.array([s0] + [s0 + d for d in (np.diag([.3, .6]) if line else [[.3]])]); r = minimize(nll, s0, method="Nelder-Mead", options=dict(initial_simplex=sx, xatol=2e-3, fatol=1e-4*w.mean(), maxiter=400))
    if not full: return r.x if line else np.r_[r.x, 0.]
    p = r.x if line else np.r_[r.x, 0.]; g, s2 = dens_(p); f = solve_f(g, w, c, st[0], nc, U); q = (1 - f[c])*g; q = q/(q + f[c]*U); return dict(p=p, f=f, nll=r.fun, comp=q, sig=np.sqrt(np.sum(w*q*s2)/np.sum(w*q)), w=w)
def tie(h): return np.unique(h, return_inverse=True)[1]
