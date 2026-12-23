"""GLS: is form B's exact cancellation the marginal glass, and does a glass hold itself there?
Information only. kappa = 1/2, 5.41 and L* stay FITTED. GLS_MUTATE=1 must fail and exit 1:
the glass's onset curve is then fed the wrong weak-field answer (random strength 0.8 instead of 1)."""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
import numpy as np
np.seterr(all="ignore")   # this numpy build raises empty floating-point warnings in matrix products
from scipy.optimize import minimize, brentq
from scipy.interpolate import PchipInterpolator
from scipy.integrate import quad
MUT = os.environ.get("GLS_MUTATE") == "1"
bad = 0
def check(name, ok, txt=""):
    global bad
    bad += (not ok)
    print(("PASS " if ok else "FAIL ") + name + "  " + txt)

print("== A. the two-level spread, and the numbers of gravity's own 1/r^3 pull (units a0 = 4 pi G n d)")
p = lambda D: D/(1+D*D)**1.5
e = max(abs(quad(lambda D: p(D)*X/np.hypot(X, D), 0, np.inf)[0] - X/(1+X)) for X in (0.01, .1, 1., 10., 30.))
check("two-level pieces give X/(1+X)", e < 1e-6, f"worst difference {e:.1e}")
par = 2*np.pi*quad(lambda u: abs(3*u*u-1), -1, 1, points=[-3**-.5, 3**-.5])[0]
iso = 2*np.pi*quad(lambda u: np.sqrt(1+3*u*u)/2, -1, 1)[0]
w_par, w_iso = (np.pi/6)*par/(4*np.pi), (np.pi/6)*iso/(4*np.pi)
print(f"   width of the random pull: all along one line {w_par:.4f}, any direction {w_iso:.4f}; n drops out: the same at every density")
invh = quad(lambda h: 4*np.pi*h*h/h/(np.pi**2*(1+h*h)**2), 0, np.inf)[0]   # <1/|h|>, 3-D Cauchy, width 1
vec = (2/3)*invh
rat = {"two-level, one line": 1/w_par, "two-level, any direction": 1/w_iso, "free pointers, any direction": vec/w_iso}
for k, r in rat.items():
    print(f"   {k:30s} push/need = {r:.3f};  with the point-piece correction 2/3: {2*r/3:.3f}   (edge = 1)")
g0 = 1-w_iso, 1-w_par
print(f"   medium over the edge, two-level: with no matter at all it pulls on itself with {g0[1]:.2f} to {g0[0]:.2f} a0")

print("== B. the glass (SK, T = 0, exact equations on a grid)")
class SK:
    def __init__(s, K=26, dx=0.025, top=3.0, fine=False):
        u = np.linspace(0, 1, K+1); s.t = np.sin(np.pi*u/2)**2 if fine else 1-(1-u)**2; s.K = K
        s.x = np.arange(-7, 7+top+dx/2, dx); s.d = np.diff(s.t)
        s.G = []
        D2 = (s.x[:, None]-s.x[None, :])**2
        for d in s.d:
            g = np.exp(-D2/(2*d)); s.G.append(g/g.sum(1, keepdims=True))
    def run(s, gam, h):
        x = s.x; ph = [None]*(s.K+1); ph[s.K] = np.abs(x)
        for k in range(s.K-1, -1, -1):
            f = ph[k+1]
            if gam[k] < 1e-9: ph[k] = s.G[k] @ f
            else:
                m = f.max(); ph[k] = m + np.log(s.G[k] @ np.exp(np.maximum(gam[k]*(f-m), -700)))/gam[k]
        # forward density from x = h
        rho = np.zeros_like(x); i = np.searchsorted(x, h)-1; f = (h-x[i])/(x[i+1]-x[i]); rho[i], rho[i+1] = 1-f, f
        q = np.zeros(s.K+1); mag = 0
        E = np.interp(h, x, ph[0])
        for k in range(s.K+1):
            dp = np.gradient(ph[k], x); q[k] = rho @ dp**2; mag = rho @ dp
            if k < s.K:
                a = ph[k+1]; w = np.exp(np.maximum(gam[k]*(a-a.max()), -700))
                n = s.G[k] @ w; rho = ((rho/np.maximum(n, 1e-300)) @ s.G[k])*w
        E -= 0.5*np.sum(gam*np.diff(s.t**2))/2
        grad = 0.5*((q[:-1]+q[1:])/2 - (s.t[:-1]+s.t[1:])/2)*s.d
        return E, grad, mag, rho
    def solve(s, h, z=None):
        z = np.full(s.K, 0.12) if z is None else z
        def fun(z):
            E, g, _, _ = s.run(np.cumsum(z), h)
            return E, np.cumsum(g[::-1])[::-1]
        r = minimize(fun, z, jac=True, method="L-BFGS-B", bounds=[(0, None)]*s.K, options=dict(maxiter=600, ftol=1e-14, gtol=1e-8))
        E, _, m, rho = s.run(np.cumsum(r.x), h)
        return E, m, rho, r.x
S = SK()
hs = [0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.4, 1.9, 2.5, 3.0]
E0, _, rho0, z = S.solve(0.0)
check("ground state of the glass", abs(E0-0.7632) < 0.002, f"{E0:.4f} J per piece; published 0.7632")
# slope of the field spread: average of P over |h| 0.15 to 0.45
sel = (np.abs(S.x) > 0.15) & (np.abs(S.x) < 0.45); dx = S.x[1]-S.x[0]
sl = np.polyfit(np.abs(S.x[sel]), rho0[sel]/dx, 1)[0]
print(f"   the spread of the pulls on a piece: slope {sl:.2f} between 0.15 and 0.45 J; published at zero 0.3010 per side (0.602 both)")
E, M = [E0], [0.0]; zz = None
F = SK(40, 0.02, 0.7, fine=True)       # finer steps for the weak pulls
for h in hs:
    if h == 0.75: zz = z
    e_, m, _, zz = (F if h < 0.6 else S).solve(h, zz); E.append(e_); M.append(m)
h = np.array([0]+hs); E = np.array(E)
M = np.array(M)
# second reading of M: slope of the energy
print("   pull/J   answer m   m/pull   1-m/pull   form B m")
for a, m in zip(h[1:], M[1:]): print(f"   {a:5.2f}   {m:.4f}   {m/a:.4f}   {1-m/a:.4f}   {a/(1+a):.4f}")
Mt = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
eg = Mt(PchipInterpolator(h, M)(np.linspace(0, 3, 3001)), np.linspace(0, 3, 3001))
check("answer agrees with the energy it gains", abs(eg-(E[-1]-E[0])) < 0.004, f"{eg:.4f} against {E[-1]-E[0]:.4f}")
JR = 0.8 if MUT else 1.0
loss = 1-JR*M[1:]/h[1:] if not MUT else 1-M[1:]/h[1:]*JR
i = slice(0, 5); x, y = h[1:][i], loss[i]
def fit(p, q):
    A = np.c_[x**p, x**q]; c_, *_ = np.linalg.lstsq(A, y, rcond=None)   # even weights: the grid error is about 0.002 in the loss
    return c_, np.sqrt(np.mean((A@c_-y)**2))
(ca, ra), (cb, rb) = fit(4/3, 2), fit(1, 2)
ex = np.polyfit(np.log(x[1:]), np.log(np.maximum(y[1:], 1e-9)), 1)[0]
print(f"   loss = 1 - m/pull, 0.05 to 0.5: effective power {ex:.2f} between 0.1 and 0.5 (form B's own there: {np.polyfit(np.log(x[1:]), np.log(x[1:]/(1+x[1:])), 1)[0]:.2f})")
print(f"   fit {ca[0]:.3f} pull^(4/3) {ca[1]:+.3f} pull^2: rms {ra:.4f};  fit {cb[0]:.3f} pull {cb[1]:+.3f} pull^2: rms {rb:.4f}")
print("   the power 4/3 at the weak end is taken from theory (cond-mat/0302538, eq. 10: the energy has H^(10/3)); the grid agrees, it does not prove it")
check("weak answer is 1/J", loss[0] < 0.035, f"1 - m/pull = {loss[0]:.4f} at 0.05 J")
c = ca[0]; print(f"   weakest pulls: b = {c:.2f} a0 (g/a0)^(7/3)   (form B: b = a0 (g/a0)^2)")

print("== C. the whole law at the edge J0 = J, against form B at the same a0")
f_in = PchipInterpolator(h[2:], loss[1:])
weak = lambda g: ca[0]*g**(4/3)+ca[1]*g*g
def lossf(g): return weak(g)*loss[1]/weak(0.1) if g < 0.1 else (float(f_in(g)) if g <= 3 else 1-1/g)
def g_glass(b): return brentq(lambda g: g*lossf(g)-b, 1e-7, 100)
gB = lambda b: (b+np.sqrt(b*b+4*b))/2
G = np.geomspace(0.01, 30, 200); b = G*G/(1+G); gg = np.array([g_glass(x) for x in b]); r = gg/G-1
for x in (0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30):
    bb = x*x/(1+x); print(f"   form B pull {x:5.2f} a0: glass {g_glass(bb):7.4f}  ({100*(g_glass(bb)/x-1):+6.1f} %)")
print(f"   largest difference {100*np.abs(r).max():.1f} %, at {G[np.abs(r).argmax()]:.2f} a0")
def spread(ls): s = np.exp(ls); return np.log10(np.array([s*g_glass(x/s) for x in b[::5]])/G[::5])
from scipy.optimize import minimize_scalar
o = minimize_scalar(lambda l: np.abs(spread(l)).max(), bounds=(-1, 1.5), method="bounded")
ws = np.abs(spread(o.x)); print(f"   with a0 free once (x {np.exp(o.x):.2f}): still off by up to {100*(10**ws.max()-1):.0f} % ({ws.max():.3f} dex), middle value {np.median(ws):.3f} dex")
sl_lo = 3/7; print(f"   far out: g ~ b^(3/7), so the turning speed of a lone galaxy rises as r^(1/14): x {10**(1/14):.2f} per factor 10 in radius (form B flat)")
def need(b0):   # J0/J may be off by this much before g changes by 5 per cent
    g1 = g_glass(b0); return min(abs(1-(g-b0)/(g*(1-lossf(g)))) for g in (0.95*g1, 1.05*g1))
print("   nearness needed for 5 %% in g, at ordinary pull 1e-4 a0 / 0.01 a0: %.4f / %.4f" % (need(1e-4), need(0.01)))

print("== D. history: own glass of 700 pieces, zero temperature, 6 draws")
rng = np.random.default_rng(5); N = 700
def relax(s, H, J, h0):
    while True:
        lam = s*(H+h0); i = lam.argmin()
        if lam[i] >= 0: return
        s[i] = -s[i]; H += 2*s[i]*J[:, i]
grid = np.concatenate([np.arange(0, .3, .02), np.arange(.3, 2.51, .1)])
up, dn, vir, eq, sat = [], [], [], [], []
for _ in range(6):
    A = rng.standard_normal((N, N))/np.sqrt(N); J = np.triu(A, 1); J = J+J.T
    s = rng.choice([-1., 1.], N); H = J@s; relax(s, H, J, 0.); eq.append(-0.5*(s@H)/N); m0 = s.mean()
    v = [];
    for a in grid: relax(s, H, J, a); v.append(s.mean())
    vir.append(np.array(v)-m0)
    d = []
    for a in grid[::-1]: relax(s, H, J, a); d.append(s.mean())
    dn.append(d[::-1])
vir, dn = np.mean(vir, 0), np.mean(dn, 0); eq = np.mean(eq)
vir[0] = 0
k = np.searchsorted(grid, 0.2); chi_v = np.polyfit(grid[:k+1], vir[:k+1], 1)[0]
print(f"   a ready glass, pull then switched on: answer {chi_v:.2f} of the edge value; after a strong pull is gone {dn[0]:.2f} of the full answer stays")
check("a ready glass answers below the edge", chi_v < 0.85, f"{chi_v:.2f}")
print("   ordinary pull b/a0   first loading   coming back from 2.5 a0   settled   form B   first/back in dex")
def root(m, bb, last):
    y = grid-m-bb; ii = np.where(np.diff(np.sign(y)) != 0)[0]
    if len(ii) == 0: return np.nan
    j = ii[-1] if last else ii[0]
    return grid[j]-y[j]*(grid[j+1]-grid[j])/(y[j+1]-y[j])
hist = []
for bb in (0.01, 0.03, 0.1, 0.3, 1.0):
    a, d = root(vir, bb, False), root(dn, bb, True); hist.append(np.log10(d/a))
    print(f"   {bb:5.2f}                {a:.3f}           {d:.3f}                     {g_glass(bb):.3f}     {gB(bb):.3f}    {np.log10(d/a):.2f}")
check("history beats the measured scatter 0.06 dex at weak pulls", hist[0] > 0.12 and hist[2] > 0.12, f"{hist[0]:.2f}, {hist[2]:.2f} dex")

print("== E. energy, V in units a0^2/(8 pi G); energy per volume = e n J, n J = a0^2/(4 pi G), so V = 2 e")
OL = 0.685
print("   check of footings: V for 1/2 = %.1f / %.1f" % (8*np.pi/.25, 8*np.pi*OL/.25))
ex_ = 0.7632+eq
print(f"   energy after a sudden quench, N = {N}: {eq:.4f} J per piece")
check("quench ends above the lowest state", 0.03 < ex_ < 0.12, f"{ex_:.4f}")
for nm, e_ in (("(i) whole glass energy", -0.7632), ("(ii) stored above the lowest state after a quench", ex_)):
    V = 2*e_; print(f"   {nm}: e = {e_:+.4f}, V = {V:+.3f}, kappa from its size = {np.sqrt(8*np.pi/abs(V)):.2f} canonical / {np.sqrt(8*np.pi*OL/abs(V)):.2f} alt")
print("   form B's own spread: mean gap has no end (grows as the logarithm of the cut), so no number")
check("both energies miss the window", all(np.sqrt(8*np.pi*OL/abs(2*x)) > 0.562 for x in (0.7632, ex_)))

print("== F. does it hold while space grows?")
print(f"   pieces kept: a0 ~ n ~ (1+z)^3 = {2**3} times larger at z = 1; energy n J ~ (1+z)^6, w = +1")
print("   random part goes the same way, so the ratio push/need never moves: growth neither brings it to the edge nor away")
tr = np.log(13.8/5.9)
for nm, t0 in (("Planck time", 5.4e-44), ("1 second", 1.), ("1 Myr", 3.156e13)):
    print(f"   slow ageing as 1/ln(t/t0), t0 = {nm}: change z = 1 to now {100*tr/np.log(5.9e9*3.156e7/t0):.1f} % (an estimate)")
print(f"   ageing as t^-1/4: {100*(1-(13.8/5.9)**-.25):.0f} %")
print("   energy excess of (ii) alone, if it is all the vacuum energy: as t^-1/4 the mean w is %.2f; as 1/ln(t/1 Myr) %.2f" % tuple(-1+np.log(q)/(3*np.log(2)) for q in ((13.8/5.9)**.25, np.log(13.8e3)/np.log(5.9e3))))
print("RESULT", "all checks fine" if not bad else f"{bad} failed"); sys.exit(1 if bad else 0)
