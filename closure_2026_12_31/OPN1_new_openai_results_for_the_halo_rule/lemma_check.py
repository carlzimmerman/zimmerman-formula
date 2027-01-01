#!/usr/bin/env python3
"""OPN1, lemma check: do the inequalities that lemmas A and B need hold on the record's own bodies? nice -n 10 python3 -B lemma_check.py > lemma_check.out
Nothing is moved in time. Units kpc, km/s, Msun. Alt a0. Push, wall and halo recipe: RULES.md of LTF1, sections 2 and 5; small halos and host as in test_c.py of LBL1 (read there, written anew here).
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED."""
import importlib.util, os
import numpy as np
D0, EPS, B, G, A0, GYR, KM = 0.0740741, 0.003, 0.0752, 4.30197e-6, 3490.54, 1.022712, 2.0889e-5
E1 = D0/(1-D0); HERE = os.path.dirname(os.path.abspath(__file__)); bad = []
def say(ok, t): bad.extend([] if ok else [t]); print(f"  [{'ok' if ok else 'NOT OK'}] {t}", flush=True)
def Eh(x): b = 1+EPS-x; return 2*x/(b+np.sqrt(b*b+4*EPS*x))
def E(x): return np.where(x <= D0, 0, np.minimum((x-D0)/EPS, Eh(x)))
def bS1(x, b=B): t = np.clip(2*x/D0-1, 0, 1); return 12*b*t*(1-t)/D0
def e(u, b=B): return E(u)-bS1(u, b)                         # what a label's own pull u gives: push less wall; its height is H = Int_r^inf a0 e ds
def Dof(g):
    lo, hi = np.zeros_like(g), 2*g/(1-EPS)+5
    for _ in range(80): m = .5*(lo+hi); s = m-m/(1+m)-EPS*m > g; hi = np.where(s, m, hi); lo = np.where(s, lo, m)
    return np.maximum(D0, lo/(1+lo))+EPS*lo
def outward(f, r): return np.concatenate([np.cumsum((.5*(f[..., 1:]+f[..., :-1])*np.diff(r))[..., ::-1], -1)[..., ::-1], np.zeros(f.shape[:-1]+(1,))], -1)
def halo(Ms, Re, r):
    a = Re/1.8153; g = G*Ms*np.minimum((r/(r+a))**2/(60/61)**2, 1)/(r*r*A0); ok = g >= E1-(D0+EPS*E1); i = np.flatnonzero(ok)[-1]
    mc = np.maximum.accumulate(np.where(ok, Dof(g)*A0*r*r/G, 0)); mc[i+1:] = mc[i]; return mc, i
BOD = {"1e9": (1e9, 1.), "1e10": (1e10, 2.), "3e10": (3e10, 3.), "1e11": (1e11, 5.)}; KNOWN = {"1e9": (14.4, 30.2), "1e10": (46.2, 9.3), "3e10": (80.3, 5.4), "1e11": (146.7, 2.9)}

print("KNOWN ANSWERS")
for k, (Ms, Re) in BOD.items():
    r = np.geomspace(.3, 1500, 6000); mc, i = halo(Ms, Re, r); rho = np.gradient(mc, r)/(4*np.pi*r*r); nu = KM*GYR*np.interp(r[i]/2, r, rho)
    say(abs(r[i]-KNOWN[k][0]) < .3 and abs(nu/KNOWN[k][1]-1) < .03, f"{k}: edge {r[i]:.1f} kpc, touches at half the edge {nu:.1f} per billion years (LBL1 test_d: {KNOWN[k][0]}, {KNOWN[k][1]})")
# the height is the slope of the energy: d/dx of F1(x) = a0^2/G Int [U(xD) - b S(xD)] r^2 dr against Int H(x) dM
r = np.geomspace(.05, 4000, 60000); mc, i = halo(*BOD["1e10"], r); D = G*mc/(r*r*A0); ug = np.linspace(0, 1.3, 400001); Ut = np.concatenate([[0], np.cumsum(.5*(E(ug)[1:]+E(ug)[:-1])*np.diff(ug))])
S = lambda x: (lambda t: t*t*(3-2*t))(np.clip(2*x/D0-1, 0, 1)); I2 = lambda f: np.sum(.5*(f[1:]+f[:-1])*np.diff(r)); F1 = lambda x: A0**2/G*I2((np.interp(x*D, ug, Ut)-B*S(x*D))*r*r)
for x in (.3, .55, .8):
    a = (F1(x+1e-4)-F1(x-1e-4))/2e-4; H = outward(A0*e(x*D), r); c = np.sum(.5*(H[1:]+H[:-1])*np.diff(mc))+H[0]*mc[0]; say(abs(a/c-1) < .01, f"1e10, share {x}: slope of the energy {a:.4g}, sum of the heights {c:.4g} Msun (km/s)^2")

print("\nLEMMA A1. Labels evenly mixed in one round halo at rest on the law. Every pair of shares x > z, x + z <= 1 (steps of 0.005), every radius from 0.3 kpc to the edge:\nlargest H(x) - H(z) in (km/s)^2. At most 1 is needed (nearer than 1 counts as equal, and then the deeper own well, which is that of the larger share, decides).")
def even(k, b):
    r = np.geomspace(.3, 1500, 4000); mc, i = halo(*BOD[k], r); D = G*mc/(r*r*A0); xs = np.linspace(0, 1, 201); H = outward(A0*e(xs[:, None]*D, b), r)[:, :i+1]; w = -np.inf; n = nb = 0; half = -np.inf
    for p in range(1, 201):
        q = np.arange(0, min(p, 201-p)); d = (H[p]-H[q]).max(1); n += len(q); nb += int((d > 1).sum()); w = max(w, d.max())
        if p > 100: half = max(half, (H[p]-H[200-p]).max())
    return n, nb, w, half
for k in BOD:
    n, nb, w, h = even(k, B); say(nb == 0, f"{k}: {n} pairs, the larger share higher in {nb}; largest {w:.1f}; two labels x and 1-x, x from 0.505: largest {h:.1f}")
for b, t in ((0., "no wall at all"), (B/10, "a tenth of the wall")):
    c = [even(k, b)[1] for k in BOD]; say(min(c) > 0, f"SABOTAGE, {t}: must be refused in all four; pairs with the larger share higher: {c}")

print("\nLEMMA A2. Any share-out. Label 1 has at least the share xm at every radius, otherwise nothing is asked. Largest H1 - H_other over ALL such share-outs (dynamic programming over the mass of label 1 inside each radius).\nTWO: one other label. ANY: any number of others, each given the most favourable own pull that the mass left over allows. Below -1 is needed at every radius from 0.3 kpc to the edge.")
us = np.unique(np.r_[np.linspace(0, 1.3, 26001), D0/2, D0])   # with the two corners of the wall, else a line between two entries cuts them
def worst(k, xm, many, b=B, NR=900, NX=301, NC=31, path=False):
    rr = np.geomspace(.3, 400, 30000); mc, i = halo(*BOD[k], rr); Re = rr[i]; s = np.geomspace(.3, Re, NR); M = np.interp(s, rr, mc); M[-1] = mc[i]; D = G*M/(s*s*A0); X = np.linspace(xm, 1, NX); C = np.linspace(xm, 1, NC); low = np.minimum.accumulate(e(us, b))
    g = lambda Dv, Xv: A0*(e(Xv*Dv, b)-(np.interp((1-Xv)*Dv, us, low) if many else e((1-Xv)*Dv, b)))
    so = Re*np.geomspace(1, 40, 6000); Do = G*M[-1]/(so*so*A0); V = np.array([np.sum(.5*(g(Do[1:], x)+g(Do[:-1], x))*np.diff(so)) for x in X]); top = [V.max()]; ch = []
    for j in range(NR-1, 0, -1):
        Xn = (X[:, None]*M[j-1]+C[None, :]*(M[j]-M[j-1]))/M[j]; v = .5*(s[j]-s[j-1])*(g(D[j-1], X)[:, None]+g(D[j], Xn))+np.interp(Xn, X, V); c = v.argmax(1); V = v[np.arange(NX), c]; top.append(V.max()); ch.append(C[c])
    top = np.array(top[::-1])
    if not path: return top.max(), s[top.argmax()]
    ch = ch[::-1]; x = [X[V.argmax()]]; cum = x[0]
    for j in range(1, NR): q = np.interp(cum, X, ch[j-1]); x.append(q); cum = (cum*M[j-1]+q*(M[j]-M[j-1]))/M[j]
    return s, M, np.array(x), top.max(), mc[i], Re
def height_gap(s, M, x, Re):                                  # H1 - H2 at 0.3 kpc for one given share-out, straight from the definition
    m1 = np.cumsum(x*np.diff(M, prepend=0.)); q = Re*np.geomspace(1, 40, 20000)[1:]; rr = np.concatenate([s, q]); m = np.concatenate([m1, np.full(len(q), m1[-1])]); MM = np.concatenate([M, np.full(len(q), M[-1])]); f = A0*(e(G*m/(rr*rr*A0))-e(G*(MM-m)/(rr*rr*A0))); return np.sum(.5*(f[1:]+f[:-1])*np.diff(rr))
XM = {}
for k in BOD:
    for many in (0, 1):
        lo, hi = .5, 1.
        for _ in range(8): m = .5*(lo+hi); lo, hi = (lo, m) if worst(k, m, many)[0] < -1 else (m, hi)
        XM[k, many] = xm = np.ceil(hi*100+.5)/100; a, ra = worst(k, xm, many); c, _ = worst(k, xm, many, NR=1800, NX=601, NC=61)
        say(a < -1 and c < -1, f"{k}, {'ANY' if many else 'TWO'}: enough is xm = {xm:.2f} (edge of the range {hi:.3f}); worst share-out there {a:.0f} at {ra:.1f} kpc, on a grid twice as fine {c:.0f}")
    s, M, x, v, Mt, Re = worst(k, XM[k, 0]-.05, 0, path=True); w = height_gap(s, M, x, Re); say(w > 0, f"{k}, the range is not too small by much: with {XM[k,0]-.05:.2f} there IS a share-out with label 1 higher at 0.3 kpc, by {w:.0f} (programme {v:.0f})")
c = [worst(k, .95, 0, b=0.)[0] for k in BOD]; say(min(c) > 0, f"SABOTAGE, no wall, label 1 with 0.95 everywhere: must be refused in all four: {np.round(c).astype(int).tolist()}")

print("\nTIMES that go with A. nu: touches of a bit per billion years. p: share of the touches that may change a label. Time times p, in billion years, until the other labels together have 0.05, from a start with y")
for k in BOD:
    r = np.geomspace(.3, 1500, 6000); mc, i = halo(*BOD[k], r); rho = np.gradient(mc, r)/(4*np.pi*r*r); rho[i+1:] = 0; nu = KM*GYR*rho; mean = np.sum(nu*np.gradient(mc))/mc[i]; ed = nu[i-3]; f = lambda y, n: np.log(19*y/(1-y))/n
    last = lambda N, x: (np.log((1-x)/x)+np.log(N)+.5772+np.log(1.))/mean
    print(f"  {k:5s} nu: mean over the charge {mean:6.1f}, at the edge {ed:5.2f} | A1 (mixed), y = 0.5 {f(.5,mean):5.2f}, 0.9 (ten labels) {f(.9,mean):5.2f}, 0.99 {f(.99,mean):5.2f}; to the last of 1e6 bits {last(1e6,.5):5.2f}, of 1e60 {last(1e60,.5):5.2f} | A2 (slowest place, the edge), y = 0.14 {f(.14,ed):5.2f}, y = 0.10 {f(.10,ed):5.2f}")

print("\nLEMMA A3. ONE CLAUSE ADDED TO THE RULE (not on record): a calm bit goes over only to a halo that is not higher there (within 1) AND has the deeper own well there. A label with at least half of the charge inside every radius then never loses a bit.\nSwept from outside. Allowed at every stage: ALL share-outs in which label 1 has half or more inside every radius, a tenth or more at every radius, and 0.99 or more beyond the place reached. Wanted: H1 - H_other below 1 from there inward.")
def grid(k, many, b, NR, NX, hold):
    rr = np.geomspace(.1, 400, 30000); mc, i = halo(*BOD[k], rr); Re = rr[i]; s = np.geomspace(.3, Re, NR); M = np.interp(s, rr, mc); M[-1] = mc[i]; D = G*M/(s*s*A0); X = np.linspace(.5, 1, NX); low = np.minimum.accumulate(e(us, b))
    g = (lambda Dv, Xv: A0*(e(Xv*Dv, b)-Xv*Dv)) if hold else (lambda Dv, Xv: A0*(e(Xv*Dv, b)-(np.interp((1-Xv)*Dv, us, low) if many else e((1-Xv)*Dv, b))))
    so = Re*np.geomspace(1, 40, 4000); Do = G*M[-1]/(so*so*A0); V = np.array([np.sum(.5*(g(Do[1:], x)+g(Do[:-1], x))*np.diff(so)) for x in X])-(X*G*M[-1]/so[-1] if hold else 0)
    rho = np.gradient(mc, rr)/(4*np.pi*rr*rr); nu = KM*GYR*np.interp(s, rr, np.where(rr < Re*.999, rho, np.interp(Re*.998, rr, rho))); return s, M, D, X, V, g, nu, Re
def stage(Q, jc, eta, xi, NC=46):                             # largest value at each radius over all allowed share-outs, jc the place reached
    s, M, D, X, V, g = Q[:6]; n = len(s); dM = np.diff(M, prepend=0.); lo = np.full(n, .5)
    for j in range(jc+1, n): lo[j] = max(.5, (lo[j-1]*M[j-1]+(1-eta)*dM[j])/M[j])
    top = [V[X >= lo[-1]-1e-9].max()]
    for j in range(n-1, 0, -1):
        C = np.linspace(1-eta if j > jc else xi, 1, NC); Xn = (X[:, None]*M[j-1]+C[None, :]*dM[j])/M[j]; V = (.5*(s[j]-s[j-1])*(g(D[j-1], X)[:, None]+g(D[j], Xn))+np.where(Xn >= .5-1e-12, np.interp(Xn, X, V), -np.inf)).max(1); top.append(V[X >= lo[j-1]-1e-9].max())
    return np.array(top[::-1])
def sweep(k, many, b=B, xi=.1, eta=.01, NR=600, NX=501):
    Q = grid(k, many, b, NR, NX, False); s, nu = Q[0], Q[6]; jc = NR-1; T = 0.; at = []
    while jc > 0:
        t = stage(Q, jc, eta, xi); j = jc; top0 = t[-1] if jc == NR-1 else top0
        if t[jc] >= 1: return np.inf, at+[f"wrong sign at {s[jc]:.1f}"]
        while j > 0 and t[j-1] < 1: j -= 1
        if j == jc: return np.inf, at+[f"stops at {s[jc]:.1f}"]
        T += (np.log((1-eta)/eta)-np.log(xi/(1-xi)))/nu[j:jc+1].min(); at.append(round(float(s[j]), 1)); jc = j
    sweep.edge = top0; return T, at
for k in BOD:
    for many in (0, 1):
        T5, _ = sweep(k, many, xi=.5); T2, at2 = sweep(k, many, NR=700, NX=1201); T, at = sweep(k, many)
        say(np.isfinite(T) and np.isfinite(T2), f"{k}, {'ANY' if many else 'TWO'}: swept in {len(at)} stages, to {at} kpc; label 1 has 0.99 at every radius after at most {T:.2f} billion years / p ({T5:.2f} if it has half at every radius at the start); finer grid {T2:.2f}, {len(at2)} stages; at the edge itself H1 - H_other at most {sweep.edge:.3f}")
    h = stage(grid(k, 0, B, 600, 251, True), 599, .01, .1); w = np.sqrt(np.maximum(-2*h, 0)); s = grid(k, 0, B, 600, 251, True)[0]; say(h.max() < 0, f"{k}: whatever the share-out, label 1 holds every bit slower than {w.min():.0f} km/s (least, at {s[w.argmin()]:.0f} kpc), {np.interp(s[-1]/2, s, w):.0f} at half the edge")
def direct(k, m, seed=5, NX=1001):                             # the programme against share-outs drawn at random from the class of the second stage, their heights straight from the definition
    Q = grid(k, 0, B, 600, NX, False); s, M, D, Re = Q[0], Q[1], Q[2], Q[7]; t1 = stage(Q, 599, .01, .1); jc = 599
    while jc > 0 and t1[jc-1] < 1: jc -= 1
    t = stage(Q, jc, .01, .1); j2 = jc
    while j2 > 0 and t[j2-1] < 1: j2 -= 1
    R = np.random.default_rng(seed); q = Re*np.geomspace(1, 40, 4000)[1:]; rr = np.concatenate([s, q]); MM = np.concatenate([M, np.full(len(q), M[-1])]); dM = np.diff(M, prepend=0.); best = np.full(600, -np.inf); n = 0
    while n < m:
        cut = np.sort(R.integers(0, 600, R.integers(1, 7))); x = np.concatenate([[R.choice([.1, 1., R.uniform(.1, 1)])], R.choice([.1, 1., .5], len(cut))])[np.searchsorted(cut, np.arange(600), side="right")]; x[jc+1:] = np.maximum(x[jc+1:], .99); m1 = np.cumsum(x*dM)
        if (m1 < .5*M).any(): continue
        n += 1; mm = np.concatenate([m1, np.full(len(q), m1[-1])]); best = np.maximum(best, outward(A0*(e(G*mm/(rr*rr*A0))-e(G*(MM-mm)/(rr*rr*A0))), rr)[:600])
    ex = best-t; a = ex.argmax(); return best[j2:jc+1].max(), ex[j2:jc+1].max(), ex[a], t[a], s[j2], s[jc]
for k in ("1e10", "1e11"): d = direct(k, 1500); say(d[0] < 1 and d[1] < 50 and d[2] < .01*abs(d[3]), f"{k}: 1,500 share-outs drawn at random from the class of the second stage ({d[4]:.1f} to {d[5]:.1f} kpc), heights straight from the definition: none has the wrong sign there (largest {d[0]:.0f}), none lies above the programme's bound there by more than {max(d[1], 0):.0f}; farther out by at most {d[2]:.0f}, where the bound is {d[3]:.0f} (the grid of shares)")
c = [[sweep(k, 0, b)[0] for k in BOD] for b in (0., B/10)]; say(not np.isfinite(c).any(), "SABOTAGE, no wall, and a tenth of the wall: the sweep must stop on the way in all four: it does" if not np.isfinite(c).any() else f"SABOTAGE not refused {c}")
w = []
for k in BOD: r = np.geomspace(.3, 1500, 4000); mc, i = halo(*BOD[k], r); D = G*mc/(r*r*A0); xs = np.concatenate([np.arange(.5001, .51, .0001), np.arange(.51, 1.0001, .005)]); w.append((outward(A0*(e(xs[:, None]*D)-e((1-xs[:, None])*D)), r)[:, :i+1]).max())
say(max(w) < 1, f"even mix of two labels, every share from 0.5001 up, every radius: largest H1 - H2 {', '.join(f'{x:.2f}' for x in w)} (needed for the second half of A3: below 1)")

print("\nLEMMA B. A small halo in the field of a big one. First the touch: new velocities are m +- q w/2; the larger of the two energies |v - u|^2/2 + Psi at one place never rises for |q| <= 1")
rng = np.random.default_rng(3); v1, v2 = rng.normal(size=(2, 400000, 3))*[[[50.]], [[20.]]]+rng.normal(size=(400000, 3))*30
def rise(q): m, w = (v1+v2)/2, v1-v2; A = np.maximum((v1**2).sum(1), (v2**2).sum(1))/2; C = np.maximum(((m+q*w/2)**2).sum(1), ((m-q*w/2)**2).sum(1))/2; return float((C-A).max())
say(rise(.85) < 1e-9 and rise(0.) < 1e-9 and rise(-1.) < 1e-9, f"400,000 pairs, q = 0.85, 0, -1: largest rise {max(rise(.85), rise(0.), rise(-1.)):.1e}"); say(rise(1.2) > 0, f"SABOTAGE, a touch that heats (q = 1.2) must be refused: largest rise {rise(1.2):.0f} (km/s)^2")
VN = os.path.join(HERE, "..", "..", "von_neumann_push", "scripts", "vn7_who_belongs.py"); sp = importlib.util.spec_from_file_location("vn7", VN); V7 = importlib.util.module_from_spec(sp); sp.loader.exec_module(V7)
class Small:
    def __init__(s, r, ms, least):
        g = G*ms/(r*r*A0); ok = g >= E1-(D0+EPS*E1); s.recipe = bool(ok.any()) and r[np.flatnonzero(ok)[-1]] >= least
        if not s.recipe: ok = r <= least
        i = s.i = np.flatnonzero(ok)[-1]; s.edge = r[i]; mc = np.where(ok, Dof(g)*A0*r*r/G, 0.); mc[i+1:] = mc[i]; mc = np.maximum.accumulate(mc); s.r, s.N = r, mc[-1]; D = G*mc/(r*r*A0); s.D = D
        s.H = outward(A0*e(D), r); s.P = outward(A0*D, r)+G*s.N/r[-1]; s.F = -(outward(A0*g, r)+G*ms[-1]/r[-1]); s.V = np.sqrt(A0*Eh(D)*r); s.W = outward(A0*bS1(D), r); s.Y = outward(A0*E(D), r)
rh = np.geomspace(1e-2, 3000, 40000); H0 = Small(rh, 6.6e10*(rh/(rh+3))**2, 0.); at = lambda f, x: float(np.interp(np.log(x), np.log(rh), f))
say(abs(H0.edge-117) < 1 and abs(H0.W[0]/332719-1) < .005 and abs(at(H0.Y, 30)/44369-1) < .005 and abs(at(H0.P, 30)/68355-1) < .005, f"host as in LBL1: edge {H0.edge:.0f} kpc, wall {H0.W[0]:.0f}, push's depth and own climb at 30 kpc {at(H0.Y,30):.0f}, {at(H0.P,30):.0f}")
pull = lambda R: np.interp(R, V7.RR, V7.gg)                   # the host's whole pull on a body that does not feel its push
def tide(R): h = 1e-3*R; return pull(R)/R, -(pull(R+h)-pull(R-h))/(2*h)     # squeeze across, stretch along
def orbit(i, n=4000):
    a, b = V7.near[i], V7.far[i]; u = (np.arange(n)+.5)/n*np.pi; R = .5*(a+b)-.5*(b-a)*np.cos(u); L = V7.v_far[i]*b; v2 = 2*(.5*V7.v_far[i]**2+V7.phi(b)-V7.phi(R)); return R, np.sin(u)/np.sqrt(np.maximum(v2-(L/R)**2, 1e-9))*.5*(b-a)*np.pi/n, np.sqrt(v2)
def b1(S, R, f=1.):
    """round orbit at R: Om^2 = pull/R; effective potential psi(r) + tide, never below psi - al r^2/2. Returns energy of the pass, largest energy for which every bit inside stays held, largest energy of a bit that starts at rest, speed at the middle"""
    q, st = tide(R); q, st = f*q, f*st; al, Om = q+st, np.sqrt(q); r, psi = S.r, S.H-S.P+S.F; eff = psi-.5*al*r*r; o = r > S.edge; m = np.argmax(np.where(o, eff, -np.inf)); Es = eff[m]; start = (psi+q*r*r)[:S.i+1].max()
    def held(Ec): ins = np.arange(len(r)) <= np.flatnonzero((eff < Ec) & (r <= r[m]))[-1]; return bool(np.all(.5*(np.sqrt(2*np.maximum(Ec-eff, 0))+Om*r)[ins]**2+(S.H-S.P)[ins] < 0))
    lo, hi = psi.min()-1, Es-1e-6*abs(Es)
    if not (r[m] > S.edge*1.02 and eff[:S.i+1].max() < Es): return Es, np.nan, start, np.nan
    if held(hi): return Es, hi, start, np.sqrt(2*max(hi-psi[0], 0))
    for _ in range(60): c = .5*(lo+hi); lo, hi = (c, hi) if (eff < c).any() and held(c) else (lo, c)
    return Es, lo, start, np.sqrt(2*max(lo-psi[0], 0))
def b2(S, i, f=1.):
    """real orbit: speed budget Int dv/r(v) from the start (at rest at the edge) up to the lowest energy at which a bit could reach 5 edges or stop being held, against the tide summed up in the worst direction and phase"""
    r, psi = S.r, S.H-S.P+S.F; j = int(np.searchsorted(r, 5*S.edge)); p0 = psi[:j].min(); Eb = min(psi[j], S.F[0]); E0 = psi[:S.i+1].max(); up = np.maximum.accumulate(psi[:j+1])
    v = np.linspace(np.sqrt(2*(E0-p0)), np.sqrt(2*(Eb-p0)), 4001); far = r[np.minimum(np.searchsorted(up, p0+.5*v*v, side="right"), j)]; I = np.sum(.5*(1/far[1:]+1/far[:-1])*np.diff(v)) if Eb > E0 else 0.
    R, dt, sp = orbit(i); Rn = R-far.max(); al = f*np.maximum(np.abs(tide(Rn)[0]), np.abs(tide(Rn)[1])); c = np.cumsum(al*dt); t = np.cumsum(dt); n = np.floor(I/(2*c[-1])); rem = I-n*2*c[-1]; return (n*2*t[-1]+2*np.interp(rem/2, np.r_[0, c], np.r_[0, t]))/GYR, v[0], v[-1]
LEAST = 5.; rows = []; six = "bootes_1 pegasus_4 reticulum_2 segue_1 tucana_4 willman_1".split()
for i in range(V7.n): a = V7.Rh[i]/1.8153; r = np.geomspace(1e-3*V7.Rh[i], 3000*V7.Rh[i], 12000); S = Small(r, V7.Ms[i]*(r/(r+a))**2, LEAST*V7.Rh[i]); rows.append((S, b1(S, V7.near[i]), b2(S, i)))
print("  B1: round orbit at the near point of the real one, all energies in (km/s)^2 against far away. B2: the real orbit, tide always in the worst direction. Small halos: calm charge on the threshold out to 5 half-light radii (LBL1); own field held fixed.")
print("    name              edge kpc | B1: pass    held up to   a bit at rest starts at or below | may be as fast as, at the middle | B2: fastest at the start, safe up to (km/s) | label safe for at least (billion years)")
for i, (S, q, t) in enumerate(rows): print(f"    {'*' if V7.name[i] in six else ' '} {V7.name[i]:17s} {S.edge:5.2f} | {q[0]:8.0f} {q[1]:8.0f} {q[2]:8.0f} | {q[3]:6.1f} | {t[1]:5.1f} {t[2]:5.1f} | {t[0]:6.2f}")
ok1 = [q[2] < q[1] for _, q, _ in rows]; T = np.array([t[0] for _, _, t in rows]); say(all(ok1), f"B1: every bit that starts at rest stays held for ever: {sum(ok1)} of 26"); say(T.min() > 1, f"B2: least of the 26 {T.min():.2f}, of the six {min(T[i] for i in range(26) if V7.name[i] in six):.2f}, middle value {np.median(T):.2f} billion years; above 2: {int((T > 2).sum())} of 26, above 5: {int((T > 5).sum())}")
opn = [6*orbit(i)[2].min() > rows[i][0].V.max() for i in range(26)]; say(all(opn), f"no place is open: six times the slowest speed on the orbit is above the largest round speed of the small halo in {sum(opn)} of 26")
c1 = [b1(rows[i][0], V7.near[i], 1e3) for i in range(26)]; n1 = sum(not (q[2] < q[1]) for q in c1); say(n1 == 26, f"SABOTAGE, tide a thousand times stronger: B1 must be refused in all 26: refused in {n1}")
class Bare: pass
n2 = 0
for i, (S, _, _) in enumerate(rows): Z = Bare(); Z.__dict__ = dict(S.__dict__); Z.H = 0*S.H; Z.P = S.P*1e-3; q = b1(Z, V7.near[i]); n2 += not (q[2] < q[1])
say(n2 == 26, f"SABOTAGE, a small halo with a thousandth of its charge and no push or wall: B1 must be refused in all 26: refused in {n2}")

print("\nLEMMAS C AND D, arithmetic only")
z = rng.normal(size=(500, 3))+1j*rng.normal(size=(500, 3)); z /= np.linalg.norm(z, axis=1)[:, None]; z[:300] = z[:300]*[1, .05, .05]; z /= np.linalg.norm(z, axis=1)[:, None]; m = rng.random(500); Q = np.einsum("i,ia,ib->ab", m, z, z.conj()); lam = np.linalg.eigvalsh(Q); y = rng.normal(size=(20000, 3))+1j*rng.normal(size=(20000, 3)); y /= np.linalg.norm(y, axis=1)[:, None]
out = (m*(1-np.abs(np.einsum('ia,ja->ij', y.conj(), z))**2)).sum(1).min()/m.sum(); say(out >= 1-lam[-1]/m.sum()-1e-12, f"C: share of the charge outside the best of 20,000 single directions {out:.4f}, never below 1 - largest eigenvalue/M = {1-lam[-1]/m.sum():.4f}")
for N, nut in ((1e6, 1e3), (1e12, 1e3)): print(f"  D: without a bias, {N:.0e} bits, {nut:.0e} touches of each bit, two equal labels: the odds that one of them has 0.95 are at most {(1-np.exp(-nut/N))/(1-4*.05*.95):.1e}")
print("\nRESULT:", "all lines ok" if not bad else f"{len(bad)} line(s) NOT OK: "+" | ".join(bad))
print("Termination line: OPN1; information only; adopts nothing; moves no gate word.")
