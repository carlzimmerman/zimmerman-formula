"""BRK1 blind: does the orbit code repeat known answers? (a) energy kept without braking; (b) sinking time of a circular orbit against the textbook sum; (c) merging times of Boylan-Kolchin et al. 2008."""
from bb_model import *
import bb_model as B
out = []; say = lambda s: (print(s, flush=True), out.append(s))
M0 = 1e13; z = ZE
B.grow = lambda M: np.full(len(_z), M)                                                     # a host that does not grow
c = cvir(M0, z); 
def one(r, vr, vt, m, t): n = len(r); return dict(t=np.full(n, t), r=r, vr=vr, vt=vt, m=np.full(n, m), cs=np.full(n, 8.), rv=np.full(n, rvir(m, z)))
_tr = B.track
def trk(M0, n=400, tmax=60.): t = np.linspace(-tmax, .01, n); o = np.ones(n); return t / TU, M0 * o, rvir(M0, z) / c * o, M0 / mu(c) * o, 1e3 * o, 1. * o
B.track = trk
rs, m0, Rv = rvir(M0, z) / c, M0 / mu(c), rvir(M0, z); V = lambda r: np.sqrt(G * m0 * mu(r / rs) / r); phi = lambda r: -G * m0 * np.log1p(r / rs) / r
r = np.full(6, Rv); s = np.array([.05, .2, .4, .6, .8, 1.]); A = one(r, -V(r) * np.sqrt(1 - s ** 2), V(r) * s, 1e10, 10.); E0 = .5 * (A["vr"] ** 2 + A["vt"] ** 2) + phi(r); L0 = A["vt"] * r
T0 = time.time(); rf, mf, rp, ns = run(A, M0, 0., 0., alpha=0.); dt = time.time() - T0
lo, hi = np.full(6, 1e-3), np.full(6, 1.) * Rv
for i in range(6):
    rr = np.geomspace(1e-2, Rv * 1.6, 400000); q = 2 * (E0[i] - phi(rr)) - (L0[i] / rr) ** 2; lo[i] = rr[np.flatnonzero(q > 0)[0]] if (q > 0).any() else rr[q.argmax()]
say(f"(a) closest approach after 10 Gyr against the exact one, spin 0.05 to 1: " + " ".join(f"{a:.2f}/{b:.2f}" for a, b in zip(rp, lo)) + f" kpc; {ns / 6:.0f} steps per orbit set, {dt / ns * 1e9:.0f} ns a step")
# (b) circular, integrate the textbook torque: d(rV)/dt = -r a_df
m = 3e11; rr = Rv * .7; t = 0.; h = -1e-3
Lr = np.linspace(8., rr, 20001); x = Lr / rs; rho = m0 / (4 * np.pi * Lr * (Lr + rs) ** 2); sg = np.sqrt(.21622 * G * m0 / rs) * 1.4393 * x ** .354 / (1 + 1.1756 * x ** .725); from scipy.special import erf
X = V(Lr) / np.sqrt(2) / sg; a = 4 * np.pi * G ** 2 * m * np.log1p(M0 / m) * rho * (erf(X) - 2 * X / np.sqrt(np.pi) * np.exp(-X * X)) / V(Lr) ** 2; J = Lr * V(Lr); dtdr = np.gradient(J, Lr) / (Lr * a); tt = np.r_[0, np.cumsum((dtdr[1:] + dtdr[:-1]) / 2 * np.diff(Lr))]; Tsink = tt[-1] * TU
lo, hi = 0., 58.
for _ in range(18):
    T = (lo + hi) / 2; rf = run(one(np.array([rr]), np.array([0.]), np.array([V(rr)]), m, T), M0, 1., 0., alpha=0.)[0][0]; lo, hi = (T, hi) if rf > 0 else (lo, T)
say(f"(b) circular orbit from 0.7 virial radii, mass ratio 0.03, no stripping: sinks in {T:.2f} Gyr, textbook sum {Tsink:.2f} Gyr")
def merge(m, eta, K, S=0.):
    """circular radius = virial radius, circularity eta"""
    Ec = .5 * V(Rv) ** 2 + phi(Rv); vt = eta * V(Rv); vr = np.sqrt(max(2 * (Ec - phi(Rv)) - vt ** 2, 0)); lo, hi = 0., 58.
    for _ in range(14): T = (lo + hi) / 2; f = run(one(np.array([Rv]), np.array([-vr]), np.array([vt]), m, T), M0, K, S, alpha=.6, lost=1e-4)[0][0]; lo, hi = (T, hi) if f > 0 else (lo, T)
    return T
td = np.sqrt(Rv ** 3 / (G * M0)) * TU
for q in (.05, .1, .3):
    for et in (.33, .65, .9):
        bk = .216 * (1 / q) ** 1.3 / np.log(1 + 1 / q) * np.exp(1.9 * et) * td; ts = {K: merge(q * M0, et, K) for K in (.5, .75, 1., 1.5)}; ks = np.array(list(ts)); v = np.array(list(ts.values())); k = v < 57
        say(f"(c) mass ratio {q}, circularity {et}: Boylan-Kolchin {bk:5.1f} Gyr; mine for K 0.5/0.75/1/1.5: " + " ".join(f"{x:5.1f}" for x in v) + (f"; equal at K = {np.exp(np.interp(-np.log(bk), -np.log(v[k]), np.log(ks[k]))):.2f}" if k.sum() > 1 else ""))
open(os.path.join(HERE, "bb_check_orbit.out"), "w").write("\n".join(out) + "\n")
