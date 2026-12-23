"""OPR11 T4 and S3: the early universe. T4: pull of the unevenness of the cold part against the threshold. S3: growth with a push that travels at c_s.
python3 -B opr11_early.py [turned] -> opr11_early.out/.json (turned: push with its sign turned round, separate output, exit 1). FROZEN_CRITERIA.md. Information only; kappa = 1/2, 5.41 and L* FITTED."""
import sys, json, numpy as np
from scipy.integrate import solve_ivp, quad
np.trapezoid = getattr(np, "trapezoid", None) or np.trapz
SAB = sys.argv[1:] == ["turned"]; SG = -1. if SAB else 1.; L = []; BAD = 0
def P(s=""): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
h, OM, OB, S8, NS, TC = .674, .315, .0493, .81, .965, 2.7255; OR = 4.15e-5 / h ** 2; OL = 1 - OM - OR; H0 = h * 100 / 3.0857e19; MPC = 3.0857e22; KM = 1e3
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def H(a): return H0 * np.sqrt(OR / a ** 4 + OM / a ** 3 + OL)
def Tnw(k):
    """Eisenstein and Hu 1998, no wiggles; k in 1/Mpc"""
    w, wb = OM * h * h, OB * h * h; s = 44.5 * np.log(9.83 / w) / np.sqrt(1 + 10 * wb ** .75); al = 1 - .328 * np.log(431 * w) * OB / OM + .38 * np.log(22.3 * w) * (OB / OM) ** 2
    G = OM * h * (al + (1 - al) / (1 + (.43 * k * s) ** 4)); q = k / h * (TC / 2.7) ** 2 / G; l0 = np.log(2 * np.e + 1.8 * q); return l0 / (l0 + (14.2 + 731 / (1 + 62.5 * q)) * q * q)
W = lambda x: 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
K = np.geomspace(1e-4, 50, 6000); lk = np.log(K); P0 = K ** NS * Tnw(K) ** 2; s2 = np.trapezoid(K ** 3 * P0 * W(K * 8 / h) ** 2 / (2 * np.pi ** 2), lk); P0 *= S8 ** 2 / s2
ck(abs(np.sqrt(np.trapezoid(K ** 3 * P0 * W(K * 8 / h) ** 2 / (2 * np.pi ** 2), lk)) / S8 - 1) < .01, "sigma8 comes back")
def grow(k, cs, z1=1000., z2=3., full=False):
    """amplitude of one ripple of the cold part, all matter cold; the clock's field X obeys X'' + 3 H X' + (c_s k/a)^2 (X - X_static) = 0, X_static = a^2 4 pi G rho d (k^2 taken out), push = X/a^2, off at the start. x = ln a. (The first run put the wave equation on the push itself with 2 H: DEPARTURES.md)"""
    a1, a2 = 1 / (1 + z1), 1 / (1 + z2); f4 = lambda a: 1.5 * OM * H0 ** 2 / a ** 3
    def f(x, y):
        a = np.exp(x); Ha = H(a); d, v, p, q = y; w2 = (cs * KM / MPC * k / a) ** 2 if cs else 0.
        return [v / Ha, (-2 * Ha * v + f4(a) * d - SG * p / a ** 2) / Ha, q / Ha, (-3 * Ha * q - w2 * (p - a * a * f4(a) * d)) / Ha]
    y0 = [1., H(a1), 0., 0.]; m = max(cs * KM / MPC * k / a1 / H(a1), 1.); r = solve_ivp(f, (np.log(a1), np.log(a2)), y0, method="DOP853", rtol=1e-8, atol=[1e-10, 1e-24, 1e-40, 1e-54], max_step=min(.05, .5 / m) if m < 2e4 else .05, dense_output=full)
    return r.y[0, -1]
g0 = grow(1., 0.); E_ = lambda a: H(a) / H0; Dg = lambda a: 2.5 * OM * E_(a) * quad(lambda u: 1 / (u * E_(u)) ** 3, 1e-8, a)[0]
aa = np.array([1 / 1001., 1 / 4.]); y_ = aa / (OR / OM); mz = (1 + 1.5 * y_); ck(True, f"growth from z 1000 to 3 without push: {g0:.1f}; matter alone (1 + 3y/2, started in its own mode): {mz[1] / mz[0]:.1f}")
def f2(x, y): a = np.exp(x); return [y[1] / H(a), (-2 * H(a) * y[1] + 1.5 * OM * H0 ** 2 / a ** 3 * y[0]) / H(a)]
a1 = 1 / 1001.; ym = a1 / (OR / OM); r = solve_ivp(f2, (np.log(a1), np.log(.25)), [1 + 1.5 * ym, 1.5 * ym * H(a1)], rtol=1e-9, atol=1e-30); ck(abs(r.y[0, -1] / mz[1] - 1) < .01, f"the usual growing mode is kept: {r.y[0, -1] / mz[1]:.4f}")
# ---------------- T4
P(); P("T4, THRESHOLD. Typical pull (rms) of the unevenness of the cold part, k up to 50 per Mpc, in a0, and three times it over the threshold D0 of y0 = 0.05 and 0.185")
zs = [0, 1, 2, 3, 5, 10, 20, 50, 100, 300, 1000, 3000]; ye = lambda a: 1 + 1.5 * a / (OR / OM); D3 = Dg(1 / 1.001) if False else None
def Dz(z):
    """growth over today's: matter with radiation, times the usual late slowing"""
    a = 1 / (1 + z); late = lambda a: Dg(a) / a / (Dg(1e-3) / 1e-3); return ye(a) / ye(1.) * late(a) / late(1.)
rms = {}
for z in zs:
    a = 1 / (1 + z); g = 1.5 * OM * H0 ** 2 / a ** 3 * a * MPC; rms[z] = g * Dz(z) * np.sqrt(np.trapezoid(K ** 3 * P0 / K ** 2 / (2 * np.pi ** 2), lk))
P("z      | pull, m/s^2 | canonical a0: pull, 3x/D0(0.05), 3x/D0(0.185) | alt")
for z in zs: P(f"{z:6g} | {rms[z]:.2e}   | " + " | ".join(f"{rms[z] / A0[f]:.3f}, {3 * rms[z] / A0[f] / (.05 / 1.05):6.1f}, {3 * rms[z] / A0[f] / (.185 / 1.185):6.1f}" for f in A0))
n = np.log(rms[1000] / rms[3]) / np.log(1001 / 4); n2 = np.log(rms[3000] / rms[1000]) / np.log(3001 / 1001); P(f"the pull climbs as (1 + z)^{n:.2f} from z 3 to 1000 and ^{n2:.2f} from 1000 to 3000")
quiet = {}
for f in A0:
    for y0 in (.02, .03, .05, .08, .13, .185):
        D0 = y0 / (1 + y0); bad = [z for z in zs if 3 * rms[z] / A0[f] > D0]; need = max(np.log(3 * rms[z] / A0[f] / D0) / np.log(1 + z) for z in zs if z > 0); quiet[f"{f}|{y0}"] = (min(bad) if bad else None, need); P(f"{f} y0 {y0:g}: push off up to z {'all' if not bad else 'below ' + format(min(bad), 'g')}; a threshold rising as (1 + z)^{max(need, 0):.2f} would keep it off" + (" (but it is on today already)" if 0 in bad else ""))
# ---------------- S3
P(); P("S3, SLOW. Amplitude at z = 3 over the one without push, ripple of k per Mpc")
CS = [1., 1.5, 2., 3., 4., 6., 8., 10., 15., 20., 30.]; KS = [10., 20., 47.]; T = {}
P("c_s km/s | " + " | ".join(f"k {k:g}" for k in KS))
for cs in CS: T[cs] = [abs(grow(k, cs)) / g0 for k in KS]; P(f"{cs:8g} | " + " | ".join(f"{x:.3f}" for x in T[cs]))
v = np.array([T[c][2] for c in CS]); i = int(np.argmax(v < .5)) if (v < .5).any() else None
lim = None if i is None else (CS[0] if i == 0 else float(np.interp(.5, [v[i], v[i - 1]], [CS[i], CS[i - 1]]))); est = [abs(1 / (1 + (1.5 * OM * H0 ** 2 * 64) / (c * KM / MPC * 47 * 4) ** 2)) for c in CS]; P("    share of the push that is on at z = 3, k = 47, by the estimate only: " + " ".join(f"{c:g}: {x:.2f}" for c, x in zip(CS, est)))
P(f"S3 largest c_s with at least half the amplitude at k = 47: {'none of the grid is too fast' if lim is None else ('below ' if i == 0 else '') + format(lim, '.2f') + ' km/s'}")
P(("SABOTAGE" if SAB else "ALL PASS" if not BAD else f"{BAD} FAIL")); nm = "opr11_early" + ("_turned" if SAB else ""); open(nm + ".out", "w").write("\n".join(L) + "\n"); json.dump(dict(rms=rms, quiet=quiet, slow=T, lim=lim), open(nm + ".json", "w"), indent=0); sys.exit(1 if SAB or BAD else 0)
