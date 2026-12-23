"""KWH1B check (a) once more, after the reading: the halo that ends at R_3 solved directly, not read off a table of constants by a straight line (DEPARTURES D9). python3 -B kwh1b_checks_a.py -> kwh1b_checks_a.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from kwh1b_halos import *
from scipy.optimize import brentq
use(0); R3 = lambda M: 52.7 * (M / 1e10) ** (1 / 3); L = []
CLF = {("canonical", 1e10): 3.52, ("canonical", 1e11): 1.98, ("alt", 1e10): 3.35, ("alt", 1e11): 1.89}
def P(s): print(s, flush=True); L.append(s)
def one(m, c): return scan(m, np.array([c]), 1., True, XTOP)[1][0, 0]
def line(M, ft, mu, n):
    r = float(rM(M, ft)); m = (mu / 1e3 * r) ** 2; i, e, k = scan(m, np.geomspace(.25, 80, n), 1., True, XTOP); ok = k > 0; x3 = R3(M) / r; return (1 + math.exp(np.interp(math.log(x3), e[ok, 0, 0] - .5 * math.log(m), np.log(e[ok, 0, 1])))) / ell0(x3) - 1
def direct(M, ft, mu):
    r = float(rM(M, ft)); m = (mu / 1e3 * r) ** 2; x3 = R3(M) / r; t = math.log(x3) + .5 * math.log(m); C = np.geomspace(.25, 80, 90); i, e, k = scan(m, C, 1., True, XTOP); ok = np.flatnonzero(k > 0); d = e[ok, 0, 0] - t; j = np.flatnonzero(d[1:] * d[:-1] < 0)[0]
    return (1 + one(m, brentq(lambda c: one(m, c)[0] - t, C[ok[j]], C[ok[j + 1]], xtol=1e-9))[1]) / ell0(x3) - 1
P("KWH1B check (a), theta 0: stiffness (per Mpc) at which a halo ending at R_3 has ten per cent extra pull there"); good = True
for (ft, M), w in CLF.items():
    z = lambda f: brentq(lambda t: f(t) - .1, w * .95, w * 1.05, xtol=1e-4); a = z(lambda t: direct(M, ft, t)); ok = abs(a / w - 1) < .02; good &= ok
    P(f"{'PASS' if ok else 'FAIL'} {ft} {M:.0e}: solved directly {a:.3f}, CLF2 {w} ({100*(a/w-1):+.1f} per cent); read off 90 constants by a straight line {z(lambda t: line(M, ft, t, 90)):.3f}, off 260 {z(lambda t: line(M, ft, t, 260)):.3f}")
P("ALL PASS" if good else "NOT ALL PASS"); P(END); open(os.path.join(HERE, "kwh1b_checks_a.out"), "w").write("\n".join(L) + "\n")
