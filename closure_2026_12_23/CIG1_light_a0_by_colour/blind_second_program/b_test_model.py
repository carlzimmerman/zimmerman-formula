"""Known answers for b_model.py: closed limits and a slow separate integration. python3 -W ignore -B b_test_model.py -> b_test_model.out"""
from b_model import *
import sys
from scipy.integrate import quad
OUT = []


def P(s): print(s, flush=True); OUT.append(s)


def slow(R, Mp, Mg, a0, rc, curve):
    """straight from densities: g from g_N, extra mass by a numerical slope, projection by adaptive integration"""
    B = lambda r: Mp + Mg * min(r / 100, 1)

    def extra(r):
        gN = G * B(r) / r ** 2
        g = gN / 2 + np.sqrt(gN ** 2 / 4 + gN * a0) if curve == "simple" else gN / -np.expm1(-np.sqrt(gN / a0))
        return g * r * r / G - B(r)
    rho = lambda r: ((extra(r * 1.0001) - extra(r * .9999)) / (2e-4 * r) if r < rc else 0.) / (4 * np.pi * r * r) + (Mg / (4 * np.pi * 100 * r * r) if r < 100 else 0.)

    def Sig(x, eps=1e-8):
        o = 0
        for lo, hi in ((x, 100.), (max(x, 100.), rc)):
            if hi > lo: o += 2 * quad(lambda z: rho(np.hypot(x, z)), np.sqrt(max(lo ** 2 - x * x, 0)), np.sqrt(hi ** 2 - x * x), epsrel=eps, limit=300)[0]
        return o
    lo = quad(lambda t: 2 * np.pi * np.exp(2 * t) * Sig(np.exp(t), 1e-6), np.log(1e-3), np.log(R), epsrel=1e-5, limit=300)[0]
    return ((Mp + lo) / (np.pi * R * R) - Sig(R)) / 1e6


w = []
for lab, a in (("point, cut 1 Mpc", (7e10, 0., 1.131e-10 * A0U, 1000., "simple")), ("point, cut 300 kpc", (3e11, 0., 9.36e-11 * A0U, 300., "simple")), ("point, McGaugh's curve", (2e11, 0., 1.2e-10 * A0U, 1000., "mcgaugh")), ("hot gas spread to 100 kpc", (1e11, 6e10, 1.131e-10 * A0U, 1000., "simple"))):
    d = max(abs(float(excess(R, *a)) / slow(R, *a) - 1) for R in (65., 98., 140., 280.)); w.append(d); P(f"{lab}: largest difference from the slow integration at 65, 98, 140, 280 kpc {d:.1e}")
f = float(excess(200., 1e10, 0., 1e-6 * A0U, 1e7)) / (np.sqrt(1e10 * 1e-6 * A0U / G) / 800 / 1e6); w.append(abs(f - 1)); P(f"very strong a0, no cut: over root(M a0 / G) / (4 R) {f:.4f}")
f = float(excess(60., 1e11, 0., 1e-22 * A0U, 1000.)) / (1e11 / np.pi / 3600 / 1e6); w.append(abs(f - 1)); P(f"a0 to zero: over M / (pi R^2) {f:.6f}")
lm = np.random.default_rng(1).uniform(9.5, 12.3, 200); m = 10 ** lm
for c, g in (("blue", cold_gas), ("red", hot_gas)): d = np.abs(Recipe(c).at(lm, -9.9467) / ring_excess(m + g(m), 0 * m, 10 ** -9.9467 * A0U, 1000.) - 1).max(); w.append(d); P(f"table against direct sums, {c}, 200 masses, a0 between nodes: largest difference {d:.1e}")
x = 10 ** np.array([10.6, 11, 11.4]); P("gas over stars at 10^10.6, 10^11, 10^11.4: cold (blue) " + " ".join(f"{v:.3f}" for v in cold_gas(x) / x) + "; hot (red) " + " ".join(f"{v:.3f}" for v in hot_gas(x) / x))
P("light in the seven rings, 10^11 stars, blue, a0 1.131e-10: " + " ".join(f"{v:.2f}" for v in Recipe("blue").at(np.array([11.]), np.log10(1.131e-10))[0]))
P("PASS" if max(w) < 3e-3 else "FAIL")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "b_test_model.out"), "w").write("\n".join(OUT) + "\n")
