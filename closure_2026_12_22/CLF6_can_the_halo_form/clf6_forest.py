"""CLF6 addendum A1: which constant comoving stiffness loses as much structure as a history mu_0 (1+z)^p? python3 -B clf6_forest.py <power> | known -> clf6_forest_<arg>.out
Growth with the action's split law, k and mu physical: cold row own pull over 1 + k^2/mu^2 plus the ordinary part's, ordinary row full pull (FRS1, CTS1). No data."""
import sys, os, json, numpy as np; from scipy.integrate import solve_ivp; from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); Ob, Oc = .0224 / .674 ** 2, .12 / .674 ** 2; Om = Ob + Oc; fc, fb = Oc / Om, Ob / Om; ZS = (2.2, 3., 4.2); L = []
def P(s): print(s, flush=True); L.append(s)
def grow(k, mu, zs):
    def f(N, y):
        a = np.exp(N); Oa = Om * a ** -3 / (Om * a ** -3 + 1 - Om); h = -1.5 * Oa; J = (k / a / mu(1 / a - 1)) ** 2; s = 1.5 * Oa; return [y[1], -(2 + h) * y[1] + s * (fc * y[0] / (1 + J) + fb * y[2]), y[3], -(2 + h) * y[3] + s * (fc * y[0] + fb * y[2])]
    t = np.log(1 / (1 + np.array(zs)[::-1])); r = solve_ivp(f, (np.log(1e-3), t[-1]), [1, 1, 0, 1], t_eval=t, rtol=1e-8, atol=1e-10); return np.array([(fc * r.y[0] + fb * r.y[2])[::-1], r.y[2][::-1]])
def T2(k, mu, zs=ZS, d={}): d.setdefault(zs, grow(1., lambda z: 1e12, zs)); return (grow(k, mu, zs) / d[zs]) ** 2
a = sys.argv[1]; bad = 0
if a == "known":
    m = json.load(open(HERE + "/../../closure_2026_12_10/FRS1_forest_row_split_law/frs1.json"))["members"]; w = 0
    for kc in ("14.2", "30.0"):
        for k in m[kc]["H1|split|A"]["T2"]["z3"]:
            t = T2(float(k) * .674, lambda z: float(kc) * (1 + z), (2., 3.)); s = np.array([[m[kc][f"H1|split|{v}"]["T2"][z][k] for z in ("z2", "z3")] for v in "AB"]); w = max(w, np.abs(t - s).max())
    bad = w > .01; P(f"{'FAIL' if bad else 'PASS'} FRS1's stored losses for 14.2 and 30 per Mpc, seven wavenumbers, z 2 and 3, all matter and ordinary: largest difference {w:.4f} (line 0.01)")
else:
    p = float(a)
    for m0 in (6.3, 8., 10.):
        q = []
        for k in (2., 5., 10.):
            t = T2(k, lambda z: m0 * (1 + z) ** p)[0]; q.append([np.exp(brentq(lambda l: T2(k, lambda z: np.exp(l) * (1 + z))[0][i] - t[i], 0, np.log(3e4), xtol=1e-4)) for i in range(3)])
        q = np.array(q); s = q.min(); P(f"mu_0 {m0:g}, power {p:g}: physical {m0*3.2**p:.0f} at z 2.2, {m0*3401**p:.2e} at z 3400, {m0*(4.26e8)**p:.1e} at z 4.3e8. Same loss as constant comoving {np.array2string(q.round(0), separator=' ').replace(chr(10), '')} (rows k 2, 5, 10; columns z 2.2, 3, 4.2); smallest {s:.0f}: T {'MET' if s >= 30 else 'NOT MET'}, F {'MET' if s >= 100 else 'NOT MET'}")
open(f"{HERE}/clf6_forest_{a}.out", "w").write("\n".join(L) + "\n"); sys.exit(int(bad))
