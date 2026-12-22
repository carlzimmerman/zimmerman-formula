#!/usr/bin/env python3
"""SYN4: hidden conflicts of the best sets.  python3 -B syn4_algebra.py -> syn4_algebra.out;  MUTATE=1 removes the range term, exit 1.
Growth recipe, web field and xi edges as in NWT26 (read there, rewritten here); the all-mass column is new. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); MUT = os.environ.get("MUTATE") == "1"; OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def chk(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
P(f"SYN4 algebra{' MUTATE (no range term)' if MUT else ''}. Information only.")
P("\n== 1. Deep wells: the range term with a free clock (LAM) and with the leaf condition on the momentum (PIC)")
n, K, et, e, lam, q, s = sp.symbols("n K eta e lambda q s", positive=True); K0 = sp.symbols("K_0", positive=True)
T = e * K ** 2 * (K0 / K) ** 2 * (K0 / K) ** (-n) * et ** 2                 # xi K0^2 (K/K0)^n eta^2 with e = xi (K/K0)^(n-2) taken at K = K0
at = lambda x: sp.simplify(x.subs(K0, K))
Tkk, Tke, Tee = at(sp.diff(T, K, 2)), at(sp.diff(T, K, et)), at(sp.diff(T, et, 2))
def mass(c): return sp.simplify(Tee - Tke ** 2 / (2 * c + Tkk))            # K eliminated from -(c K^2) - T; mass term of eta, waves longer than the reach
def edge(c): return sp.simplify(sp.solve(sp.Eq(mass(c), 0), e)[0] * n * (n + 1) / 2 * et ** 2)
P(f"   mass term of eta after K is eliminated, stiffness c K^2: {sp.factor(mass(lam))}; it is positive while n(n+1)/2 e eta^2 < {edge(lam)}")
chk("same_as_NWT26", sp.simplify(edge(lam) - lam) == 0, "with c = lambda this is NWT26's condition")
P("   With PIC the momentum's trace is fixed on the leaf, so K keeps general relativity's own stiffness c = 2/3 and the bound is 2/3 in place of lambda = 9.2e-4.")
P("   If the range term is written with the fixed momentum itself (a function of leaf time only), K cannot answer at all and the condition disappears.")
for nm, a, b in (("cluster 1e14, z 1", 2.3e-2, 2.7e-2), ("galaxy 1e11, z 2.5", 8.4e-3, 9.9e-3), ("cluster 1e14, z 2.5", 2.0e-1, 2.4e-1)):
    P(f"   {nm}, n = 10 (nwt26.out): {a:.1e} / {b:.1e}: over the LAM line by {a/9.2e-4:.0f} / {b/9.2e-4:.0f}, under the PIC line by {2/3/a:.0f} / {2/3/b:.0f}")
P("\n== 2. Growth")
MPC, C = 3.0856775814913673e22, 2.99792458e8; Om, h, fb = 0.315, 0.674, 1 / 6.41; H0 = h * 1e5 / MPC; hc = H0 / C * MPC
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; E2 = lambda a: Om / a ** 3 + 1 - Om
W = lambda y: math.sqrt(.25 + 1 / y) - .5; Wm = lambda y: W(y) - 1 / y / (6 * math.sqrt(.25 + 1 / y))
kv = np.geomspace(1e-5, 1e2, 6000); itg = lambda F: float(np.sum(.5 * (F[1:] + F[:-1]) * np.diff(kv))); q_ = kv / (Om * h * h)
Tk = np.log(1 + 2.34 * q_) / (2.34 * q_) * (1 + 3.89 * q_ + (16.1 * q_) ** 2 + (5.46 * q_) ** 3 + (6.71 * q_) ** 4) ** -.25; Pk = kv ** .965 * Tk ** 2; xw = kv * 8 / h
Pk *= .81 ** 2 / itg(Pk * (3 * (np.sin(xw) - xw * np.cos(xw)) / xw ** 3) ** 2 * kv ** 2 / (2 * math.pi ** 2)); GR = 1.5 * H0 ** 2 * Om * math.sqrt(itg(Pk / (2 * math.pi ** 2))) * MPC
def run(kM, a0, xi, nn, reads, ai=1e-3):
    """[cold, baryons]; reads = None (no law), 'b' (law reads and moves baryons only) or 'all' (law reads all mass and moves both)"""
    std = None if reads is None else run(kM, a0, 0, 2, None, ai); d0 = None if std is None else (1 - fb) * std(0)[0] + fb * std(0)[1]
    def f(t, y):
        a = math.exp(t); e2 = E2(a); om = Om / a ** 3 / e2; fr = 2 - 1.5 * om; dt = (1 - fb) * y[0] + fb * y[1]; g = 1.5 * om * dt; ex = 0.
        if reads:
            u = std(t); D = ((1 - fb) * u[0] + fb * u[1]) / d0; kp = kM / a; rng = 0 if MUT else 4.5 * xi * hc ** 2 * e2 ** (nn / 2)
            if reads == "b": yy = fb * GR * D / a ** 2 * max(y[1] / max(u[1], 1e-30), 1e-3) / a0; src = fb * y[1]
            else: yy = GR * D / a ** 2 * max(dt / ((1 - fb) * u[0] + fb * u[1]), 1e-3) / a0; src = dt
            ex = 1.5 * om * src * kp ** 2 / (kp ** 2 / Wm(max(yy, 1e-9)) + rng)
        return [y[2], y[3], g + (ex if reads == "all" else 0) - fr * y[2], g + ex - fr * y[3]]
    return solve_ivp(f, (math.log(ai), 0), [1, 0, 1, 0], rtol=1e-7, atol=1e-10, dense_output=True).sol
def over(kM, a0, xi, nn, reads, a, gas=False):
    y, u = run(kM, a0, xi, nn, reads)(math.log(a)), run(kM, a0, 0, 2, None)(math.log(a)); m = lambda v: v[1] if gas else (1 - fb) * v[0] + fb * v[1]; return m(y) / m(u) - 1
XI = {("canonical", 6): 1.59e4, ("alt", 6): 1.44e4, ("canonical", 8): 1.29e4, ("alt", 8): 1.17e4, ("canonical", 10): 1.05e4, ("alt", 10): 9.54e3}; ST = {("canonical", 8): .84, ("alt", 8): .93, ("canonical", 10): .64, ("alt", 10): .71}
top = lambda f, nn, r: 100 * max(over(k, A0[f], XI[f, nn], nn, r, a) for k in (.05, .2) for a in (1 / 3, 1.)); g3 = lambda f, nn, r: 100 * max(over(3., A0[f], XI[f, nn], nn, r, a, True) for a in (1 / 5.2, .25, 1 / 3.2)); RES = {}
P("   xi at NWT26's lens edge. LAM adds lambda's own 0.56 to 0.74 per cent (provisional); PIC adds nothing. Line 2 per cent; gas line 5 per cent (NWT9's own).")
for (f, nn), x in XI.items():
    RES[f, nn] = [top(f, nn, "b"), g3(f, nn, "b"), top(f, nn, "all"), g3(f, nn, "all")]; r = RES[f, nn]
    P(f"   [{f}] n {nn:2d}: law on baryons +{r[0]:.2f} (gas +{r[1]:.2f}); with LAM +{r[0]+.56:.2f} to +{r[0]+.74:.2f} | law on ALL mass +{r[2]:.2f} (gas +{r[3]:.2f}), " + ("within 2 and 5" if r[2] < 2 and r[3] < 5 else "FAILS"))
chk("stored_growth", all(abs(RES[k][0] - v) < .03 for k, v in ST.items()), "law on baryons returns nwt26.out's " + ", ".join(f"{v}" for v in ST.values()))
e4 = [1 + over(.05, A0[f], 0, 2, "all", 1 / 3) for f in A0]; chk("E4", all(abs(x / y - 1) < .1 for x, y in zip(e4, (4.76, 5.40))), f"no range term, law on all mass: {e4[0]:.2f} / {e4[1]:.2f} times at z 2; NWT3's E4 has 4.76 / 5.40")
P("\n   How far must xi rise for a law on all mass (n = 10)? Reach falls with it (NWT26: 0.5 Mpc allows xi 8.51e4 / 7.72e4).")
for f, x5 in (("canonical", 8.51e4), ("alt", 7.72e4)):
    XI[f, 10] = x5; P(f"   [{f}] xi {x5:.2e} (reach 0.5 Mpc): growth +{top(f, 10, 'all'):.2f} per cent, gas +{g3(f, 10, 'all'):.2f}")
P("\n== 3. A wall before the smooth cosmos drops below it")
for w in (60, 70): P(f"   wall {w} rho_crit: the smooth cold part is denser than it before z = {(w / (Om * (1 - fb))) ** (1/3) - 1:.1f}. No conflict with A9 or PIC as such; the wall must appear later, or be a change of phase (LIQ)")
P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, f"syn4_algebra{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
