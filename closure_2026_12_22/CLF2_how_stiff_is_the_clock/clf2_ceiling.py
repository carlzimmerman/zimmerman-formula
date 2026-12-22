"""CLF2 step 1: the ceiling U (python3 -B clf2_ceiling.py U), and control 2, the tail (python3 -B clf2_ceiling.py T). No data. Rules FROZEN_CRITERIA.md section 2 and control 2.
Round body. Clock standing inside R: F = r^2 mu(g) g, F' = -mu_K^2 Xi r^2, F(0) = G M_b, Xi' = g. No charge outside: H = r^2 (1 - mu(h)) h, H' = mu_K^2 Xi r^2, Xi' = h. Xi and Xi' continuous at R, Xi -> 0. Units kpc, a0, so G M in a0 kpc^2."""
import os, sys, json, math, numpy as np
from scipy.integrate import solve_ivp; from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); KPC = 3.0856776e19; GMS = 6.6743e-11 * 1.98892e30; R3 = lambda M: 52.7 * (M / 1e10) ** (1 / 3); L = []; BAD = 0
def P(s): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; P(("PASS " if ok else "FAIL ") + s); BAD += not ok
law = lambda n: n / 2 + np.sqrt(n * n / 4 + n)                    # g from Newton's pull, units a0
hof = lambda y: y / (1 - y)                                      # h from y = h/(1 + h)
def outward(X, h, R, mk, far):
    """integrate the charge-free outside from R; +1 if Xi crosses zero, -1 if it turns away from zero"""
    if mk == 0: H = R * R * h / (1 + h); f = lambda r: hof(H / r ** 2); from scipy.integrate import quad; return math.copysign(1, X + quad(f, R, np.inf, limit=200)[0])
    e1 = lambda t, u: u[1]; e2 = lambda t, u: u[0] - 1e-14; e1.terminal = e2.terminal = True
    s = solve_ivp(lambda t, u: [mk * mk * u[1] * math.exp(3 * t), hof(min(max(u[0], 0) * math.exp(-2 * t), 0.999)) * math.exp(t)], (math.log(R), math.log(R + far / mk)), [R * R * h / (1 + h), X], events=(e1, e2), rtol=1e-9, atol=1e-13); return 1 if len(s.t_events[0]) else -1 if len(s.t_events[1]) else math.copysign(1, s.y[1, -1])
def halo(GM, R, mk):
    """pull at R when the action itself holds the clock still inside R"""
    def go(X0, full=False):
        s = solve_ivp(lambda t, u: [-mk * mk * u[1] * math.exp(3 * t), law(max(u[0], 1e-12) * math.exp(-2 * t)) * math.exp(t)], (math.log(1e-4 * R), math.log(R)), [GM, X0], rtol=1e-9, atol=1e-12); g = law(max(s.y[0, -1], 1e-12) / R ** 2); return g if full else outward(s.y[1, -1], g, R, mk, 40)
    a = -GM / (1e-4 * R) - 60 * math.sqrt(GM); b = -GM / (1e-4 * R)*0.5
    while go(b) < 0: b += math.sqrt(GM)
    for _ in range(50):
        c = 0.5 * (a + b)
        if go(c) > 0: b = c
        else: a = c
    return go(0.5 * (a + b), True)
# control 2: one neighbour, its law's charge ending at R_3, the full equation div((1 - mu) grad Xi) - mu_K^2 Xi = 4 pi G rho_tau against the linear tail
def full(GM, R, mk, rs):
    Mt = lambda r: law(GM / r ** 2) * r * r - GM; dM = lambda r: (Mt(r * 1.0001) - Mt(r * 0.9999)) / (0.0002 * r); r0 = 1e-3 * R
    def run(X0, dense=False):
        e1 = lambda t, u: u[1]; e2 = lambda t, u: u[0] - 1e-14; e1.terminal = e2.terminal = True; f = lambda src: (lambda t, u: [(src * dM(math.exp(t)) * math.exp(t)) + mk * mk * u[1] * math.exp(3 * t), hof(min(max(u[0], 0) * math.exp(-2 * t), 0.999)) * math.exp(t)])
        s1 = solve_ivp(f(1), (math.log(r0), math.log(R)), [max(Mt(r0), 1e-9), X0], rtol=1e-8, atol=1e-12)
        s2 = solve_ivp(f(0), (math.log(R), math.log(R + (40 / mk if mk else 1e6))), s1.y[:, -1], events=(e1, e2), rtol=1e-9, atol=1e-13, dense_output=dense); return s2
    a, b = -80 * math.sqrt(GM) - GM / r0, 0.0
    for _ in range(56):
        c = 0.5 * (a + b); s = run(c); up = len(s.t_events[0]) > 0 or s.y[1, -1] > 0            # above zero already at R: no crossing to detect
        if up: b = c
        else: a = c
    s = run(0.5 * (a + b), True); return np.array([hof(s.sol(math.log(r))[0] / r ** 2) for r in rs])
def task(j):
    kind, ft, x = j; a0 = A0[ft]; M = x if kind == "U" else 1e10; GM = GMS * M / a0 / KPC ** 2; R = R3(M); lw = law(GM / R ** 2)
    if kind == "U": g0 = halo(GM, R, 0.0) / lw - 1; return j, (g0, lw, lw * R * R / GM - 1, {t: brentq(lambda m: halo(GM, R, m) / lw - 1 - t, 1e-4, 0.02 * (1e10 / M) ** (1 / 3), xtol=2e-6) * 1e3 for t in (0.05, 0.10, 0.20)})
    m = x / 1e3; rs = R * np.array([1.001, 1.5, 2, 3, 5]); Mt = lw * R * R - GM; return j, Mt * (1 + m * rs) * np.exp(-m * rs) / rs ** 2 / full(GM, R, m, rs) - 1
if __name__ == "__main__":
    from multiprocessing import Pool
    PT = sys.argv[1]; J = [("U", f, M) for f in A0 for M in (1e9, 1e10, 1e11)] if PT == "U" else [("T", f, m) for f in A0 for m in (1.0, 2.0, 4.0, 6.3, 10.0, 16.0, 25.0, 40.0)]
    with Pool(4) as pool: Z = dict(pool.imap_unordered(task, J, chunksize=1))
    if PT == "U":
        U = {}
        for ft in A0:
            for M in (1e9, 1e10, 1e11):
                g0, lw, ch, row = Z["U", ft, M]; U[f"{ft}_{M:.0e}"] = row; ck(abs(g0) < 1e-6, f"{ft} M_b {M:.0e}: mu_K = 0 returns the law at R_3 ({g0:+.0e}); pull there {lw:.4f} a0, clock charge over ordinary matter inside R_3 {ch:.1f}")
                P(f"     R_3 {R3(M):.1f} kpc: the pull at R_3 is above the law by 5, 10, 20 per cent at mu_K = {row[0.05]:.2f}, {row[0.10]:.2f}, {row[0.20]:.2f} per Mpc; mu_K R_3 = {row[0.10]*R3(M)/1e3:.3f} at 10 per cent")
            P(f"U {ft} = {U[f'{ft}_1e+10'][0.10]:.2f} per Mpc")
        json.dump(dict(U={f: U[f + "_1e+10"][0.10] for f in A0}, table=U), open(HERE + "/clf2_ceiling.json", "w"), indent=1)
    else:
        for ft in A0:
            for m in (1.0, 2.0, 4.0, 6.3, 10.0, 16.0, 25.0, 40.0): d = Z["T", ft, m]; ck(np.abs(d).max() < 0.10, f"{ft} mu_K {m:g}: linear tail over the full equation less one, at 1, 1.5, 2, 3, 5 R_3: {d.round(3)}")
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); open(HERE + ("/clf2_ceiling.out" if PT == "U" else "/clf2_tail.out"), "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
