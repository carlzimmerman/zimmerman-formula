"""CLF3: what a galaxy's own surroundings do to a weak outside push of the clock (criteria section 5 asked for the factor). python3 -B clf3_push.py. No data.
delta S = w(x) cos(theta) about the halo solution. Inside R (held, law): (x^2 L w')' = 2 T w, L = J''(u), T = u/(1+u), w -> x at the centre. At R: w and the clock's flux are continuous (no charge in a skin). Outside: psi = -F_u w' + F_S w, (x^2 psi)' = -2 (F/u) w - x^2 (-F_S w' + eta_SS w).
Far away w -> e 3 i_1(x), the field a distant neighbour would give with the galaxy absent. Printed: push at the edge, w(R)/R, over e. The forecast puts e itself at the edge."""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from clf3_term import *; from scipy.integrate import solve_ivp
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); KM = 6.6743e-11 * 1.98892e30 / 3.0856776e19 ** 2; Jpp = lambda u: 1 - 1 / (1 + u) ** 2; L = []; i1 = lambda x: (x * np.cosh(x) - np.sinh(x)) / x ** 2; k1 = lambda x: np.exp(-x) * (1 + x) / x ** 2
def P(s): L.append(s); print(s, flush=True)
def coef(u, S, th):
    a = float(u1of(S, th)); X = a * a / (1 + a)
    if u >= a: return 1 / (1 + u) ** 2, 0.0, 1 / (1 + u), 0.0
    if u <= X: return (1 - th) / (1 + u) ** 2, 0.0, (1 - th) / (1 + u), 1.0
    g = (1 + a) / a; return 1 / (1 + u) ** 2 + th * Jpp(u), -S * g, float(flux(u, S, th)) / u, (a - u) * g + S * (1 + u / a ** 2) * S * g / (th * Jpp(a))
def push(m, th, fam, cap=None):
    """cap: the halo ends there if the largest halo reaches further"""
    lnA, x, S, u, Ph, xc, Q, Sc = fam; R = halo(m, th, fam)[0]; R = min(R, cap) if cap else R; uR = float(law(m / R ** 2)); q = m / uR; ok = np.isfinite(xc); a = np.interp(np.log(q), np.log(Q[ok]), lnA[ok]); j = np.searchsorted(lnA, a); wt = (a - lnA[j - 1]) / (lnA[j] - lnA[j - 1]); g = x < 14; xs = x[g][::-1]; f = lambda Z: np.exp((1 - wt) * np.log(Z[g, j - 1]) + wt * np.log(Z[g, j]))[::-1]; sS, sU = f(S), f(u); lx = np.log(xs); G = lambda y: (np.exp(np.interp(np.log(y), lx, np.log(sU))), np.exp(np.interp(np.log(y), lx, np.log(sS))))
    ins = lambda y, s: (lambda U: [s[1] / (y * y * Jpp(U)), 2 * U / (1 + U) * s[0]])(float(law(m / y ** 2))); y0 = 1e-3 * R; r = solve_ivp(ins, (y0, R), [y0, y0 ** 2 * Jpp(float(law(m / y0 ** 2)))], rtol=1e-9, atol=1e-30); w, dw = r.y[0, -1], r.y[1, -1] / (R * R * Jpp(uR))
    psi = -dw / (1 + uR) ** 2
    def rhs(y, s):
        U, SS = G(y); U = max(U, 0.0) if y > np.exp(np.interp(np.log(q), np.log(Q[ok]), np.log(xc[ok]))) else q / y ** 2 / (1 - q / y ** 2); Fu, FS, B, ess = coef(U, SS, th); p = s[1] / y ** 2; d = (FS * s[0] - p) / Fu; return [d, -2 * B * s[0] - y * y * (-FS * d + ess * s[0])]
    o = solve_ivp(rhs, (R, 9.0), [w, R * R * psi], rtol=1e-8, atol=1e-30, max_step=0.05, dense_output=True); e = [o.sol(y)[0] / (3 * i1(y)) for y in (5.0, 7.0, 9.0)]; return w / R / e[-1], 1 / e[-1], e[0] / e[-1], w / R / dw
KMIN = 0.558
if __name__ == "__main__" and len(sys.argv) > 1:                                                          # factor against own mass for every row: python3 -B clf3_push.py <theta>
    t = float(sys.argv[1]); fam = family(t); lg = np.arange(7.0, 12.51, 0.25); out = {}
    for h, mus in (("H1", (6.3, 10, 16, 25, 40) if t < 0.9 else ()), ("H2", (4, 6.3, 10, 16) if t > 0.6 else ())):
        for mu in mus:
            T = np.ones((2, len(lg)))
            for i, a0 in enumerate(A0.values()):
                for j, l in enumerate(lg):
                    k = mu / 1e3; m = KM * 10 ** l / a0 * k * k; R = halo(m, t, fam)[0]
                    if R > 5e-3: T[i, j] = push(m, t, fam, None if h == "H1" else KMIN * 52.7 * 10 ** ((l - 10) / 3) * k)[0]
                    else: T[i, j] = T[i, j - 1]                                                          # hardly any halo left: keep the last value
            out[f"{h}_{t:g}_{mu:g}"] = T; P(f"{h}_{t:g}_{mu:g}: push at the edge over the push without the galaxy, M_b 1e8, 1e9, 1e10, 1e11, 1e12: canonical {np.round(T[0][[4,8,12,16,20]],2).tolist()} alt {np.round(T[1][[4,8,12,16,20]],2).tolist()}")
    np.savez(f"{os.environ['CLF3_SCRATCH']}/own_{t:g}.npz", lg=lg, **out); open(HERE + f"/clf3_push_{t:g}.out", "w").write("\n".join(L) + "\n"); sys.exit(0)
fam = {t: family(t) for t in (0.5, 0.8, 0.95)}
for t in (0.5, 0.8, 0.95):
    for f, a0 in A0.items():
        for mu in (6.3, 10, 16):
            r = [push(KM * M / a0 * (mu / 1e3) ** 2, t, fam[t]) for M in (1e9, 1e10, 1e11)]; P(f"theta {t:g} {f:9s} mu {mu:4g}: push at the edge over the push with the galaxy absent, M_b 1e9, 1e10, 1e11: " + ", ".join(f"{q[0]:.2f}" for q in r) + "; at the centre " + ", ".join(f"{q[1]:.2f}" for q in r) + f"  (read at x = 5 instead of 9: ratio {r[1][2]:.3f})")
open(HERE + "/clf3_push.out", "w").write("\n".join(L) + "\n")
