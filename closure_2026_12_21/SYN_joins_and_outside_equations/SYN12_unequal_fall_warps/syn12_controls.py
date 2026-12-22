"""SYN12 known answers of the grid solve. python3 -B syn12_controls.py -> syn12_controls.out"""
from syn12_lib import *
from scipy.integrate import solve_ivp
import time
O = open(os.path.join(HERE, "syn12_controls.out"), "w"); BAD = []
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m): P("PASS" if ok else "FAIL", m); BAD.append(0 if ok else 1)
P("SYN12 controls of the neighbour field; information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); a0 = A0["canonical"]; t0 = time.time()
g = Grid(192, 60.0); M1, M2 = 3e10, 1e11
f, _, _ = g.solve(g.deposit(np.array([[0.13, -0.07, 0.21]]), np.array([M1])), a0, 0.0, np.array([[0.13, -0.07, 0.21]])); ref = math.sqrt(GM * M2 * a0) / 3
ck(np.abs(f).max() < 0.01 * ref, f"lone blob: self force {np.abs(f).max():.1e} m/s^2 (compare {ref:.1e} from 1e11 Msun at 3 Mpc)")
for r in (1.5, 3.0):
    X = np.array([[-r / 2, 0.1, 0.05], [r / 2, 0.1, 0.05]]); M = np.array([M1, M2]); f, _, _ = g.solve(g.deposit(X, M), a0, 0.0, X)
    # closed form in the deep regime, plus -Newton (the extra pull is total minus Newton)
    tot = 2 / 3 * math.sqrt(GM * a0) / r * (M.sum() ** 1.5 - M1 ** 1.5 - M2 ** 1.5); ex = tot / M1 - GM * M2 / r ** 2; per = 1.0
    ck(abs(f[0, 0] / ex - 1) < 0.12, f"two blobs {r} Mpc apart: extra pull {f[0,0]:.3e}, closed deep form less Newton {ex:.3e}, ratio {f[0,0]/ex:.3f}")
    ck(abs((f[0, 0] * M1 + f[1, 0] * M2) / (f[0, 0] * M1)) < 0.05, f"   action and reaction: {abs((f[0,0]*M1+f[1,0]*M2)/(f[0,0]*M1)):.1e}")
X = np.array([[-1.5, 0, 0], [1.5, 0, 0]]); M = np.array([1e6, M2]); f, _, _ = g.solve(g.deposit(X, M), a0, 0.0, X); y = GM * M2 / 9; ex = W(y / a0) * y; ck(abs(f[0, 0] / ex - 1) < 0.05, f"tiny mass 3 Mpc from 1e11: {f[0,0]:.3e}, point closed form {ex:.3e}, ratio {f[0,0]/ex:.3f}")
# finite reach against a 1D shooting solution (nwt26.py's equations)
def prof(Mb, c, R):
    from scipy.optimize import brentq
    def rhs(t, y): r = math.exp(t); gg = GM * y[0] / r ** 2; return [r ** 3 * c * y[1] / GM, r * W(gg / a0) * gg if gg > 1e-24 else 0.0]
    e1 = lambda t, y: y[0] - 1e-6 * Mb; e1.terminal = True; e2 = lambda t, y: y[1]; e2.terminal = True; lo, hi = -1e-8, 0.0
    sh = lambda q: solve_ivp(rhs, (math.log(1e-3), math.log(30)), [Mb, q], events=[e1, e2], rtol=1e-8, atol=[1e-9 * Mb, 1e-19], dense_output=True)
    for _ in range(50):
        q = 0.5 * (lo + hi); s = sh(q)
        if len(s.t_events[1]) or (s.status == 0 and s.y[1, -1] > -1e-16): hi = q
        else: lo = q
    s = sh(lo); m = s.sol(math.log(R))[0]; gg = GM * m / R ** 2; return W(gg / a0) * gg
c = cterm("canonical", 10)
for r in (1.5, 3.0):
    X = np.array([[-r / 2, 0, 0], [r / 2, 0, 0]]); f, it, e = g.solve(g.deposit(X, M), a0, c, X); ex = prof(M2, c, r)
    ck(abs(f[0, 0] / ex - 1) < 0.10, f"reach on (n = 10), tiny mass {r} Mpc from 1e11: {f[0,0]:.3e}, 1D profile {ex:.3e}, ratio {f[0,0]/ex:.3f} ({it} rounds, {e:.0e}); no reach limit {W(GM*M2/r**2/a0)*GM*M2/r**2:.3e}")
P(f"{'ALL PASS' if not sum(BAD) else 'SOME FAIL'}"); print(f"{time.time()-t0:.0f} s"); sys.exit(1 if sum(BAD) else 0)
