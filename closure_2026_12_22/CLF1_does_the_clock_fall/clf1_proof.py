"""CLF1 part A: what an outside pull does to a galaxy in form B's weak-field system when the clock around it falls, stands, or resists a share s. python3 -B clf1_proof.py [MUTATE] -> clf1_proof.out / _MUTATE.out
MUTATE: the frame is changed but the clock is not (sigma left as it was): the proof must fail. Information only."""
import sys, os, sympy as sp
MUT = "MUTATE" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); O = open(f"{HERE}/clf1_proof{'_MUTATE' if MUT else ''}.out", "w"); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
t, x, y, z, muK, c = sp.symbols("t x y z mu_K c", real=True); X = (x, y, z)
phi, sg = (sp.Function(n)(t, *X) for n in ("phi", "sigma")); b = [sp.Function(f"b{i}")(t) for i in "xyz"]; f, h = sp.Function("f")(t), sp.Function("h")(t)
D = lambda F, v, n=1: sp.diff(F, v, n); grad = lambda F: [D(F, v) for v in X]; dot = lambda a, B: sum(p * q for p, q in zip(a, B)); XI = lambda p, s: p - D(s, t) + dot(grad(s), grad(s)) / 2
shift = {v: v + w for v, w in zip(X, b)}
def sh(F): return F.subs(shift, simultaneous=True)
P("1. THE FRAME. x = x' + b(t), any b(t). In the new frame bodies feel -grad phi - b'', so phi' = phi + b''.x' + f(t); the clock's flow is v = -grad sigma and v' = v - b', so sigma' = sigma + b'.x' + h(t).")
# work with explicit but generic test functions as well as the abstract identity: abstract functions of shifted arguments are handled by the chain rule through a polynomial-exponential family
A = sp.symbols("a0:12", real=True); ph = A[0] * sp.exp(-A[1] * t) * sp.sin(A[2] * x + A[3] * y) * sp.cosh(A[4] * z) + A[5] * x * y * z * t; s0 = A[6] * sp.cos(A[7] * x - A[8] * t) * sp.exp(A[9] * y) + A[10] * z ** 2 * t + A[11] * x * z
bt = [sp.Function(f"b{i}")(t) for i in "xyz"]; phn = sh(ph) + dot([D(q, t, 2) for q in bt], X) + f; sgn = sh(s0) + (0 if MUT else dot([D(q, t) for q in bt], X) + h)
dX = sp.simplify(sp.expand(XI(phn, sgn) - sh(XI(ph, s0)))); left = sp.simplify(dX - (f - D(h, t) + sum(D(q, t) ** 2 for q in bt) / 2))
ck(left == 0, f"Xi' - Xi = f - h' + |b'|^2/2, a function of time only, for any b(t): remainder {left if left == 0 else 'NOT ZERO'}; with h' = f + |b'|^2/2 it is 0")
ck(all(sp.simplify(D(dX, v)) == 0 for v in X), "so grad Xi is the same in both frames: the outside pull has left no trace in it")
ck(sp.simplify(sum(D(phn, v, 2) for v in X) - sh(sum(D(ph, v, 2) for v in X))) == 0, "lap phi' = lap phi: the same masses make the field")
v0 = [-q for q in grad(s0)]; vn = [-q for q in grad(sgn)]; ac = lambda v: [D(v[i], t) + dot(v, grad(v[i])) for i in range(3)]; r = [sp.simplify(sp.expand(ac(v0)[i] + D(ph, X[i]) - D(XI(ph, s0), X[i]))) for i in range(3)]; ck(all(q == 0 for q in r), "v = -grad sigma obeys D v/Dt = -grad phi + grad Xi identically (the clock's flow falls freely exactly where grad Xi = 0)")
r = [sp.simplify(sp.expand(ac(vn)[i] - sh(ac(v0)[i]) + D(bt[i], t, 2))) for i in range(3)]; ck(all(q == 0 for q in r), "in the new frame the clock's flow has the old acceleration less b'', like every star")
P("   The charge 4 pi G rho_tau = -div(J_Y grad Xi) - mu_K^2 Xi reads Xi alone, so it is unchanged for every J and every mu_K. Part D's family adds chi with lap chi = 4 pi G div P and P a function of grad Xi - lam grad chi: unchanged with chi' = chi.\n   Hence: a solution for a lone galaxy, seen from the falling frame, is a solution for the same galaxy falling in the uniform pull b''(t), stars, charge and clock together. Exact, for any b(t).")
P("2. THE ACTION. ln N of the clock tau = t + sigma in g = -(1 + 2 phi/c^2) c^2 dt^2 + (1 - 2 phi/c^2) dx^2:")
e = sp.symbols("e", positive=True); p_, st, g2 = sp.symbols("phi_ sigma_t G2", real=True)          # orders: phi/c^2 = e^2 phi_, sigma_t/c^2 = e^2, |grad sigma|^2/c^2 = e^2
gtt, gxx = -(1 + 2 * e ** 2 * p_), (1 - 2 * e ** 2 * p_); Xk = -(1 / gtt) * (1 + e ** 2 * st) ** 2 - (1 / gxx) * e ** 2 * g2; lnN = sp.series(-sp.log(Xk) / 2, e, 0, 4).removeO(); ck(sp.simplify(lnN / e ** 2 - (p_ - st + g2 / 2)) == 0, "ln N = (phi - sigma_t + |grad sigma|^2/2)/c^2 = Xi/c^2, so A_m = D_m ln N is grad Xi: the clock's own proper acceleration, what an accelerometer carried along would read")
T, R_, k = sp.symbols("T R k", positive=True); mt = sp.symbols("xi", positive=True)
g = sp.diag(-(1 + k * R_) ** 2, 1); co = (T, R_); gi = g.inv(); Gam = lambda a, m, n: sum(gi[a, s] * (D(g[s, m], co[n]) + D(g[s, n], co[m]) - D(g[m, n], co[s])) for s in range(2)) / 2
def acc(tau):
    d = [D(tau, q) for q in co]; N = 1 / sp.sqrt(-sum(gi[a, B] * d[a] * d[B] for a in range(2) for B in range(2))); n = [-N * q for q in d]; nu = [sum(gi[a, B] * n[B] for B in range(2)) for a in range(2)]; A_ = [sum(nu[a] * (D(n[m], co[a]) - sum(Gam(s, m, a) * n[s] for s in range(2))) for a in range(2)) for m in range(2)]; return sp.simplify(sum(gi[a, B] * A_[a] * A_[B] for a in range(2) for B in range(2)))
stand, fall = acc(T), acc((1 + k * R_) * sp.sinh(k * T) / k); ck(sp.simplify(stand - (k / (1 + k * R_)) ** 2) == 0 and fall == 0, f"exact example, a uniform pull k (flat space seen from a rocket): clock standing in it |A|^2 = {stand}; clock falling freely |A|^2 = {fall}")
P("   The action has no fixed background: metric, clock, P, lambda and matter all move with the change of frame. A uniform pull enters it only through A_m of the clock outside.")
P("3. A CLOCK THAT RESISTS A SHARE s: far from the galaxy its flow accelerates at (1 - s) g.")
s, G = sp.symbols("s g", real=True); xi_ext = (1 - s) * G - G; ck(sp.simplify(xi_ext + s * G) == 0, "grad Xi_ext = D v/Dt + grad phi_ext = (1 - s) g - g = -s g: the galaxy sits in a standing pull s g. In the frame falling at (1 - s) g this is SYN15's static problem with s g for g. The bend is linear in it, so SYN15's fitted A is s")
P("4. WHAT IS LEFT WHEN THE CLOCK FALLS: the tide. Flat curves, both speeds V: own pull at the halo's edge V^2/R_3; the neighbour's pull changes across R_3 by V^2 R_3/d^2.")
for kk in (1, 1.5, 2, 3, 5, 10): P(f"   neighbour at {kk:4} R_3: tide over own pull at the edge {1/kk**2:.3f}, at 5 disc lengths (0.25 R_3) {0.0625/kk**2:.4f}; unevenness of the pull over the disc, (0.25/k)^2 = {(0.25/kk)**2:.4f}, against about 0.3 in SYN15's standing case")
P("   It dies as 1/d^2 beyond the edge. It cannot bend a disc as SYN15's forecast does: that one comes from the law's own unevenness, 0.3 at any distance.")
P(f"{'MUTATE: ' if MUT else ''}{'ALL PASS' if not BAD else str(BAD) + ' FAIL'}"); sys.exit(BAD > 0)
