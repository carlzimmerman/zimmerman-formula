"""GMA1 d1: the symbolic steps behind the radial problem (sympy). Adopts nothing. kappa = 1/2 and 5.41 FITTED.

1. Elimination of the constraints dPhi, dchi from the NR quadratic Lagrangian, frozen-Fourier form (one k):
     L = -k^2 Phi^2 + k^2 (Phi - a - chi)^2 + w k^2 chi^2 + mu^2 (Phi - a)^2,  a = xi-dot.
   (a) mu = 0, with gravity's mixing: the kinetic coefficient of a^2 (expected k^2 w, i.e. H itself);
   (b) general mu (information I2);
   (c) decoupling limit (Phi held at 0): TWA1's alpha_eff = 2 w/(1+w) (x k^2/2) plus mu^2.
2. The same elimination as an operator identity, checked on random symmetric matrices (L > 0, H any):
   with mixing, stationary value of -<p+a, L (p+a)> + <p-chi, L (p-chi)> + <chi, H chi> over (p, chi) equals <a, H a>.
3. The S' double divergence for M = m(r) (delta - 3 rhat rhat) (Cartesian sympy): d_i d_j M_ij in terms of m.
4. W_Q closed form: W/a0^2 = -y^2/2 + (y+2) sqrt(y^2+4y)/2 - 2 ln((y+2+sqrt(y^2+4y))/2); dW/dg = 2 g (nu - 1).
5. C5's principal symbol on chi in the outer half shell (s'' < 0, s' < 0): sign over directions.
Writes gma1_d1_derive.out / .json.
"""
import os, sys, json, math
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
res = {}

# 1. frozen-Fourier elimination
k, w, mu, a, Ph, ch = sp.symbols('k w mu a Phi chi', real=True)
L = -k**2 * Ph**2 + k**2 * (Ph - a - ch)**2 + w * k**2 * ch**2 + mu**2 * (Ph - a)**2
sol = sp.solve([sp.diff(L, Ph), sp.diff(L, ch)], [Ph, ch], dict=True)[0]
Lmix = sp.factor(sp.simplify(L.subs(sol)))
c_mix = sp.factor(sp.simplify(Lmix / a**2))
c_mix0 = sp.simplify(c_mix.subs(mu, 0))
P("1a. with gravity's mixing, mu = 0: kinetic coefficient of a^2 =", c_mix0)
P("1b. general mu:", c_mix)
P("    high k (k >> mu):", sp.simplify(sp.limit(c_mix / k**2, k, sp.oo)), "x k^2")
Ld = L.subs(Ph, 0)
sold = sp.solve(sp.diff(Ld, ch), ch)[0]
c_dec = sp.factor(sp.simplify(Ld.subs(ch, sold) / a**2))
P("1c. decoupling limit (Phi = 0):", c_dec, "  [= k^2 alpha_eff/2 + mu^2 with alpha_eff = 2w/(1+w)]")
res['mix_mu0'] = str(c_mix0); res['mix_mu'] = str(c_mix); res['decoupling'] = str(c_dec)
res['mix_mu0_is_k2w'] = bool(sp.simplify(c_mix0 - k**2 * w) == 0)
res['decoupling_check'] = bool(sp.simplify(c_dec - (k**2 * w / (1 + w) + mu**2)) == 0)

# 2. operator identity on random matrices
rng = np.random.default_rng(1)
ok = []
for n in (5, 9, 14):
    B = rng.normal(size=(n, n)); Lm = B @ B.T + n * np.eye(n)
    Hm = rng.normal(size=(n, n)); Hm = Hm + Hm.T          # indefinite
    av = rng.normal(size=n)
    # unknowns z = (p, chi); quadratic form z^T Q z + 2 z^T b + c from the Lagrangian
    # -(p+a)L(p+a) + (p-chi)L(p-chi) + chi H chi
    Z = np.zeros((n, n))
    Q = np.block([[-Lm + Lm, -Lm], [-Lm, Lm + Hm]])
    bvec = np.concatenate([-Lm @ av, Z @ av])
    c0 = -av @ Lm @ av
    z = np.linalg.solve(Q, -bvec)
    val = z @ Q @ z + 2 * z @ bvec + c0
    ok.append(abs(val - av @ Hm @ av) / abs(av @ Hm @ av))
P("2. operator identity, stationary value vs <a, H a> (rel. err., n = 5, 9, 14):", [f"{x:.1e}" for x in ok])
res['operator_identity_relerr'] = max(ok)

# 3. double divergence of m(r)(delta - 3 rhat rhat)
x, y, z = sp.symbols('x y z', real=True)
r = sp.sqrt(x**2 + y**2 + z**2)
m = sp.Function('m')
X = [x, y, z]
M = [[m(r) * ((1 if i == j else 0) - 3 * X[i] * X[j] / r**2) for j in range(3)] for i in range(3)]
dd = sum(sp.diff(M[i][j], X[i], X[j]) for i in range(3) for j in range(3))
rr = sp.symbols('rr', positive=True)
dd_r = sp.simplify(dd.subs({x: 0, y: 0, z: rr}))
mm = sp.Function('m')(rr)
cand = -2 * sp.diff(mm, rr, 2) - 10 * sp.diff(mm, rr) / rr - 6 * mm / rr**2
dd_r2 = sp.simplify(dd_r.doit())
P("3. d_i d_j [m (delta - 3 rr)] at (0,0,r) =", dd_r2)
same3 = sp.simplify(dd_r2 - cand.subs(rr, rr)) == 0
P("   equals -2 m'' - 10 m'/r - 6 m/r^2:", same3)
res['ddM_formula_ok'] = bool(same3)

# 4. W_Q closed form
yy = sp.symbols('y', positive=True)
nu = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / yy)
Wc = -yy**2 / 2 + (yy + 2) * sp.sqrt(yy**2 + 4 * yy) / 2 - 2 * sp.log((yy + 2 + sp.sqrt(yy**2 + 4 * yy)) / 2)
dW = sp.simplify(sp.diff(Wc, yy) - 2 * yy * (nu - 1))
P("4. d(W/a0^2)/dy - 2 y (nu - 1) =", dW, "; W(0+) =", sp.limit(Wc, yy, 0, '+'))
from scipy.integrate import quad
for yv in (0.378, 0.273):
    num = quad(lambda t: 2 * t * (0.5 + math.sqrt(0.25 + 1 / t) - 1), 0, yv)[0]
    P(f"   y = {yv}: closed {float(Wc.subs(yy, yv)):.6f}, quadrature {num:.6f}")
res['W_closed_ok'] = bool(sp.simplify(dW) == 0)

# 5. principal symbol sign in the outer half shell
th = np.linspace(0, math.pi / 2, 721)
Kxi = np.sin(th)**2 - 2 / 3; Hxi = (4 / 3 - np.sin(th)**2) * np.sin(th)**2
u = sp.symbols('u', real=True)
s = sp.exp(-1 / (1 - u)) / (sp.exp(-1 / (1 - u)) + sp.exp(-1 / u))
s1 = sp.lambdify(u, sp.diff(s, u)); s2 = sp.lambdify(u, sp.diff(s, u, 2))
neg_all = {}
for eps in (0.1, 0.3, 1.0, 3.0):
    flag = True
    for q in np.linspace(0.02, 0.48, 47):
        sig = s2(q) * Kxi**2 / eps**2 + s1(q) * Hxi / (eps * (1 + eps * q))
        flag = flag and bool(np.max(sig) < 0)
    neg_all[str(eps)] = flag
    P(f"5. eps {eps}: symbol < 0 in every direction on u in [0.02, 0.48]: {flag}")
res['outer_half_symbol_negative'] = neg_all

json.dump(res, open(os.path.join(HERE, 'gma1_d1_derive.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'gma1_d1_derive.out'), 'w').write("\n".join(out) + "\n")
