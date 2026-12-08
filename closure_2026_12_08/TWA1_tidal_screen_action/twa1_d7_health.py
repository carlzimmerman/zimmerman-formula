"""TWA1 d7: G8 for the candidates whose key is built from second derivatives inside the action.

1. The S'' lemma on the frozen step (sign pattern of s'').
2. G8d: the principal symbol of the static fourth-order operator, for the trace-free-norm key about a point-mass tide.
   - C1-C3 (key on the field that is varied): sigma(xi, u) = s''(u) K_xi^2 / eps^2 + s'(u) H(xi) / (eps (1 + eps u)),
     overall factor J~/2 > 0. NOT ELLIPTIC iff sigma takes both signs over directions at some u (it then vanishes on a
     cone of directions).
   - C4/C5: the Douglis-Nirenberg principal matrix [[0, -k^2], [-k^2, sigma k^4]]; its determinant -k^4 != 0 for every
     sigma.
3. G8c for C3: CAN1's certified dispersion relation (can1_info_4b.out, line 1, copied verbatim; sha printed), with
   alpha -> alpha_eff. The large-k limit does not depend on alpha's sign; the 1/S0 factor diverges as S0 -> 0.
4. The S'' length sqrt|alpha_eff| against the shell's width, both footings (why local dynamics cannot see the sign).
5. The regulator escape (information): a constant Horava alpha_H dominating the S'' term, against RGR1's ISL bound.
Writes twa1_d7_health.out / .json. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json, math, hashlib
import numpy as np
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twa1_geom as TG

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
res = {}

# 1. the lemma on the frozen step
u = TG.u
so = TG.s_open(u)
s1 = sp.diff(so, u); s2 = sp.diff(so, u, 2)
sym = sp.simplify(so.subs(u, 1 - u) + so - 1)
v_half = sp.simplify(s2.subs(u, sp.Rational(1, 2)))
v_q = float(s2.subs(u, sp.Rational(1, 4))); v_3q = float(s2.subs(u, sp.Rational(3, 4)))
P("1. s(1-u) + s(u) - 1 =", sym, "; s''(1/2) =", v_half, "; s''(1/4) =", f"{v_q:.4f}", "; s''(3/4) =", f"{v_3q:.4f}")
grid = np.linspace(0.01, 0.99, 99)
s1n = np.array([float(s1.subs(u, q)) for q in grid]); s2n = np.array([float(s2.subs(u, q)) for q in grid])
tol = 1e-12   # roundoff near the flat ends, where s'' is exp(-1/u)-small
P("   s' <= 0 on (0,1):", bool(np.all(s1n <= tol)), "; s'' <= 0 on (0,1/2), >= 0 on (1/2,1) (tolerance 1e-12):",
  bool(np.all(s2n[grid < 0.5] < tol) and np.all(s2n[grid > 0.5] > -tol)))
res['lemma'] = dict(s2_quarter=v_q, s2_threequarter=v_3q, s2_half=str(v_half), sign_change=bool(v_q < 0 < v_3q))
res['s1_max_abs'] = float(np.max(np.abs(s1n))); res['s2_max_abs'] = float(np.max(np.abs(s2n)))
# integer sign pattern for Lean: s'' at u = 1/4 and 3/4 in units of 1e-4
res['lean_s2'] = [int(round(v_q * 1e4)), int(round(v_3q * 1e4))]

# 2. principal symbol, trace-free-norm key at a point-mass tide X0 = kappa diag(1, 1, -2)
Xs = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'X{min(i,j)}{max(i,j)}'))
XTF = Xs - Xs.trace() * sp.eye(3) / 3
Kx = sp.sqrt(sp.Rational(2, 3) * sum(XTF[i, j]**2 for i in range(3) for j in range(3)))
syms = sorted(Xs.free_symbols, key=str)
x0v = {sp.Symbol('X00'): sp.Rational(1, 2), sp.Symbol('X11'): sp.Rational(1, 2), sp.Symbol('X22'): -1,
       sp.Symbol('X01'): 0, sp.Symbol('X02'): 0, sp.Symbol('X12'): 0}       # K(X0) = 1
P("2. K at X0 =", sp.simplify(Kx.subs(x0v)))
th = sp.symbols('theta', real=True)
xi = [sp.sin(th), 0, sp.cos(th)]
E = sp.Symbol('e')
Xline = {s: x0v[s] for s in syms}
for i in range(3):
    for j in range(i, 3):
        Xline[sp.Symbol(f'X{i}{j}')] = x0v[sp.Symbol(f'X{i}{j}')] + E * xi[i] * xi[j]
Kline = Kx.subs(Xline)
Kxi = sp.simplify(sp.diff(Kline, E).subs(E, 0))
Hxi = sp.simplify(sp.diff(Kline, E, 2).subs(E, 0))
P("   K_xi(theta) = dK/dX_ij xi_i xi_j =", Kxi, "; H(theta) = d2K[xi xi, xi xi] =", Hxi, "(theta = 0 is radial)")
res['Kxi'] = str(Kxi); res['Hxi'] = str(Hxi)
fK = sp.lambdify(th, Kxi, 'numpy'); fH = sp.lambdify(th, Hxi, 'numpy')
thg = np.linspace(0, math.pi / 2, 721)
mixed = {}
for eps in (1.0, 0.1, 0.01):
    us = np.linspace(0.001, 0.999, 999)
    mix_u = []
    for q, a1, a2 in zip(us, [TG.s_num(q + 1e-6) for q in us], [0] * len(us)):
        sp1 = (TG.s_num(q + 1e-6) - TG.s_num(q - 1e-6)) / 2e-6
        sp2 = (TG.s_num(q + 1e-4) - 2 * TG.s_num(q) + TG.s_num(q - 1e-4)) / 1e-8
        sig = sp2 * fK(thg)**2 / eps**2 + sp1 * fH(thg) / (eps * (1 + eps * q))
        if np.min(sig) < 0 < np.max(sig):
            mix_u.append(q)
    mixed[eps] = (min(mix_u), max(mix_u), len(mix_u)) if mix_u else None
    P(f"   eps {eps}: mixed-sign (non-elliptic) sub-shell u in "
      f"{'[%.3f, %.3f] (%d of 999 points)' % mixed[eps] if mixed[eps] else 'none'}")
res['G8d_C1C3_mixed'] = {str(k): v for k, v in mixed.items()}
res['G8d_C1C3'] = 'NOT ELLIPTIC' if all(mixed[e] for e in mixed) else 'ELLIPTIC'
kk, sg = sp.symbols('k sigma', real=True)
DN = sp.Matrix([[0, -kk**2], [-kk**2, sg * kk**4]])
P("   C4/C5 Douglis-Nirenberg principal matrix det =", sp.simplify(DN.det()), "(nonzero for every sigma, k != 0)")
res['G8d_C4C5'] = 'ELLIPTIC' if sp.simplify(DN.det() + kk**4) == 0 else 'NOT ELLIPTIC'
P("   G8d: C1-C3", res['G8d_C1C3'], "; C4/C5", res['G8d_C4C5'])

# 3. CAN1's dispersion relation, verbatim
f4b = os.path.join(ROOT, 'closure_2026_12_07/CAN1_candidate_covariant_action/can1_info_4b.out')
txt = open(f4b).read(); sha = hashlib.sha256(txt.encode()).hexdigest()
line1 = txt.splitlines()[0]
P("3. can1_info_4b.out sha256", sha)
P("   line 1:", line1[:120], "...")
expr_s = line1.split('omega^2 =', 1)[1].strip()
Kc, rho0, M_L, M_T, alpha, k, mu_K, S0, theta = sp.symbols('K rho0 M_L M_T alpha k mu_K S0 theta', real=True)
om2 = sp.sympify(expr_s, locals=dict(K=Kc, rho0=rho0, M_L=M_L, M_T=M_T, alpha=alpha, k=k, mu_K=mu_K, S0=S0, theta=theta))
lim_pos = sp.simplify(sp.limit(om2.subs(alpha, sp.Symbol('a', positive=True)), k, sp.oo))
lim_neg = sp.simplify(sp.limit(om2.subs(alpha, -sp.Symbol('a', positive=True)), k, sp.oo))
P("   k -> oo, alpha > 0:", lim_pos)
P("   k -> oo, alpha < 0:", lim_neg)
same = sp.simplify(lim_pos - lim_neg) == 0
P("   the large-k limit is the same for either sign of alpha:", same)
res['CAN1_large_k_sign_independent'] = bool(same)
S0lim = sp.limit(lim_pos.subs({theta: 0}), S0, 0, '+')
P("   at theta = 0, S0 -> 0+: omega^2 ->", S0lim, "(sign of rho0): the bounded rate sqrt(K|rho0|M/S0) has no bound over the shell")
res['CAN1_S0_divergent'] = bool(S0lim in (sp.oo, -sp.oo) or 'oo' in str(S0lim))

# 4. the S'' length against the shell
G, MS = 6.6743e-11, 1.98892e30
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
TIN = {'canonical': 3.65e-26, 'alt': 2.982e-26}
eps = 0.1
lens = {}
for f in A0:
    a0 = A0[f]; Ts = TIN[f]
    rs = (2 * G * MS / Ts) ** (1 / 3); yN = G * MS / (a0 * rs**2)
    nuN = 0.5 + math.sqrt(0.25 + 1 / yN); x = yN * nuN
    J = x - math.log(1 + x)
    alpha_eff = (4 / 9) * a0**2 * J * res['s2_max_abs'] / (eps**2 * Ts**2)
    width = rs * (1 - (1 / (1 + eps)) ** (1 / 3))
    lens[f] = dict(sqrt_alpha_eff_m=math.sqrt(alpha_eff), shell_width_m=width, ratio=math.sqrt(alpha_eff) / width)
    P(f"4. [{f}] sqrt|alpha_eff| (C3, radial, max |s''|) {math.sqrt(alpha_eff):.2e} m vs shell width {width:.2e} m: ratio {math.sqrt(alpha_eff)/width:.1e}")
    # 5. regulator escape: a constant alpha_H must exceed alpha_eff
    lens[f]['regulator_over_ISL'] = math.sqrt(alpha_eff) / 38.6e-6
    P(f"5. [{f}] a constant Horava regulator would need sqrt(alpha_H) >~ {math.sqrt(alpha_eff):.1e} m = {math.sqrt(alpha_eff)/38.6e-6:.1e} x RGR1's ISL bound 38.6 um")
res['lengths'] = lens
json.dump(res, open(os.path.join(HERE, 'twa1_d7_health.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'twa1_d7_health.out'), 'w').write("\n".join(out) + "\n")
