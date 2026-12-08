"""TWA1 d2: control K1 (every candidate's key vanishes on flat FRW; the frozen step is flat there) and the MUTATE key.

Flat FRW, x0 = t, ds^2 = -c^2 dt^2 + a(t)^2 dx^2, khronon = cosmic time (n = d_t / c, the comoving clock).
`--mutate` grades C3 with the Kretschmann key in place of its own: K1 must FAIL (exit 1).
Writes twa1_d2_frw.out / .json (or _MUTATE). Adopts nothing. kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twa1_geom as TG

MUT = '--mutate' in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
tag = '_MUTATE' if MUT else ''
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

t, x, y, z = sp.symbols('t x y z', real=True)
c = sp.symbols('c', positive=True)
a = sp.Function('a', positive=True)(t)
X = [t, x, y, z]
g = sp.diag(-c**2, a**2, a**2, a**2)
R = TG.riemann_down(g, X)
C = TG.weyl_down(R, g)
C2 = sp.simplify(TG.full_contract(C, g))
Kret = sp.simplify(TG.full_contract(R, g))
res = {}
P("FRW: C_abcd C^abcd =", C2)
allC0 = all(sp.simplify(C[i][j][k][l]) == 0 for i in range(4) for j in range(4) for k in range(4) for l in range(4))
P("FRW: every Weyl component zero:", allC0)
# C2: E_mn = C_manb n^a n^b with n^a = (1/c, 0, 0, 0)
E = sp.Matrix(3, 3, lambda i, j: sp.simplify(C[i + 1][0][j + 1][0] / c**2))
P("FRW: E_ij =", list(E))
# C3: A_m = n^n nabla_n n_m, n_m = (-c, 0, 0, 0); Gamma^k_00 = 0 on FRW -> A = 0, so D A = 0
Gam = TG.christoffel(g, X)
n_dn = [-c, 0, 0, 0]; n_up = [1 / c, 0, 0, 0]
Am = [sp.simplify(sum(n_up[nn] * (sp.diff(n_dn[m], X[nn]) - sum(Gam[k][nn][m] * n_dn[k] for k in range(4)))
                      for nn in range(4))) for m in range(4)]
P("FRW: A_m =", Am)
# C5: chi = chi(t); D_m chi = h_m^n d_n chi with h_m^n = delta_m^n + n_m n^n
chi = sp.Function('chi')(t)
Dchi = [sp.simplify(sum((sp.KroneckerDelta(m, nn) + n_dn[m] * n_up[nn]) * sp.diff(chi, X[nn]) for nn in range(4)))
        for m in range(4)]
P("FRW: D_m chi =", Dchi)
# C4: by isotropy every spatial trace-free tensor of a homogeneous isotropic background vanishes; check the TF
# spatial Hessian of a homogeneous Phi*(t) on the slice:
Phis = sp.Function('Phistar')(t)
Hs = sp.Matrix(3, 3, lambda i, j: sp.diff(Phis, X[i + 1], X[j + 1]))
P("FRW: spatial Hessian of a homogeneous Phi* =", list(Hs))
keys = {
    'C1': sp.simplify(c**2 * sp.sqrt(C2 / 12)),
    'C2': sp.sqrt(sp.Rational(2, 3) * sum(E[i, j]**2 for i in range(3) for j in range(3))) * c**2,
    'C3': sp.Integer(0) if all(v == 0 for v in Am) else sp.Symbol('nonzero'),
    'C4': sp.sqrt(sp.Rational(2, 3) * sum(Hs[i, j]**2 for i in range(3) for j in range(3))),
    'C5': sp.Integer(0) if all(v == 0 for v in Dchi) else sp.Symbol('nonzero'),
}
KR = sp.simplify(c**2 * sp.sqrt(Kret / 12))
P("FRW: Kretschmann R_abcd R^abcd =", Kret, "; MUTATE key K_R =", KR)
if MUT:
    keys['C3'] = KR
for k, v in keys.items():
    P(f"K1 {k}: key on FRW = {sp.simplify(v)}")
# the step: S = 1 identically on K <= T*; at K = 0 the argument u = -1/eps < 0, so S, S', S'' = 1, 0, 0 there;
# and s is C^infinity at u = 0: every one-sided derivative from the open side tends to 0
u = TG.u
so = TG.s_open(u)
lims = [sp.limit(sp.diff(so, u, kk), u, 0, '+') for kk in (1, 2, 3)]
lim1 = [sp.limit(sp.diff(so, u, kk), u, 1, '-') for kk in (1, 2, 3)]
P("step: lim_{u->0+} s', s'', s''' =", lims, "; lim_{u->1-} =", lim1)
step_flat = all(v == 0 for v in lims + lim1)
k1 = {k: bool(sp.simplify(v) == 0) for k, v in keys.items()}
res['K1_per_candidate'] = k1
res['step_flat'] = step_flat
res['K1'] = all(k1.values()) and step_flat
P("K1 word:", "PASSES" if res['K1'] else "FAILS", "(MUTATE run)" if MUT else "")
json.dump(res, open(os.path.join(HERE, f'twa1_d2_frw{tag}.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, f'twa1_d2_frw{tag}.out'), 'w').write("\n".join(out) + "\n")
sys.exit(1 if (MUT and not res['K1']) else (0 if res['K1'] else 1))
