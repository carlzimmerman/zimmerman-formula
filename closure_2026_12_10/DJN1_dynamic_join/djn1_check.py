"""DJN1 cross-check (sympy): the four Euler-Lagrange equations of the record's 1+1 weak-field Lagrangian of action (A),
JSS1 MEMBERS.md line 27, derived symbolically and compared with the forms proved in DJN1.lean; then the static planar
reduction compared with BHS1 A1's clock equation (bhs1_a1_weak.out: w Ecal = C, Ecal = -(r^2 P)' + mu_K^2 r^2 E / K).

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Run: python3 djn1_check.py > djn1_check.out
"""
import sympy as sp
from sympy.calculus.euler import euler_equations

t, x = sp.symbols('t x', real=True)
K, mu, G, c = sp.symbols('K mu G c', positive=True)
th = sp.Function('theta')(t, x)
rho = sp.Function('rho')(t, x)
P = sp.Function('P')(t, x)
Phi = sp.Function('Phi')(t, x)
rhob = sp.Function('rho_b')(t, x)
W = sp.Function('W')

S = sp.diff(th, t) + sp.diff(th, x)**2 / 2 + Phi
L2 = (-rho * S - K * rho**2 / (2 * mu**2) + P * sp.diff(S, x) - W(P)
      - sp.diff(Phi, x)**2 / (8 * sp.pi * G) - rhob * Phi)          # second-order form (record)
L1 = (-(rho + sp.diff(P, x)) * S - K * rho**2 / (2 * mu**2) - W(P)
      - sp.diff(Phi, x)**2 / (8 * sp.pi * G) - rhob * Phi)          # first-order form (d_x moved onto P)


def els(L):
    eqs = euler_equations(L, [rho, P, Phi, th], [t, x])
    return [sp.expand(e.lhs) for e in eqs]


N = rho + sp.diff(P, x)
v = sp.diff(th, x)
Wp = sp.diff(W(P), P)
claimed = [
    -S - K * rho / mu**2,                                            # EL_rho
    sp.diff(S, x) - Wp,                                              # EL_P
    sp.diff(Phi, x, 2) / (4 * sp.pi * G) - (rhob + N),               # EL_Phi
    sp.diff(N, t) + sp.diff(N * v, x),                               # EL_theta (continuity)
]
names = ['EL_rho', 'EL_P', 'EL_Phi', 'EL_theta']

print('# DJN1 sympy cross-check. sympy', sp.__version__)
print("# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
print('# convention: sympy euler_equations lhs = dL/df - D_i dL/df_i + D_ij dL/df_ij (same as DJN1.lean ELth / ELP / ELPhi)')
E2, E1 = els(L2), els(L1)
for n, a, b, cl in zip(names, E2, E1, claimed):
    print(f'{n} (second-order form) = {a}')
    print(f'  minus the DJN1 form: {sp.simplify(a - sp.expand(cl))}')
    print(f'  first-order form minus second-order form: {sp.simplify(b - a)}')

# total derivative: L2 - L1 = d_x(P S)
print('L2 - L1 - d_x(P S) =', sp.simplify(sp.expand(L2 - L1 - sp.diff(P * S, x))))

# kinematic identity D2
print('D2: v_t + v v_x + Phi_x - S_x =', sp.simplify(sp.diff(v, t) + v * sp.diff(v, x) + sp.diff(Phi, x) - sp.diff(S, x)))

# lock D3: on shell of EL_rho, rho = -(mu^2/K) S, so rho_x + (mu^2/K)(v_t + v v_x + Phi_x) = 0
rho_shell = -(mu**2 / K) * S
print('D3: d_x(rho_shell) + (mu^2/K)(v_t + v v_x + Phi_x) =',
      sp.simplify(sp.diff(rho_shell, x) + (mu**2 / K) * (sp.diff(v, t) + v * sp.diff(v, x) + sp.diff(Phi, x))))

# static planar reduction vs BHS1 A1: theta = -c t + psi(x), fields of x only
psi = sp.Function('psi')(x)
ph = sp.Function('phi')(x)
Pp = sp.Function('p')(x)
rs = sp.Function('r_s')(x)
sub = {th: -c * t + psi, Phi: ph, P: Pp, rho: rs}
Sst = sp.simplify(S.subs(sub).doit())
E = ph + sp.diff(psi, x)**2 / 2                      # BHS1's Bernoulli function E = Phi + w^2/2 (w <-> psi')
print('static: S =', Sst, ' ; S - (E - c) =', sp.simplify(Sst - (E - c)))
Nst = -(mu**2 / K) * Sst + sp.diff(Pp, x)            # N with rho eliminated by EL_rho
Ecal = -sp.diff(Pp, x) + mu**2 * E / K               # BHS1's Ecal with r^2 -> 1 (planar)
print('static: N + Ecal_planar =', sp.simplify(Nst + Ecal), '  (zero at the clock-rate normalisation c = 0)')
thst = sp.simplify(claimed[3].subs(sub).doit())
print('static EL_theta =', thst, '  -> N psi\' = const, i.e. psi\' Ecal = -const: BHS1 w Ecal = C with Ecal = -N (c = 0)')
print('done')
