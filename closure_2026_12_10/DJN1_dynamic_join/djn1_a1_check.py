"""DJN1 addendum A1 cross-check (sympy): T1, T3, T4 of FROZEN_CRITERIA_A1.md from the record's 1+1 Lagrangian
(JSS1 MEMBERS.md line 27) with the stiffness written as m(theta) and the criteria's convention Phi_x^2/(2K).
Every residual must print 0.

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Run: python3 djn1_a1_check.py > djn1_a1_check.out
"""
import sympy as sp
from sympy.calculus.euler import euler_equations

t, x = sp.symbols('t x', real=True)
K, mu = sp.symbols('K mu', positive=True)
th = sp.Function('theta')(t, x)
rho = sp.Function('rho')(t, x)
P = sp.Function('P')(t, x)
Phi = sp.Function('Phi')(t, x)
rhob = sp.Function('rho_b')(t, x)
W = sp.Function('W')
m = sp.Function('m')

S = sp.diff(th, t) + sp.diff(th, x)**2 / 2 + Phi
v = sp.diff(th, x)
N = rho + sp.diff(P, x)
L = (-rho * S - K * rho**2 / (2 * m(th)) + P * sp.diff(S, x) - W(P)
     - sp.diff(Phi, x)**2 / (2 * K) - rhob * Phi)

eqs = euler_equations(L, [rho, P, Phi, th], [t, x])
ELrho, ELP, ELPhi, ELth = [e.lhs for e in eqs]
m1 = sp.diff(m(th), th)          # m'(theta) as sympy writes it
Wp = sp.diff(W(P), P)

print('# DJN1 A1 sympy cross-check. sympy', sp.__version__)
print("# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
print('T1 EL_rho + S + K rho/m(theta) =', sp.simplify(ELrho + S + K * rho / m(th)))
print('T1 EL_theta - [N_t + (N v)_x + K rho^2 m\'/(2 m^2)] =',
      sp.simplify(sp.expand(ELth - (sp.diff(N, t) + sp.diff(N * v, x) + K * rho**2 * m1 / (2 * m(th)**2)))))
rho_sh = -(m(th) / K) * S
print('T1 on shell: K rho^2 m\'/(2m^2) - m\' S^2/(2K) at rho = -(m/K) S =',
      sp.simplify((K * rho**2 * m1 / (2 * m(th)**2)).subs(rho, rho_sh) - m1 * S**2 / (2 * K)))
print('T2 d_x(-(m/K) S) - [-(m/K) S_x - (m\' v/K) S] =',
      sp.simplify(sp.diff(rho_sh, x) - (-(m(th) / K) * sp.diff(S, x) - m1 * v / K * S)))
print('EL_P - (S_x - W\'(P)) =', sp.simplify(ELP - (sp.diff(S, x) - Wp)))
print('EL_Phi - (Phi_xx/K - (rho_b + N)) =', sp.simplify(ELPhi - (sp.diff(Phi, x, 2) / K - (rhob + N))))

H = (N * v**2 / 2 + N * Phi + K * rho**2 / (2 * m(th)) + W(P) + sp.diff(Phi, x)**2 / (2 * K) + rhob * Phi)
F = -N * v * sp.diff(th, t) - S * sp.diff(P, t) - sp.diff(Phi, x) * sp.diff(Phi, t) / K
res3 = (sp.diff(H, t) + sp.diff(F, x) - Phi * sp.diff(rhob, t)
        + (ELth * sp.diff(th, t) + ELrho * sp.diff(rho, t) + ELP * sp.diff(P, t) + ELPhi * sp.diff(Phi, t)))
print('T3 H_t + F_x - Phi d_t rho_b + (EL_theta theta_t + EL_rho rho_t + EL_P P_t + EL_Phi Phi_t) =',
      sp.simplify(sp.expand(res3)))

# T4: substitute the shells of EL_P (S_x = W'(P)) and EL_Phi (Phi_xx = K (rho_b + N)) into d_x(v_t + v v_x)
lhs = sp.diff(sp.diff(v, t) + v * sp.diff(v, x), x)
# kinematic identity: v_t + v v_x = S_x - Phi_x, so d_x(...) = S_xx - Phi_xx
print('T4 kinematics d_x(v_t + v v_x) - (S_xx - Phi_xx) =', sp.simplify(lhs - (sp.diff(S, x, 2) - sp.diff(Phi, x, 2))))
W2 = sp.Symbol('W2')
Px = sp.Symbol('P_x')
# on shell: S_xx = W''(P) P_x, Phi_xx = K (rho_b + rho + P_x)
onshell = W2 * Px - K * (rhob + rho + Px)
print('T4 on shell (S_xx - Phi_xx) - [-K (rho_b + rho) + (W\'\' - K) P_x] =',
      sp.simplify(onshell - (-K * (rhob + rho) + (W2 - K) * Px)))
# T4(a): W' = K P, constant m = mu^2: S_x = K P, rho = -(mu^2/K) S  ->  S_xx - mu^2 S = K N
Sx_lin = K * sp.diff(P, x)          # d_x of S_x = K P
print('T4(a) S_xx - mu^2 S - K N at S_x = K P, rho = -(mu^2/K) S =',
      sp.simplify((Sx_lin - mu**2 * S - K * N).subs(rho, -(mu**2 / K) * S)))
print('done')
