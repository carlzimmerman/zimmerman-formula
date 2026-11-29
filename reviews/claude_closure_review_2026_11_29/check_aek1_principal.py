"""Independent symbolic audit of the principal block on an isotropic rest background."""
import sympy as sp

C, c1, c3, shift_grad, tilt_grad, tilt_dot, phi = sp.symbols(
    'C c1 c3 shift_grad tilt_grad tilt_dot phi', real=True
)
c13 = c1 + c3
xy = tilt_grad - shift_grad / 2
yx = -shift_grad / 2
vector_lagrangian = (
    C * tilt_dot**2 + shift_grad**2 / 2 - c1 * (xy**2 + yx**2) - 2 * c3 * xy * yx
)
constrained_shift = sp.factor(sp.solve(sp.diff(vector_lagrangian, shift_grad), shift_grad)[0])
vector_reduced = vector_lagrangian.subs(shift_grad, constrained_shift)
qv = sp.simplify(sp.diff(vector_reduced, tilt_dot, 2) / 2)
grad = sp.factor(-sp.diff(vector_reduced, tilt_grad, 2) / 2)
assert sp.simplify(grad - c1 - c13**2 / (2 * (1 - c13))) == 0
assert qv == C
print('vector shift, time coefficient, spatial coefficient:', constrained_shift, qv, grad)

L = C * (tilt_dot + phi)**2 - 2 * phi**2
phi_reduced = sp.solve(sp.diff(L, phi), phi)[0]
K0 = sp.factor(L.subs(phi, phi_reduced) / tilt_dot**2)
assert sp.simplify(K0 - 2 * C / (2-C)) == 0
constraint = sp.expand(sp.diff(L, phi).subs(C, 2))
assert constraint == 4 * tilt_dot
print('reduced Newtonian scalar coefficient and C=2 lapse equation:', K0, constraint)

eps, v, vx, vt, phi_x, q0, mu_slope, mu2, q1 = sp.symbols(
    'eps v vx vt phi_x q0 mu_slope mu2 q1'
)
acc = eps * (vt + phi_x) + eps**2 * v * vx
key = (mu2 + mu_slope * acc**2) * (q0 + eps * q1)**2
quadratic = sp.expand(key).coeff(eps, 2)
assert sp.simplify(quadratic - mu2*q1**2 - mu_slope*q0**2*(vt+phi_x)**2) == 0
print('quadratic rest-background key/advection expansion verified')
