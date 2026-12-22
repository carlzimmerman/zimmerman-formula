"""BLW2: linear growth, two fluids; ball weights of a wave"""
from law import *
from scipy.special import spherical_jn
q = np.exp(np.linspace(math.log(1e-3), math.log(400), 6000)); wq = 4 * spherical_jn(1, q) ** 2 * (math.log(q[1] / q[0])); SW = wq.sum(); wq /= SW
def boostP(k, a, a0): return float((wq * CX(4 * math.pi / 3 * G * RHOB / a ** 3 * (q / k * a * MPC) / a0)).sum())
def grow(k, B, ai=1 / 1090., outs=(1 / 11, .25, 1 / 3, 1)):
    """two fluids, baryons smooth at the start; B(a) = extra pull over the baryons' own ordinary pull. Returns matter, baryon amplitude"""
    def rhs(x, y):
        a = math.exp(x); e = E2(a); dl = (-4 * Or / a ** 4 - 3 * Om / a ** 3) / (2 * e); g = 1.5 * Om / a ** 3 / e; s = fb * y[0] + (1 - fb) * y[2]
        return [y[1], -(2 + dl) * y[1] + g * (s + B(a) * fb * y[0]), y[3], -(2 + dl) * y[3] + g * s]
    s = solve_ivp(rhs, (math.log(ai), 0), [0, 0, 1, 1], t_eval=[math.log(o) for o in outs], rtol=1e-8, atol=1e-10).y; return fb * s[0] + (1 - fb) * s[2], s[0]
