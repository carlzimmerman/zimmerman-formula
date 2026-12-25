"""Pack P05: the numbers of rows T102, T103/T124, T111, T115, T118, T125. Plain Python, prints the same each time."""
from math import *

def rk4(f, y, t, h):
    a = f(t, y); b = f(t+h/2, [p+h/2*q for p, q in zip(y, a)]); c = f(t+h/2, [p+h/2*q for p, q in zip(y, b)])
    d = f(t+h, [p+h*q for p, q in zip(y, c)])
    return [p+h/6*(q+2*r+2*s+u) for p, q, r, s, u in zip(y, a, b, c, d)]

# T102: a calm shell round a point mass, vacuum included; acceleration A(r) at fixed charge and mass
def t102():
    a0 = H = 1.0
    for E in (0.3, 1.0, 3.0):
        R = 2*a0*E*E/(3*H*H); D = E/(1+E); Gm = D*a0*R*R; GM = R*R*(a0*E*E/(1+E)+H*H*R)
        def A(r):
            d = Gm/(r*r*a0); return -GM/r**2+a0*d*d/(1-d)+H*H*r
        h = 1e-5*R
        print('T102 E=%.1f R=%.4f a0/H^2: A=%.1e, dA/dr=%.1e, vacuum/ball density=%.4f' % (E, R, A(R), (A(R+h)-A(R-h))/(2*h), H*H*R/2/(GM/R**2)))

# T103, T124: flat layers. x_t = x0 + v0 t..., acceleration F + H^2 x, F fixed for each layer (H = 1)
def t124():
    for phi in (0.0, 0.5, 2.0):
        lo, hi = 0.0, 10.0
        for _ in range(40):
            u = (lo+hi)/2; y = [1.0, -u]; t = 0; ok = True
            while t < 12 and ok:
                y = rk4(lambda t, y: [y[1], y[0]+phi], y, t, 0.02); t += 0.02; ok = y[0] > 0
                if y[1] > 0: break
            lo, hi = (u, hi) if ok else (lo, u)
        print('T124 push gradient %.1f H^2: fastest safe contraction %.4f H, formula sqrt(1+2phi)=%.4f' % (phi, lo, sqrt(1+2*phi)))
    lo, hi = -5.0, 0.0     # start expanding at +H: most negative push gradient that stays safe
    for _ in range(30):
        phi = (lo+hi)/2; ok = all(cosh(t/50)*(1+phi)+sinh(t/50)-phi > 0 for t in range(1500))
        lo, hi = (lo, phi) if ok else (phi, hi)
    print('T124 start at +H: safe down to push gradient %.3f H^2' % hi)

# T111: round ground state Q'' + Q'/r - Q + Q^3 = 0 in the plane
def t111():
    f = lambda r, y: [y[1], -y[1]/r+y[0]-y[0]**3, 2*pi*r*y[0]**2, 2*pi*r*y[1]**2, 2*pi*r*y[0]**4]
    lo, hi = 1.8, 2.6; h = 0.005
    for _ in range(50):
        q = (lo+hi)/2; r = 1e-3; y = [q, (q-q**3)*r/2, 0, 0, 0]; best = None
        while r < 25:
            y = rk4(f, y, r, h); r += h
            if y[0] < 0: hi = q; break
            if y[1] > 0: lo = q; break
        best = y
    print('T111 Q(0)=%.4f norm N=%.3f gradient/N=%.3f energy=gradient-half quartic=%.3f' % (q, best[2], best[3]/best[2], best[3]-best[4]/2))

# T115: stiffening swing, i psi' = (|psi| -+ tau) psi + mu
def t115():
    def run(mu, s):
        t = -20.0; y = complex(mu/(s*t)); h = 0.02
        f = lambda t, p: -1j*((abs(p)-s*t)*p+mu)
        while t < 25:
            a = f(t, y); b = f(t+h/2, y+h/2*a); c = f(t+h/2, y+h/2*b); d = f(t+h, y+h*c)
            y += h/6*(a+2*b+2*c+d); t += h
        return abs(y)
    lo, hi = 0.05, 3.0
    for _ in range(22):
        m = (lo+hi)/2
        lo, hi = (lo, m) if run(m, 1) > 12 else (m, hi)
    print('T115 beat sliding UP: threshold mu=%.4f, a0/(c H)=1.5 pi mu=%.4f' % (hi, 1.5*pi*hi))
    print('T115 beat sliding DOWN, end size at mu = 0.5, 1, 2, 4:', ' '.join('%.2f' % run(m, -1) for m in (.5, 1, 2, 4)), '(locked would be 25)')

# T118: relaxing fluid that sources its own expansion; b = bulk speed squared over c^2
def t118():
    for b in (0.1, 1/3, 1.0):
        h = 1/(3*b); tr = -(1+3*h); det = -4.5*b*h*h; w = sqrt(tr*tr-4*det)
        print('T118 b=%.3f: H tau=%.3f, eigenvalues %.3f %.3f' % (b, h, (tr+w)/2, (tr-w)/2))

# T125: stagnation layers f''' + n f f'' + 1 - f'^2 = 0
def t125():
    for n, name in ((1, 'flat'), (2, 'round')):
        lo, hi = 0.5, 2.0
        for _ in range(45):
            s = (lo+hi)/2; y = [0.0, 0.0, s]; t = 0
            while t < 12:
                y = rk4(lambda t, y: [y[1], y[2], -n*y[0]*y[2]-1+y[1]**2], y, t, 0.01); t += 0.01
                if y[1] > 1.0: hi = s; break
                if y[2] < 0: lo = s; break
        print('T125 %s layer: wall slope %.4f' % (name, s))

for f in (t102, t124, t111, t115, t118, t125): f()
