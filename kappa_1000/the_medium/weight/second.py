"""Second look, no code shared with weight.py. (a) a medium with a leaning inner part pushed by a sliding pull, followed in time; (b) the whole field of a point mass
moving through a stiff clock, not patch by patch; (c) planets by direct integration; (d) shares and limits in plain SI. python3 second.py"""
import math, pathlib
import numpy as np
from scipy import integrate, optimize
c, G, pc, yr, au = 2.998e8, 6.674e-11, 3.0857e16, 3.156e7, 1.496e11; rde = .685 * 3 * (67.4e3 / (1e6 * pc))**2 / (8 * math.pi * G); foots = (('canonical', 9.3603e-11), ('alt', 1.1312e-10))
print('(a) pull sin(w t) on a medium of inertia 1, held by a spring K, with a leaning part (I, U) that costs little; the weight it shifts, over its standing value')
def follow(w, K, I, U, kick=1.):
    M = np.array([[1., -kick], [-kick, I]]); Mi = np.linalg.inv(M); D = np.diag([K, U]); s = np.array([-1., 1.]); fr = .02 * math.sqrt(K)
    f = lambda t, y: np.r_[y[2:], Mi @ (s * math.sin(w * t) - D @ y[:2]) - fr * y[2:]]; T = 2 * math.pi / w; n = max(20, int(6 / fr / T) + 1)
    q = integrate.solve_ivp(f, (0, n * T), np.zeros(4), rtol=1e-8, atol=1e-10, dense_output=True); t = np.linspace((n - 1) * T, n * T, 400); d = s @ q.sol(t)[:2]; return 2 * np.mean(d * np.sin(w * t)) / (1 / K + 1 / U)
for kick in (1., 0.):
    st = 1 / 4. + 1 / .2; lim = math.sqrt(1 / st)      # K = 4, U = 0.2: standing answer 5.25; if only inertia counts no answer can hold beyond about w = sqrt(1/5.25)
    print(f'    {"with the kick back" if kick else "without it (sabotage)"}: ' + ', '.join(f'{follow(x * lim, 4., 1.05 if kick else .02, .2, kick):+.2f} at {x:g}' for x in (.2, .5, 1.5, 3., 6.)) + '   (speed in units of the limit set by inertia alone)')
print('(b) point mass moving through a stiff clock, first order in eps = 2 v^2/(lam c^2), round part and four-leaf part, whole field')
def bend(u0, a0=9.3603e-11):
    """largest change of the pull per eps at the place where the ordinary pull is u0 a0; radius in units of sqrt(GM/a0)"""
    r = np.exp(np.linspace(math.log(1e-3), math.log(300 / math.sqrt(u0)), 9000)); h = math.log(r[1] / r[0]); u = r**-2.; x = (np.sqrt(u * u + 4 * u) - u) / 2; y = u + x; W1 = x; W2 = np.gradient(x, h) / r; mL = y * (y + 2) / (1 + y)**2; mT = y / (1 + y)
    # d/dr(r^2 mL f')- 6 mT f = r^2 (2/3)(W2 - W1/r), solved in t = ln r
    A = r * mL; n = len(r); am = (A[:-1] + A[1:]) / 2 / h**2; lo, up = np.r_[0, am], np.r_[am, 0]; dg = -(lo + up) - 6 * mT * r; rhs = r**3 * (2 / 3) * (W2 - W1 / r)
    dg[0], up[0], rhs[0] = 1, 0, 0; dg[-1], lo[-1], rhs[-1] = 1, 0, 0
    f = __import__('scipy.linalg', fromlist=['x']).solve_banded((1, 1), np.vstack([np.r_[0, up[:-1]], dg, np.r_[lo[1:], 0]]), rhs); f0 = x / (3 * mL); f2 = np.gradient(f, h) / r
    # what matter feels is Phi = psi + eps d_x^2 lap^-2 S ; its slope: lap Phi = 4 pi G rho + S, S changed by the changed psi
    s0 = f0 * (1 - mL); src = 1 - mL; q2 = np.gradient(r**2 * src * f2, h) / r**3 - 6 * (1 - mT) * f / r**2            # change of S, four-leaf part
    I1 = np.cumsum(q2 * r**4 * r) * h; I2 = (np.cumsum((q2 * r**-1 * r)[::-1]) * h)[::-1]; g2 = -(-3 * r**-4. * I1 + 2 * r * I2) / 5; i = int(np.argmin(np.abs(u - u0)))
    return max(abs(s0[i] + g2[i]), abs(s0[i] - g2[i] / 2)) / y[i]
for n, u0 in (('disc edges', 1e-2), ('300 kpc', 5e-4), ('1 Mpc', 5e-5)): b = bend(u0); print(f'    {n}: change = {b:.2f} eps; lam for 10 per cent: ' + ', '.join(f'{2 * (v / 3e5)**2 * b / .1:.1e} at {v} km/s' for v in (370, 620)))
print('(c) planets, slow lean')
for name, a0 in foots:
    gs = 1.327e20; pull = lambda d: a0 * (math.sqrt((gs / d**2 / a0)**2 + 4 * gs / d**2 / a0) - gs / d**2 / a0) / 2
    def diff(D, l, th):
        x0, y0 = D * math.cos(th), D * math.sin(th); e = 1e-4 * D; k = lambda s: math.exp(-s / l) / l; pts = [x0] if x0 > 0 else None; o = []
        for j in (0, 1):
            F = lambda t: (lambda s: ((lambda d: -pull(d) * ((x0 - s) if j == 0 else y0) / d)(math.hypot(x0 - s, y0) + e) - (pull(s + e) if j == 0 else 0.)) * k(s) * s)(math.exp(t)); brk = sorted({math.log(D * q) for q in (.1, .5, .9, 1, 1.1, 2, 10)}); o.append(sum(integrate.quad(F, a, b, limit=200)[0] for a, b in zip([math.log(D * 1e-5)] + brk, brk + [math.log(l * 40)])))
        return math.hypot(*o)
    def worst(tau): l = 3.7e5 * tau * yr; return max(max(diff(d * au, l, th) for th in np.linspace(.01, math.pi - .01, 13)) / min(p, 5.2e-27 * d * au) for d, p in ((1.524, 1.4e-15), (9.58, 7e-15)))
    t = math.exp(optimize.brentq(lambda z: math.log(worst(math.exp(z))), math.log(3e3), math.log(1e5), xtol=.01)); print(f'    {name}: tau at least {t:.0f} years; in balance {pull(1.524 * au) / 1.4e-15:.0f} and {pull(9.58 * au) / 7e-15:.0f} times the lines')
print('(d) shares and limits')
for name, a0 in foots: arm = a0 / (4 * math.pi * G * rde); print(f'    {name}: arm {arm / pc / 1e6:.0f} Mpc, share given up at a0 {arm * a0 / c**2:.4f}, nothing left at {c**2 / arm / a0:.0f} a0')
root = pathlib.Path(__file__).resolve().parents[3] / 'closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/rotmod'; r, v = [], []
for f in root.glob('*_rotmod.dat'):
    for l in f.read_text().splitlines():
        p = l.split()
        if p and p[0][0] != '#' and float(p[1]) > 0: r.append(float(p[0])); v.append(float(p[1]))
r, v = np.array(r), np.array(v); g = v * v * 1e6 / (r * 1e3 * pc); print(f'    SPARC, {len(r)} places: strongest pull {g.max():.2e} m/s^2; above 50 a0 canonical {(g > c**2 * 4 * math.pi * G * rde / foots[0][1]).sum()}, above 34 a0 alt {(g > c**2 * 4 * math.pi * G * rde / foots[1][1]).sum()}; smallest radius {r.min():.2f} kpc, so 10 per cent lag at 370 km/s in {.1 * r.min() * 1e3 * pc / 3.7e5 / yr:.0f} years')
