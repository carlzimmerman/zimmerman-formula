"""Pack P21: small checks behind rows T503, T508, T511, T522. No input files, no random numbers."""
from math import atan, atanh, log, pi, sqrt


def bisect(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = 0.5 * (a + b)
        if (f(m) > 0) == (fa > 0):
            a = m
        else:
            b = m
    return 0.5 * (a + b)


print('T503: the push energy w(E) = ln(1+E) - E/(1+E) read as information, dw/dsnr = error/2')
print('  the error must start at the variance of the signal and never rise as the snr grows')
for name, err in (('snr = E', lambda s: 2 * s / (1 + s) ** 2),
                  ('snr = D', lambda s: 2 * s / (1 - s)),
                  ('snr = D^2', lambda s: 1 / (1 - sqrt(s))),
                  ('snr = E^2', lambda s: 1 / (1 + sqrt(s)) ** 2)):
    v = [err(s) for s in (0.0, 0.01, 0.1, 0.3, 0.6, 0.9)]
    falls = all(b <= a for a, b in zip(v, v[1:]))
    print('  %-10s' % name, ' '.join('%.4f' % q for q in v), 'falls' if falls else 'RISES: no signal can do it')
s = [10 ** (k / 10) for k in range(-60, 61)]
print('  snr = E^2 also stays below the Gauss line 1/(1+snr):', all(1 / (1 + sqrt(q)) ** 2 <= 1 / (1 + q) for q in s))

print('T508: at E = 1, energy and sideways pressure of flux lines, in a0^2/(4 pi G)')
print('  energy %.6f   sideways pressure P dW/dP - W = E - ln(1+E) = %.6f' % (log(2) - 0.5, 1 - log(2)))

print('T511: uniform ball with the outward pull H^2 r. Slightly spheroidal figures in balance')


def shape(c):
    """A_equator, A_pole of a uniform spheroid with axes 1, 1, c (they add to 2)."""
    if c < 1:
        e = sqrt(1 - c * c)
        q = atan(e / c)
        a3 = 2 / e ** 2 * (1 - c * q / e)
    else:
        e = sqrt(c * c - 1)
        q = atanh(e / c)
        a3 = 2 / e ** 2 * (c * q / e - 1)
    return (2 - a3) / 2, a3


def ratio(c):
    """rho/rho_DE at which this spheroid balances: (2 pi G rho A_i - H^2) a_i^2 equal on all axes."""
    a1, a3 = shape(c)
    # 2 pi G rho (A1 - A3 c^2) = H^2 (1 - c^2),  H^2 = 8 pi G rho_DE/3
    return (4.0 / 3.0) * (1 - c * c) / (a1 - a3 * c * c)


for c in (0.90, 0.97, 0.99, 1.01, 1.03, 1.10):
    print('  axis ratio %.2f: density over vacuum density %.4f' % (c, ratio(c)))
print('  by algebra for the round ball: omega^2 = 2[(2/5)(4 pi G rho/3) - H^2], zero at density 5')

print('T522: compactness bound with vacuum meets the vacuum end of the ladder at equal pull')
f = lambda y: 2 / 9 - y / 3 + 2 / 9 * sqrt(1 + 3 * y) - y / 3
y = bisect(f, 0.01, 3.0)
print('  Lambda R^2 = %.9f, G M/(R c^2) = %.9f, a0/(c H_L) = %.9f, kappa = %.6f' % (y, y / 3, sqrt(3 * y) / 3, sqrt(3 * y) / 3 * sqrt(8 * pi / 3)))
g = [2 / 9 - q / 3 + 2 / 9 * sqrt(1 + 3 * q) for q in [k / 100 for k in range(101)]]
print('  the bound only falls with size (so no tangent to the rising line):', all(b < a for a, b in zip(g, g[1:])))
print('  where the ladder ends for other pulls:')
for a in (0.01, 0.1, 0.3, 1 / sqrt(3), 1.0, 3.0, 10.0):
    # units c = H = 1, Lambda = 3: vacuum end R = a; bound end from a R = bound
    rv = a
    rb = bisect(lambda r: 2 / 9 - r * r + 2 / 9 * sqrt(1 + 9 * r * r) - a * r, 1e-9, 1 / sqrt(3)) if a > 1 / sqrt(3) + 1e-12 else 9.0
    print('   a0/(c H_L) = %.4f: ends at R H/c = %.4f by %s' % (a, min(rv, rb), 'the vacuum' if rv <= rb else 'the compactness bound'))
