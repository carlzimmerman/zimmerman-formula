"""After the numbers, no vote: is the shortfall at 300 kpc the outward push of dark energy itself? A clock at rest at radius r feels A = (pull) - L r, L = Omega_L H0^2, so with the cold pull counted
P = A/(1 + A/a0) and pull = g_b + P give g_b - L r = A^2/(a0 + A) (sign kept). python3 push.py: this formula against two.c's runs; seconds of work each."""
import math, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import run2 as R
L = R.OL * R.H0**2; XL = lambda u: (-u + math.sqrt(u * u + 4 * u)) / 2
def pull(gb, r, a0): n = gb - L * r; A = math.copysign((abs(n) + math.sqrt(n * n + 4 * abs(n) * a0)) / 2, n); return A + L * r
print('where ordinary matter\'s pull equals the push, r = (G M/L)^(1/3): ' + ', '.join(f'{(R.G * M / L)**(1 / 3):.0f} kpc for {M:.0e} Msun' for M in (1e9, 1e10, 1e11, 1e12)))
if __name__ == '__main__':
    J = [(f, M, s, *R.V, 'two', z, *R.N, *R.T) for M, s, z in R.PATCH for f in R.A0]
    with ThreadPoolExecutor(8) as ex:
        for j, d in ex.map(R.go, J):
            a0 = R.A0[j[0]]; row = []
            for p in d['P'][0.]:
                r, ratio, newt, share, s = p
                if not 60 < r < 1300 or s < .99: continue
                # ordinary pull g_b from the two printed ratios: ratio * law(g_b) = newt * (1 + share) g_b
                f = lambda g: ratio * (g + a0 * XL(g / a0)) - newt * (1 + share) * g; lo, hi = 1e-6 * a0, 1e3 * a0
                if ratio * newt <= 0: continue
                for _ in range(200): m = math.sqrt(lo * hi); lo, hi = (m, hi) if (f(m) > 0) == (ratio > 0) else (lo, m)
                g = lo; row.append(f'{r:.0f} kpc: {ratio:.2f} ({pull(g, r, a0) / (g + a0 * XL(g / a0)):.2f})')
            print(f'{j[0]}, {j[1]:.0e} Msun, cold {j[2]:g}: today\'s pull over the law\'s, run (formula): ' + ', '.join(row), flush=True)
