"""By hand: the push of LINE_SMOOTH.md's rule in the shell where a round lump turns off, for several ways of going from ON to OFF. python3 -W ignore wall_by_hand.py > wall_by_hand.out
h: how much the switch is on; c: share of the cold pull counted; a: the law's strength. Extra pull inward = x^2 u/(G m), u = - de/dlnm at a fixed pull (more matter inside is favoured where the price e falls with m).
If the push points outward inside and inward outside, matter is driven together from both sides: a wall. 'both': whole pull in the shell over the larger of the two pulls (line of H3: 1.1)."""
import math
import numpy as np
G, SI = 4.49850e-6, 3.0857e19 / 3.15576e16**2; LO, HI = 12.32, 12.72
WAYS = {'cold first, then the law': lambda h: (np.minimum(1, 2 * h), np.maximum(2 * h - 1, 0)), 'together, law as h': lambda h: (h, h), 'together, law as h^2': lambda h: (h, h**2), 'together, law as h^3': lambda h: (h, h**3), 'together, law as h^6': lambda h: (h, h**6), 'law first, then the cold': lambda h: (np.maximum(2 * h - 1, 0), np.minimum(1, 2 * h))}
LUMPS = {'lightest group': (5e12, 155., .06, 1.41), 'middle group': (1.5e13, 219., .06, 1.), 'cluster': (3e13, 150., .12, 1.4), 'lone galaxy of 10^11.5': (3.4e12, 448., .15, 1.6)}
def pull(gb, gc, c, a): n = gb + (1 - c) * gc; return n / 2 + np.sqrt(n * n / 4 + a * n)
def price(c, a, A, gc): a = np.maximum(a, 1e-9 * a[0].max() if np.ndim(a) else 1e-9); return c * A * gc - (a * A - a * a * np.log1p(A / a))
if __name__ == '__main__':
    for f, a0 in (('canonical', 9.3603e-11 / SI), ('alt', 1.1312e-10 / SI)):
        for name, (M, R, fb, al) in LUMPS.items():
            m = 10**np.linspace(LO, HI, 401); r = R * (m / M)**(1 / al); g = G * m / r**2; gb, gc = fb * g, (1 - fb) * g; y = np.linspace(0, 1, 401); h = 1 - y * y * (3 - 2 * y); d = -6 * y * (1 - y) / ((HI - LO) * math.log(10)); print(f'== {f}, {name}: the shell from {r[0]:.0f} to {r[-1]:.0f} kpc')
            for w, way in [*WAYS.items(), ('the two actions mixed', None)]:
                if way is None:      # h of the law's action and 1 - h of ordinary gravity's: the price is h times one number, the pull A solves A - h a0 A/(a0 + A) = gb + (1 - h) gc
                    n = gb + (1 - h) * gc; b = a0 * (1 - h) - n; A = (-b + np.sqrt(b * b + 4 * n * a0)) / 2; u = -(A * gc - a0 * A + a0**2 * np.log1p(A / a0)) * d
                else: e = 1e-4; c, a = way(h); A = pull(gb, gc, c, a0 * a); E = lambda q: (lambda c, a: c * A * gc - np.where(a > 1e-9, a0 * a * A - (a0 * a)**2 * np.log1p(A / np.maximum(a0 * a, 1e-9 * a0)), 0))(*way(np.clip(q, 0, 1))); u = -(E(h + e) - E(h - e)) / (np.clip(h + e, 0, 1) - np.clip(h - e, 0, 1)) * d
                k = u * r**2 / (G * m) / A; both = A / np.maximum(gb + gc, pull(gb, gc, 1., a0)); s = np.sign(np.where(np.abs(k) < .02, 0, k)); s = s[s != 0]; turn = [('out' if s[i] < 0 else 'in') for i in range(len(s)) if i == 0 or s[i] != s[i - 1]]
                print(f'   {w:24s}: push over the whole pull there, from inside out {k.min():+.2f} to {k.max():+.2f} ({", ".join(turn)}{"; A WALL" if any(turn[i] == "out" and turn[i + 1] == "in" for i in range(len(turn) - 1)) else ""}); both {both.max():.2f}')
