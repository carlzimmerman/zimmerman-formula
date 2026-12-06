"""OCT1 shared algebra: quaternions as 4-tuples (s, x, y, z) and octonions by Cayley-Dickson doubling.

Convention: (a, b)(c, d) = (a c - conj(d) b, d a + b conj(c)), a, b, c, d quaternions.
Everything is sympy-exact. kappa = 1/2 and 5.41 FITTED; adopts nothing.
"""
import sympy as sp


def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2,
            a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2,
            a1*d2 + b1*c2 - c1*b2 + d1*a2)


def qconj(p):
    return (p[0], -p[1], -p[2], -p[3])


def qadd(p, q):
    return tuple(x + y for x, y in zip(p, q))


def qsub(p, q):
    return tuple(x - y for x, y in zip(p, q))


def omul(x, y):
    a, b = x[:4], x[4:]
    c, d = y[:4], y[4:]
    left = qsub(qmul(a, c), qmul(qconj(d), b))
    right = qadd(qmul(d, a), qmul(b, qconj(c)))
    return tuple(sp.expand(t) for t in left + right)


def oconj(x):
    return (x[0],) + tuple(-t for t in x[1:])


def onorm2(x):
    return sp.expand(sum(t**2 for t in x))


def oassoc(x, y, z):
    l = omul(omul(x, y), z)
    r = omul(x, omul(y, z))
    return tuple(sp.expand(a - b) for a, b in zip(l, r))


def osym(name):
    return tuple(sp.symbols(f'{name}0:8', real=True))


def basis(i):
    return tuple(sp.Integer(1 if k == i else 0) for k in range(8))


class Checks:
    def __init__(self, name):
        self.name = name
        self.ok = True

    def check(self, label, cond):
        cond = bool(cond)
        print(f"[{'PASS' if cond else 'FAIL'}] {label}")
        if not cond:
            self.ok = False

    def finish(self):
        print(f"{self.name}: {'ALL PASS' if self.ok else 'SOME FAIL'}")
        raise SystemExit(0 if self.ok else 1)
