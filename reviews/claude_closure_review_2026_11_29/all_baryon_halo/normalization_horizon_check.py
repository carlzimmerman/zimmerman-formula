"""Exact checks for normalization_horizon.txt. Run with Python 3 and SymPy."""

from functools import lru_cache
import sympy as s


def zero(expr):
    assert s.simplify(expr) == 0, expr


def homogeneous():
    k, mu, lam, b, c, z = s.symbols("K mu Lambda B C z", positive=True)
    w = s.sqrt(3 * lam)
    y = k * (b + c) / lam * ((z + 1 / z) / 2 - 1)
    y += k * c / (mu * s.sqrt(lam)) * (z - 1 / z) / 2
    # z = exp(w*t), y = a^3
    dy = w * z * s.diff(y, z)
    zero(dy**2 - (3 * lam * y**2 + 6 * k * (b + c) * y + 3 * k**2 * c**2 / mu**2))
    zero(y.subs(z, 1))
    zero(dy.subs(z, 1) - s.sqrt(3) * k * c / mu)
    zero(s.limit((z - 1) * k * c / (w * mu**2 * y), z, 1) - 1 / (s.sqrt(3) * mu))
    zero(s.limit(dy / (3 * y), z, s.oo) - s.sqrt(lam / 3))
    zero(s.limit(k * c / (mu**2 * y), z, s.oo))
    n, H, re = s.symbols("n H R", positive=True)
    block = s.Matrix([[-1 + H**2 * re**2, -H * re], [-H * re, 1]])
    normal = s.Matrix([1, H * re])
    zero(block.det() + 1)
    zero((normal.T * block * normal)[0] + 1)
    comoving_charge = 4 * s.pi * n * re**3 / 3
    flux = s.diff(comoving_charge, n) * (-3 * H * n)
    flux += s.diff(comoving_charge, re) * (H * re - 1)
    zero(flux + 4 * s.pi * re**2 * n)


def vacuum():
    r, gm, lam = s.symbols("r GM Lambda", positive=True)
    v2 = 2 * gm / r + lam * r**2 / 3
    f = 1 - v2
    g = s.Matrix([[-f, -s.sqrt(v2)], [-s.sqrt(v2), 1]])
    zero(g.det() + 1)
    zero(g.inv()[0, 0] + 1)
    # The boost fixing a bifurcation sphere fixes only tangential vectors.
    kap = s.symbols("surface_gravity", positive=True)
    generator = s.zeros(4)
    generator[0, 1] = generator[1, 0] = kap
    assert generator.nullspace() == [s.eye(4)[:, 2], s.eye(4)[:, 3]]
    # Mixed-component vacuum residuals for -f dt²+dr²/f+r²dOmega².
    zero((r * s.diff(f, r) + f - 1) / r**2 + lam)
    zero(s.diff(f, r, 2) / 2 + s.diff(f, r) / r + lam)


def matched_dust():
    t, r, th, ph = x = s.symbols("t r theta phi", real=True)
    R, M = s.Function("R")(t, r), s.Function("M")(r)
    G, lam = s.symbols("G Lambda", positive=True)
    Rp, Rt = s.diff(R, r), s.diff(R, t)
    diag = (-1, Rp**2, R**2, R**2 * s.sin(th)**2)

    @lru_cache(maxsize=None)
    def connection(a, b, c):
        numerator = (s.diff(diag[a], x[b]) if a == c else 0)
        numerator += s.diff(diag[a], x[c]) if a == b else 0
        numerator -= s.diff(diag[b], x[a]) if b == c else 0
        return s.simplify(numerator / (2 * s.sympify(diag[a])))

    @lru_cache(maxsize=None)
    def ricci(i, j):
        val = sum(s.diff(connection(k, i, j), x[k]) - s.diff(connection(k, i, k), x[j]) for k in range(4))
        val += sum(connection(k, i, j) * connection(h, k, h) - connection(h, i, k) * connection(k, j, h)
                   for k in range(4) for h in range(4))
        return s.simplify(val)
    curvature = s.simplify(sum(ricci(i, i) / diag[i] for i in range(4)))
    einstein = [s.simplify(ricci(i,i) / diag[i] - curvature / 2) for i in range(4)]
    # Enforce the positive-root dust evolution through its first and second derivatives.
    v = s.sqrt(2 * G * M / R + lam * R**2 / 3)
    acc = -G * M / R**2 + lam * R / 3
    jets = {s.diff(R, t, 2, r): s.diff(acc, r), s.diff(R, t, 2): acc,
            s.diff(R, t, r): s.diff(v, r), Rt: v}
    rho = s.diff(M, r) / (4 * s.pi * R**2 * Rp)
    for i, comp in enumerate(einstein):
        zero((comp + lam + (8 * s.pi * G * rho if i == 0 else 0)).xreplace(jets))
    for i in range(4):
        for j in range(i):
            zero(ricci(i, j))


if __name__ == "__main__":
    homogeneous()
    vacuum()
    matched_dust()
    print("Verified expanding FRW, horizon flux, vacuum and matched dust identities.")
