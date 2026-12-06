"""TKB1 shared helpers: pi-weight, footings, known answers K1-K4 (FROZEN_CRITERIA.md section 1).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
import math
import sympy as sp

pi = sp.pi
MUTATE = "--mutate" in sys.argv

C_LIGHT = 299792458.0
G_N = 6.67430e-11
FOOTINGS = {  # name: a0 (m/s^2); densities recovered at kappa = 1/2 (rho = (2 a0 / c)^2 / G); never pooled
    "canonical (rho_DE)": 9.3603e-11,
    "alt (rho_crit)": 1.1312e-10,
}
KAPPA_RANGE = (0.32, 0.68)
DECOYS = {"1/sqrt(pi)": 1 / math.sqrt(math.pi), "0.4607": 0.4607, "0.6": 0.6, "0.6043": 0.6043,
          "sqrt(2 pi/3)": math.sqrt(2 * math.pi / 3), "2.894": 2.894, "3.545": 3.545, "4.342": 4.342, "5.789": 5.789}

FAILS = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))
    if not ok:
        FAILS.append(name)


def finish():
    if FAILS:
        print(f"\nCHECKS FAILED: {FAILS}" + ("  (mutation twin bit)" if MUTATE else ""))
        sys.exit(1)
    print("\nall checks pass")


def pi_weight(expr):
    """Return (e, q, kind) with expr = q * pi**e; kind in {'rational', 'algebraic', 'other'}."""
    e = sp.powsimp(sp.simplify(expr), force=True)
    d = sp.Mul.make_args(e)
    w = sp.Integer(0)
    rest = sp.Integer(1)
    for f in d:
        b, ex = f.as_base_exp()
        if b == pi:
            w += ex
        else:
            rest *= f
    rest = sp.simplify(rest)
    # free symbols (N, n, alpha, l, r, ...) stand for rational parameters: test at a rational point
    test = rest.subs({s: sp.Rational(7, 5) for s in rest.free_symbols})
    if test.is_rational:
        kind = "rational"
    elif test.is_algebraic:
        kind = "algebraic"
    else:
        kind = "other"
    return w, rest, kind


def kappa_from_X(X):
    return sp.sqrt(8 * pi * X)


def known_answers():
    """K1-K4 of the frozen criteria. Returns nothing; records PASS / FAIL."""
    import mpmath as mp
    print("Known answers")
    # K1: S^2 heat trace and Weyl count (R = 1). Mutation: degeneracy 2l instead of 2l + 1.
    deg = (lambda l: 2 * l) if MUTATE else (lambda l: 2 * l + 1)
    t = mp.mpf("1e-3")
    Kt = mp.nsum(lambda l: deg(int(l)) * mp.e ** (-l * (l + 1) * t), [0, mp.inf])
    asym = 1 / t + mp.mpf(1) / 3 + t / 15
    check("K1 S^2 heat trace R^2/t + 1/3 + t/15 (R=1, t=1e-3)", abs(Kt - asym) < 1e-5, f"sum={mp.nstr(Kt, 12)} asym={mp.nstr(asym, 12)}")
    k = 400.0
    N = sum(deg(l) for l in range(0, 10**4) if l * (l + 1) <= k * k)
    check("K1 S^2 Weyl count N(k) ~ R^2 k^2 = A k^2/(4 pi)", abs(N / k**2 - 1) < 0.01, f"N={N}, R^2k^2={k*k:.0f}")
    # K2: kappa^2 = 8 pi X at both footings (never pooled)
    for name, a0 in FOOTINGS.items():
        rho = (2 * a0 / C_LIGHT) ** 2 / G_N
        Lam = 8 * math.pi * G_N * rho / C_LIGHT**2
        X = a0**2 / (C_LIGHT**4 * Lam)
        check(f"K2 kappa^2 = 8 pi X, footing {name}", abs(8 * math.pi * X - 0.25) < 1e-12, f"8 pi X = {8*math.pi*X:.12f}")
    # K3: EQN1 menu L0^2 = n A_dS -> kappa = sqrt(2/(3n)), n = 8/3 -> 1/2
    n = sp.symbols("n", positive=True)
    X = 1 / (12 * pi * n)  # c^4/a0^2 = n * 12 pi / Lambda
    kap = sp.simplify(kappa_from_X(X))
    check("K3 EQN1 menu kappa = sqrt(2/(3n))", sp.simplify(kap - sp.sqrt(sp.Rational(2, 3) / n)) == 0, str(kap))
    check("K3 n = 8/3 gives 1/2", sp.simplify(kap.subs(n, sp.Rational(8, 3)) - sp.Rational(1, 2)) == 0)
    # K4: flat square Weyl law by lattice count (side L = 1), Dirichlet and periodic
    k = 600.0
    rD = (k / math.pi) ** 2
    ND = sum(int(math.isqrt(int(rD - m * m))) for m in range(1, int(math.sqrt(rD)) + 1) if rD - m * m >= 1)
    weylD = k**2 / (4 * math.pi) - 4 * k / (4 * math.pi)  # area and perimeter terms
    check("K4 Dirichlet square N ~ S k^2/(4 pi) - P k/(4 pi)", abs(ND / weylD - 1) < 2e-3, f"N={ND}, Weyl={weylD:.1f}")
    rP = (k / (2 * math.pi)) ** 2
    M = int(math.sqrt(rP))
    NP = sum(2 * int(math.isqrt(int(rP - m * m))) + 1 for m in range(-M, M + 1))
    check("K4 periodic square N ~ S k^2/(4 pi)", abs(NP / (k**2 / (4 * math.pi)) - 1) < 2e-3, f"N={NP}")
