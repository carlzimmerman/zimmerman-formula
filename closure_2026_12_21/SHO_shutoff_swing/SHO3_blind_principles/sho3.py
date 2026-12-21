#!/usr/bin/env python3
"""SHO3: Delta, kappa, galaxy shape and tail size for the ten candidates frozen in CANDIDATES.md.
Usage: sho3.py [--mutate]. Prints PASS/FAIL; exit 1 if any check fails. Mutate mode swaps in wrong
closed forms; every mutated check must FAIL, and the run then exits 1."""
import sys
import warnings
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import zeta, gamma

warnings.simplefilter("ignore")  # quad round-off notices; accuracy is what the checks test
MUT = "--mutate" in sys.argv
pi = np.pi
WIN = (0.47, 0.71)          # frozen kappa window
KMEAS, KSIG = 0.59, 0.12    # frozen measured value
nfail = 0


def check(name, ok, info=""):
    global nfail
    nfail += (not ok)
    print(f"  {'PASS' if ok else 'FAIL'}  {name}  {info}")


# --- each law as x -> mu(x); laws given through s are inverted numerically ---
def invert(nu):
    def mu(x):
        ls = brentq(lambda l: np.log(np.exp(l) * nu(np.exp(l))) - np.log(x), 2 * np.log(x) - 3 if x < 1 else -3,
                    np.log(x) + 1e-12 if x > 1 else 1.0, xtol=1e-14)
        return np.exp(ls) / x
    return mu


def nu8(s):
    n = np.arange(1, 400)
    return 1 + 2 * np.sum(np.exp(-pi * n**2 * s)) if s > 1e-3 else s**-0.5


def nu9(s):
    N = 4000
    n = np.arange(1, N + 1)
    # image sum plus midpoint tail integral of (1+4 n^2 s)^(-3/2) from N+1/2
    a = 2 * np.sqrt(s) * (N + 0.5)
    return 1 + 2 * np.sum((1 + 4 * n**2 * s) ** -1.5) + (1 - a / np.sqrt(1 + a * a)) / np.sqrt(s)


def debye(x):
    y = pi**2 / (6 * x)
    return quad(lambda t: t / np.expm1(t) if t > 0 else 1.0, 0, min(y, 60))[0] / y


mus = {
    "C1": lambda x: np.sqrt(1 + 1 / (4 * x * x)) - 1 / (2 * x),
    "C2": invert(lambda s: -1 / np.expm1(-np.sqrt(s))),
    "C3": invert(lambda s: 1 / np.tanh(np.sqrt(s))),
    "C4": np.tanh,
    "C5": lambda x: -np.expm1(-x),
    "C6": lambda x: x / np.sqrt(1 + x * x),
    "C7": lambda x: min(x, 1.0),
    "C8": invert(nu8),
    "C9": invert(nu9),
    "C10": debye,
}
closed = {"C2": 4 * pi**4 / 15, "C3": pi**4 / 30, "C4": pi**2 / 12, "C5": 2.0, "C7": 1 / 3, "C8": 2 * pi**2 / 45}
if MUT:
    closed = {"C2": 2 * pi**4 / 15, "C3": pi**4 / 15, "C4": pi**2 / 6, "C5": 1.0, "C7": 1 / 6, "C8": pi**2 / 45}

print("1. Closed forms against direct integration of 2 Int x (1 - mu) dx")
for c, D in closed.items():
    f = mus[c]
    top = 1.0 if c == "C7" else (4000.0 if c in ("C2", "C3") else 60.0)
    pts = np.concatenate([[1e-9], np.geomspace(1e-3, top, 60)])
    num = 2 * sum(quad(lambda x: x * (1 - f(x)), a, b, epsabs=1e-12, limit=200)[0] for a, b in zip(pts, pts[1:]))
    check(f"{c} Delta", abs(num / D - 1) < 1e-5, f"closed {D:.6f}  integral {num:.6f}")

print("2. Infinite Delta: the leading tail of h = x (1 - mu)")
sgn = 2.0 if MUT else 1.0
tails = {"C1": (1e4, lambda x: 0.5), "C6": (1e3, lambda x: 1 / (2 * x)),
         "C9": (1e4, lambda x: zeta(3) / (4 * np.sqrt(x))), "C10": (1e4, lambda x: pi**2 / 24)}
for c, (x, t) in tails.items():
    h = x * (1 - mus[c](x))
    check(f"{c} tail", abs(h / (sgn * t(x)) - 1) < 2e-2, f"x={x:.0e}  h={h:.5e}  predicted {sgn*t(x):.5e}")

print("3. kappa = sqrt(8 pi / Delta), window 0.47 to 0.71")
kap = {}
for i in range(1, 11):
    c = f"C{i}"
    kap[c] = np.sqrt(8 * pi / closed[c]) if c in closed else 0.0
    inside = WIN[0] <= kap[c] <= WIN[1]
    print(f"  {c:4s} Delta {closed.get(c, np.inf):10.5f}  kappa {kap[c]:.4f}  "
          f"{(kap[c]-KMEAS)/KSIG:+6.2f} sigma  {'IN WINDOW' if inside else 'MISS'}")
if not MUT:
    check("no candidate in window", not any(WIN[0] <= k <= WIN[1] for k in kap.values()))
    check("C2 kappa", abs(kap["C2"] - np.sqrt(30 / pi**3)) < 1e-12, f"{kap['C2']:.6f}")

print("4. Galaxy shape: largest |log10(mu (1+x)/x)| for 0.01 <= x <= 10, limit 0.05 dex")
grid = np.geomspace(0.01, 10, 301)
shape = {}
for c, f in mus.items():
    d = np.array([np.log10(f(x) * (1 + x) / x) for x in grid])
    j = np.argmax(abs(d))
    shape[c] = abs(d[j])
    print(f"  {c:4s} {d[j]:+.4f} dex at x = {grid[j]:.3f}  {'within' if shape[c] <= 0.05 else 'outside'}")
if not MUT:
    check("only C2 keeps the galaxy shape", [c for c in shape if shape[c] <= 0.05] == ["C2"])

print("5. Leftover pull h in units of a0 at the planets (a0 taken as 1.2e-10 m/s^2 for scale only)")
for nm, gN in (("Earth", 5.93e-3), ("Saturn", 6.5e-5)):
    s = gN / 1.2e-10
    r = np.sqrt(s)
    print(f"  {nm:6s} s={s:.2e}: C1 0.5; C2 10^{(2*np.log(r)-r)/np.log(10):.0f}; C6 {1/(2*s):.1e}; "
          f"C9 {zeta(3)/(4*r):.1e}; C10 {pi**2/24:.3f}; C3, C4, C5, C8 smaller than C2; C7 0")

print("6. Trials")
for N, t in ((10, "all"), (6, "finite only")):
    print(f"  N = {N:2d} ({t}): chance of at least one random hit 1-(6/7)^N = {1-(6/7)**N:.3f}; observed hits 0")
print(f"RESULT: {nfail} check(s) failed")
sys.exit(1 if nfail else 0)
