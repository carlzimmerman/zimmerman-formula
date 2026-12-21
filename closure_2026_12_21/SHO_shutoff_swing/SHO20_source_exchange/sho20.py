"""SHO20 (ADDENDUM_A6): vacuum exchange symmetry on L(y) = W(x(y)). Units a0 = 1. kappa = 1/2 is FITTED.
python3 sho20.py ; python3 sho20.py MUTATE (drops the no-corner factor 2: must fail)"""
import sys
from mpmath import mp, mpf, sqrt, pi, exp, log, quad, diff, findroot, nstr
mp.dps = 25; MUT = "MUTATE" in sys.argv; bad = 0
def chk(n, ok):
    global bad; bad += (not ok); print("PASS" if ok else "FAIL", n)
def L0(p, y):                      # L(y) - V = 2 Int_0^y t x'(t) dt = 2[y x(y) - Int x]
    return 2*(y*(y + p(y)) - y*y/2 - quad(p, [0, y/100, y/10, y]))
def solve(name, p, lo, hi):
    m = 1 if MUT else 2            # s L'(s) = L(s), L' = 2 s x'(s), L(s) = s^2 + L0(s)
    f = lambda s: m*s*s*(1 + diff(p, s)) - s*s - L0(p, s)
    s = findroot(f, (lo, hi), solver="anderson", tol=1e-14); b = s*s
    k = sqrt(8*pi/b); print(name, "s", nstr(s, 10), "V", nstr(b, 10), "kappa canonical", nstr(k, 7), "alt", nstr(k*sqrt(mpf("0.6847")), 7)); return s, k
adopted = lambda y: (sqrt(y*y + 4*y) - y)/2
kernel = lambda y: y/(exp(sqrt(y)) - 1) if y > 0 else mpf(0)
try:
    s, k = solve("N1 ", adopted, 1, 4); s2, k2 = solve("N1b", kernel, .3, 2.5)
    b = s*s; Lb = lambda y: b + L0(adopted, y)
    Lfull = lambda y: Lb(y) if y <= s else y*y/b*Lb(b/y)
    chk("no corner at s", abs(diff(Lfull, s*(1 - mpf(10)**-6), h=mpf(10)**-8) - diff(Lfull, s*(1 + mpf(10)**-6), h=mpf(10)**-8)) < mpf(10)**-4)
    dp = lambda y: diff(Lfull, y)/(2*y) - 1       # slope of the pull above s
    chk("pull still rises above s (healthy at this order)", all(dp(mpf(v)) > 0 for v in (2, 3, 10, 100, 1000)))
    level = adopted(s) + quad(dp, [s, 3, 10, 100, 1000, 10**5]); print("level of the pull at strong field", nstr(level, 6), "a0; adopted law: 1")
    chk("level is finite", 0 < level < 10)
    chk("both values outside the window 0.47 to 0.71 on both footings", all(not (0.47 <= q <= 0.71) for q in (k, k2, k*sqrt(mpf("0.6847")), k2*sqrt(mpf("0.6847")))))
    chk("N1 value as first computed after registration", abs(k - mpf("2.804056")) < 1e-5)
except Exception as e:
    chk("solution found: " + type(e).__name__, False)
print("N2: no solution for a rising pull (needs Int_0^s x p' dx = 0)"); print("exit", 1 if bad else 0); sys.exit(1 if bad else 0)
