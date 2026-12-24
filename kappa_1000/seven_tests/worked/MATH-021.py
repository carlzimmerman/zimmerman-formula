"""MATH-021: purest 3-d gravity with 24 k as central charge, its first hole, and kappa. python3 -B MATH-021.py"""
import numpy as np, cmath
from math import log, pi, sqrt
C = sqrt(8*pi/3); N = 62
def mul(a, b): return [sum(a[i]*b[n-i] for i in range(n+1)) for n in range(N)]
sig = lambda n: sum(d**3 for d in range(1, n+1) if n % d == 0)
E4 = [1] + [240*sig(n) for n in range(1, N)]
inv = [1] + [0]*(N-1)                                   # 1/prod(1-q^n)
for n in range(1, N):
    for m in range(n, N): inv[m] += inv[m-n]
i24 = [1] + [0]*(N-1)
for _ in range(24): i24 = mul(i24, inv)
j = mul(mul(mul(E4, E4), E4), i24)                       # j[n] is the coefficient of q^(n-1)
print("A. j =", f"1/q + {j[1]} + {j[2]} q + {j[3]} q^2 + ...;  lightest holes {j[2]} - 1 = {j[2]-1}, ln = {log(j[2]-1):.4f}")
def jval(tau, c):
    q = cmath.exp(2j*pi*tau); return sum(j[n]*q**(n-1) for n in range(N)) + c
t = 0.13+1.05j
for c in (-744, 0, 1000): print(f"   j + ({c:5d}) at tau and at -1/tau: {jval(t,c):.6f}   {jval(-1/t,c):.6f}")
print("   Every added constant keeps the symmetry. The symmetry does not forbid 744; the wish for no light states drops it.")

print("\nB. First hole for central charge 24 k (radius l of space = 16 k G3): hole radius over l = pull at its horizon in units c^2/l")
print("   'mass' uses r^2/l^2 = 8 G3 M with M = 2/l; 'count' uses the exact number of lightest holes, both halves, entropy = 2 pi r/(4 G3)")
Kmax = 40; J = j[:]; J[1] = 0
P = [[1]+[0]*(N-1)]                                      # powers of J, J^m = q^-m * P[m]
for m in range(Kmax): P.append(mul(P[-1], J))
vac = [inv[0]] + [inv[n]-inv[n-1] for n in range(1, N)]  # descendants of empty space
ks = []
for k in range(1, Kmax+1):
    rem = vac[:k+1]; first = 0                          # match q^-k ... q^0
    for i in range(k+1):
        m = k-i; co = rem[i]
        for u in range(i, k+1): rem[u] -= co*P[m][u-i]
        first += co*P[m][m+1]
    n1 = first - vac[k+1]; r = sqrt(1/k); rc = log(n1)/(4*pi*k); ks.append((k, n1, r, rc))
    if k in (1, 2, 3, 4, 8, 13, 16, 24, 33, 34, 40): print(f"   k = {k:2d}: lightest holes {float(n1):.6e}, r/l mass {r:.4f}, count {rc:.4f};  kappa {C*r:.3f}, {C*rc:.3f}")
print("   known values: k = 1: 196883, k = 2: 42987519 ->", ks[0][1], ks[1][1])
print("   k with kappa inside 0.29 to 0.83 (mass): from", int(np.ceil(C*C/.83**2)), "to", int(np.floor(C*C/.29**2)), ";  kappa = 1/2 at k =", round(C*C/.25, 2))
s = 1e122; k = s/(8*pi); print(f"   With the entropy of our own horizon, about 1e122 = 8 pi k: k = {k:.1e}, kappa = {C/sqrt(k):.1e}")

print("\nC. Second readings at k = 1")
S = log(196883)
for name, r in (("mass of the hole", 1.), ("count, both halves (2 ln 196883)", 2*S/(8*pi)), ("count, one ln 196883 for the whole hole, as the row says", S/(8*pi))):
    print(f"   {name:56s}: a0/(cH) = {r:.4f}, kappa = {C*r:.3f};  if l^2 = c^2/(3H^2) (largest hole in our space): kappa = {C*r*sqrt(3):.3f}")
print(f"   kappa = 1/2 would need the entropy {8*pi*.5/C:.3f}, that is {np.exp(8*pi*.5/C):.0f} states instead of 196883")

print("\nD. Positive vacuum energy: f = 1 - 8 G3 M - r^2/l^2. Horizons (roots of f) for 8 G3 M from 0 to 2, the step from ground to first hole")
for mu in (0, .5, .9, .97, 1., 1.5, 2.):
    rr = np.linspace(1e-6, 2, 200001); f = 1-mu-rr**2; c = np.nonzero(f[:-1]*f[1:] < 0)[0]
    msg = f"horizon at r/l = {rr[c[0]]:.4f} (formula {sqrt(1-mu):.4f}), the outer one only" if len(c) else "no horizon at all"
    print(f"   8 G3 M = {mu:4.2f}: {msg}")
print("   The central charge 3 l/(2 G3) = 24 turns into 24 i (up to sign) when l^2 changes sign: not on the list of allowed ones.")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
