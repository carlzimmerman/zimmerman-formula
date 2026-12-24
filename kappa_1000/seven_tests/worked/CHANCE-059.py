"""CHANCE-059: selection among patches against chance. python3 -B CHANCE-059.py"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
rng = np.random.default_rng(1); pi = np.pi
print("A. Chance that one better patch among N takes over (one copies, one dies): formula, linear equations, random runs")
for N, s in ((50, .002), (50, .02), (50, .1), (200, .005)):
    r = 1+s; f = (1-1/r)/(1-r**-N)
    A = np.zeros((N+1, N+1)); b = np.zeros(N+1); A[0, 0] = A[N, N] = 1; b[N] = 1
    for i in range(1, N): A[i, i] = 1+r; A[i, i+1] = -r; A[i, i-1] = -1
    x = np.ones(100000, int); live = np.arange(len(x))
    while len(live):
        x[live] += np.where(rng.random(len(live)) < r/(1+r), 1, -1); live = live[(x[live] > 0) & (x[live] < N)]
    print(f"   N = {N:3d}, s = {s:.3f}, N s = {N*s:4.1f}: {f:.5f}, {np.linalg.solve(A, b)[1]:.5f}, {np.mean(x == N):.5f};  over pure chance {f*N:.2f}")
print("\nB. The balance: s = (1/2)(a0^2/(4 pi G))/(rho c^2) = B/N, so kappa = sqrt(8 pi B/N)")
load = lambda x: x/(1+np.exp(x))
m = minimize_scalar(lambda x: -load(x), bounds=(.1, 5), method='bounded').x; m2 = brentq(lambda x: 1+np.exp(x)-x*np.exp(x), .5, 3)
print(f"   'about one' can be: N s = 1 (B 1), 2 N s = 1 (B 0.5), greatest mean loss 2 N s = {m:.4f} or {m2:.4f} (B {m2/2:.4f}), 4 N s = 1 (B 0.25)")
for B in (1, m2/2, .5, .25):
    print(f"   B = {B:.3f}: " + ", ".join(f"N={N}: {np.sqrt(8*pi*B/N):.3f}" for N in (1, 2, 10, 50, 100, 1000)) + f";  kappa 1/2 at N = {32*pi*B:.1f}; inside 0.29 to 0.83 for N = {8*pi*B/.83**2:.0f} to {8*pi*B/.29**2:.0f}")
print("\nC. Does the climb stop? Ladder of a0^2 with equal steps, each step worth s = 1/N; 'bias' = how much more often a change goes down than up")
fix = lambda s, N: (1-np.exp(-2*s))/(1-np.exp(-2*N*s))
for N in (50, 100):
    for bias in (1, 3, np.exp(2*(N-1)/N), 20):
        q = fix(1/N, N)/(bias*fix(-1/N, N))
        print(f"   N = {N:3d}, bias {bias:6.3f}: takeovers up/down = {q:7.3f} -> {'even' if abs(q-1) < 1e-9 else 'climbs for ever' if q > 1 else 'sinks to a0 = 0'}")
print("   The verdict is the same on every rung, so no rung is a resting place.")
print("\nD. If the worth of a step d in e = push energy/other vacuum energy is d/(2(1+e)): rest where 2 N s = ln(bias), 1 + e = N d/ln(bias)")
for d in (.001, .01, .1):
    print(f"   N = 100, step {d}: " + ", ".join(f"bias {b}: e = {100*d/np.log(b)-1:.3f}" for b in (1.05, 2, 10)))
print("   Rest needs a step size and a bias, both free; negative e = no rest.")
print("\nE. Patches that only multiply (none die, as in expanding empty space): share of a kind copying 1 per cent faster, 1 in 100 at the start")
t = np.array([0, 100, 300, 1000.]); print("   after", t, "copy times:", np.round(.01*np.exp(.01*t)/(.01*np.exp(.01*t)+.99), 4))
q = np.exp(-6.); g = np.array([[rng.negative_binomial(n0, q) + n0 for n0 in (10, 990)] for _ in range(4000)], float); sh = g[:, 0]/g.sum(1)
print(f"   chance alone, 1000 patches at the start, after 6 copy times: scatter of the share {sh.std():.5f}; formula for endless time {np.sqrt(.01*.99/1001):.5f}: it freezes")
print("\nF. Energy of the push in empty space, W(P = 0) in units a0^2/(4 pi G):", np.log(1+0.) - 0., "by formula,", quad(lambda z: z/(1+z)**2, 0, 0)[0], "by integral, for every a0")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
