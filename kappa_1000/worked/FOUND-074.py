"""FOUND-074: which push energies are free of shocks, alone and with cold charge; then the tail condition. python3 -B FOUND-074.py"""
import itertools
import numpy as np, sympy as sp

print("A. The push alone, given waves of its own: L(X), X = y_t^2 - y_x^2, one space dimension")
p, q, X, lam, l1, l2, l3 = sp.symbols('p q X lam L1 L2 L3')          # p = y_t, q = y_x; L1, L2, L3 = first three derivatives of L
Lpp, Lpq, Lqq = 2*l1 + 4*p**2*l2, -4*p*q*l2, -2*l1 + 4*q**2*l2
wave = sp.expand(Lpp*lam**2 - 2*Lpq*lam + Lqq)                       # wave speeds: wave = 0
D = lambda e, s: sp.diff(e, s) + sp.diff(p**2 - q**2, s)*(sp.diff(e, l1)*l2 + sp.diff(e, l2)*l3)
along = sp.expand(-lam*D(wave, p) + D(wave, q))                      # change along a simple wave dp = -lam dq
print("   Lax's no-steepening condition for both waves at once, 0 =", sp.factor(sp.resultant(along, wave, lam)))
for name, Lp in (("root form, L' = (1 + 2X)^(-1/2)", (1 + 2*X)**sp.Rational(-1, 2)), ("linear, L' = 1", sp.Integer(1))):
    print(f"   {name:36s}: 3 L''^2 - L' L''' =", sp.simplify(3*sp.diff(Lp, X)**2 - Lp*sp.diff(Lp, X, 2)))
E = sp.symbols('E', positive=True)
dX = lambda e: sp.diff(e, E)/(-2*E)                                  # at rest X = -E^2, and D = E L'
Lp = 1/(1 + E); law = sp.factor(sp.simplify(3*dX(Lp)**2 - Lp*dX(dX(Lp))))
print("   the law's own push, L' = 1/(1+E)    : 3 L''^2 - L' L''' =", law, "; zero at E =", sp.solve(sp.numer(law), E))
print("   Root form at rest: D = E/sqrt(1+E^2), so g_N/a0 = E - D =", sp.series(E - E/sp.sqrt(1 + E**2), E, 0, 4), "; the law has", sp.series(E - E/(1 + E), E, 0, 3))
print("   So the shock-free push gives g ~ (2 a0^2 g_N)^(1/3) for weak pulls: rotation speeds rise as r^(1/6), not flat.")
print("   For a wave in time (X > 0) the law's energy needs E = i sqrt(X): E - ln(1+E) at E = 0.5 i is", sp.N((E - sp.log(1 + E)).subs(E, sp.I/2), 5), "(not real).")

print("\nB. Cold charge with the push as the theory has it (no waves of its own). Along a sheet dP/dt = 0, dv/dt = a0 E(D)")
print("   Neighbours meet when 1 + v0' t + (a0 E'(D) D0') t^2/2 = 0: always if v0' < -sqrt(2 a0 E' D0')")
laws = {"law, E = D/(1-D)": (lambda d: d/(1 - d), lambda d: 1/(1 - d)**2),
        "root, E = D/sqrt(1-D^2)": (lambda d: d/np.sqrt(1 - d*d), lambda d: (1 - d*d)**-1.5),
        "linear, E = D": (lambda d: d, lambda d: 1 + 0*d)}
def meet(fE, c, n=2001, dt=2e-4):                                    # second way: move the sheets step by step
    x = np.linspace(-1, 1, n); d = .45 + .35*x; v = -c*x; t = 0; F = fE(d)
    while t < 5:
        x = x + v*dt + F*dt*dt/2; v = v + F*dt; t += dt
        if np.diff(x).min() <= 0: return t
    return np.inf
for name, (fE, dE) in laws.items():
    k = dE(np.linspace(.1, .8, 2001))*.35
    for c in (.5, 3.):
        disc = c*c - 2*k; tt = np.where(disc >= 0, (c - np.sqrt(np.abs(disc)))/k, np.inf).min()
        print(f"   {name:24s} inflow slope {c:3.1f}: first crossing t = {tt:6.4f} (formula), {meet(fE, c):6.4f} (sheets moved)")

print("\nC. Tails. The change y -> a0 y takes a0 out of the push's equation on a given space.")
eta, H, m2 = sp.symbols('eta H m2'); a = -1/(H*eta); pot = sp.factor(sp.simplify(sp.diff(a, eta, 2)/a - a**2*m2))
print("   Linear wave in de Sitter space, y = u/a: u'' + k^2 u = [", pot, "] u; no tail only if m^2 =", sp.solve(pot, m2)[0])
def left(m, r=.5, e0=-1., e1=-.2):                                   # field left inside the cone after a unit flash, H = 1
    n = 1601; x = np.linspace(-1.6, 1.6, n); dx = x[1] - x[0]; dt = dx/2; s = .03
    f = 0*x; ft = np.exp(-x**2/(2*s*s))/np.sqrt(2*np.pi)/s; t = e0
    acc = lambda f, t: np.r_[0, (f[2:] - 2*f[1:-1] + f[:-2])/dx**2, 0] + (2 - m)/t**2*f
    A = acc(f, t)
    while t < e1 - 1e-9: ft = ft + A*dt/2; f = f + ft*dt; t += dt; A = acc(f, t); ft = ft + A*dt/2
    return -np.interp(r, x, np.gradient(f, dx))/(2*np.pi*r)
print(f"   Direct run, flash at eta = -1 seen at distance 0.5 at eta = -0.2 (front long past). Formula for m = 0: 1/(4 pi eta eta') = {1/(4*np.pi*.2):.5f}")
for m in (0., 1., 2.): print(f"      m^2 = {m:.0f} H^2: {left(m): .5f}")
print("   Next order in amplitude, waves short against c/H: L = X/2 + c X^2 scatters two waves into two others, strength c x 2(s^2+t^2+u^2)")
def hand(th):
    K = [np.array([1, 0, 0, 1.]), np.array([1, 0, 0, -1.]), -np.array([1, np.sin(th), 0, np.cos(th)]), -np.array([1, -np.sin(th), 0, -np.cos(th)])]
    g = np.diag([1, -1, -1, -1.]); return sum((K[a]@g@K[b])*(K[c]@g@K[d]) for a, b, c, d in itertools.permutations(range(4)))
for th in (0., .7, np.pi/2):
    s = 4.; t, u = -s*(1 - np.cos(th))/2, -s*(1 + np.cos(th))/2
    print(f"      angle {th:4.2f}: formula {2*(s*s + t*t + u*u):8.4f}, sum over all orders {hand(th):8.4f}")
print("   Never zero: a new wave leaves the place of meeting and arrives after both fronts. Only c = 0 escapes.")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
