"""Exact facts about the law's shape met while writing and working the routes. They concern the SHAPE only; none of them fixes a0 or kappa. python3 -B shape_facts.py
Law: g_N = g^2/(a0 + g). Push: E/(1+E) = D, E = push over a0, D = 4 pi G |P|/a0."""
import numpy as np, sympy as sp
rng = np.random.default_rng(3); x = sp.symbols("x", positive=True)
print("1. Seven systems that follow the law's shape exactly (theory | drawn at random or followed step by step | law)")
for lam in (.2, .5, .8):                                                                    # queue with one server: flow/capacity = D, mean number waiting or served = E
    n = 0; T = np.zeros(2); t = 0; a, s = rng.exponential(1 / lam, 400000), rng.exponential(1, 400000); A = np.cumsum(a); dep = np.empty_like(A); last = 0.
    for i in range(len(A)): last = max(last, A[i]) + s[i]; dep[i] = last
    L = (dep - A).sum() / A[-1]; print(f"   queue, one server (CHANCE-035):          load D = {lam}: mean number E = {lam / (1 - lam):.3f} | {L:.3f} | D/(1-D) = {lam / (1 - lam):.3f}")
for y in (.25, 1., 4.):                                                                     # rods of length 1 on a line under pressure y: gaps are exponential with mean 1/y
    gap = rng.exponential(1 / y, 400000); print(f"   hard rods on a line (SOFT-033):          pressure E = {y}: filled share D = {y / (1 + y):.3f} | {1 / (1 + gap.mean()):.3f} | E/(1+E) = {y / (1 + y):.3f}")
for y in (.25, 1., 4.):                                                                     # fibres whose breaking stretch has the spread P(>s) = 1/(1+s)
    b = 1 / rng.random(400000) - 1; print(f"   bundle of breaking fibres (ELAST-035):   stretch E = {y}: load D = {y / (1 + y):.3f} | {y * (b > y).mean():.3f} | E/(1+E) = {y / (1 + y):.3f}")
for z in (.1, 1., 10.):                                                                     # strengths = eigenvalues of X X^T / n for a square random matrix
    with np.errstate(all="ignore"): ev = np.concatenate([np.linalg.svd(rng.standard_normal((400, 400)), compute_uv=False) ** 2 / 400 for _ in range(6)])
    g = (z + np.sqrt(z * z + 4 * z)) / 2; print(f"   average over square random matrices (CHANCE-001): g_N/a0 = {z}: g_N/g = {(np.sqrt(z * z + 4 * z) - z) / 2:.3f} | {(z / (z + ev)).mean():.3f} | law {z / g:.3f}")
for E in (.25, 1., 4.):                                                                     # walker that always moves at c, turns back at rate r = 1/2, and turns toward the pull at the extra rate g/c (a0 = 2 r c = 1)
    T = 400000; up = rng.exponential(1 / .5, T).sum(); down = rng.exponential(1 / (.5 + E), T).sum(); print(f"   walker that always moves at light speed (CHANCE-089): pull E = {E}: mean speed over c D = {E / (1 + E):.3f} | {(up - down) / (up + down):.3f} | E/(1+E) = {E / (1 + E):.3f}")
F = lambda f, N: -(np.log(1 - f) + (1 - 1 / N) * f); print("   osmotic pressure of endless chains without preference for their solvent, Flory (CRIT-085): filled share 0.2, 0.5, 0.8:", ", ".join(f"{F(f, 1e9):.4f}" for f in (.2, .5, .8)), "| push energy at D = 0.2, 0.5, 0.8:", ", ".join(f"{-np.log(1 - f) - f:.4f}" for f in (.2, .5, .8)), "| chains of 100 links:", ", ".join(f"{F(f, 100):.4f}" for f in (.2, .5, .8)))
print("   distance now and distance then in empty space that expands (OWN-077), units c/H: a light ray followed in 400,000 steps")
for te in (-.1, -.7, -2.):
    t = np.linspace(te, 0, 400001); dt = t[1] - t[0]; now = np.exp(-(t[:-1] + dt / 2)).sum() * dt; then = now * np.exp(te); print(f"      E = distance now = {now:.4f}: D = distance when the light left = {then:.4f}, E/(1+E) = {now / (1 + now):.4f}; push energy ln(1+E) - E/(1+E) = {np.log1p(now) - now / (1 + now):.4f}, light's way minus distance then = {-te - then:.4f}; partner energy E - ln(1+E) = {now - np.log1p(now):.4f}, distance now minus light's way = {now + te:.4f}")
print("      The cap D = 1 is the event horizon. If a distance is read as the vacuum's pull H^2 x distance, the unit is a0 = c H_L, kappa = 2.89: 5.8 times too large at kappa = 1/2. A match of shape (one exponential), not evidence.")
w = -sp.log(1 - x) - x; print("2. The push energy in units a0^2/(4 pi G), x = size of the flux:", sp.series(w, x, 0, 6)); print("   It has a third power of the SIZE of the flux. A smooth action expanded about empty space has even powers only, so it can never give it.")
z = sp.symbols("z", positive=True); d2 = sp.simplify(sp.diff(w.subs(x, sp.sqrt(z)), z, 2)); print("3. Second slope in x^2:", d2, "> 0 for 0 < x < 1: bends up. A healthy hidden scalar that sets the push's strength always makes it bend down (OWN-020)."); print("4. How much energy is asked for: rho_DE c^2 over a0^2/(4 pi G) = 4 pi/kappa^2 =", ", ".join(f"{4 * np.pi / k ** 2:.0f} at kappa = {k}" for k in (.83, .5, .29)), "\n   So any chain in which the vacuum holds about ONE unit of the push's own energy misses, whatever its details.")
print("5. Mirror: the partner energy is the push energy at minus the load, E - ln(1+E) = w(-E):", sp.simplify((x - sp.log(1 + x)) - w.subs(x, -x)) == 0, "; and (1 + E)(1 - D) = 1. As the flux has a size and no sign, this is an identity of the formula and not a symmetry of the push.")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
