"""ELAST-074: steady tension of a bundle that is renewed as space grows. python3 -B ELAST-074.py
Unit: a0^2/(4 pi G). L = stretch = exp(H t), x = L - 1, share whole 1/L, pull per fibre x/L."""
import numpy as np
from scipy.integrate import quad
kap = lambda s: np.sqrt(4 * np.pi / s)
work = lambda L: L - 1 - np.log(L)            # work put in
held = lambda L: (L - 1) ** 2 / (2 * L)       # still held by whole fibres
age = lambda f, b=1.: quad(lambda t: 3 * np.exp(-3 * t) * f(b * np.exp(t)), 0, 60, limit=400)[0]   # H = 1: it drops out
T = lambda b=1.: age(lambda L: L * (1 - 1 / L) / 3, b)
# second way: random births followed one by one, fibres in random directions, stress tensor averaged
rng = np.random.default_rng(7); n = 4_000_000
L = np.exp(-np.log(rng.random(n)) / 3); u = rng.normal(size=(3, n)); u /= np.sqrt((u ** 2).sum(0))
S = np.array([[np.mean((L - 1) * u[i] * u[j]) for j in range(3)] for i in range(3)])
print("A. Fibres born unstretched, all directions, one unit of fibre energy per volume in all")
print(f"   tension by ages {T():.5f} (exact 1/6), by 4 million random fibres {np.trace(S)/3:.4f}, largest shear {np.abs(S-np.diag(np.diag(S))).max():.4f}")
print(f"   energy: work put in {age(work):.5f} (exact 1/6), held by whole fibres {age(held):.5f} (exact 1/8), lost in breaking {age(lambda L: work(L)-held(L)):.5f} (exact 1/24)")
print(f"   whole fibres alone: tension/energy = {T()/age(held):.4f}, so w = -4/3 and the books do not balance.")
print("   With the lost energy kept as something that dilutes:")
loss = 3 * age(lambda L: work(L) - held(L))
for nm, w in (("cold dust", 0.), ("radiation", 1 / 3)):
    e = loss / (3 * (1 + w)); E = age(held) + e; P = T() - w * e
    print(f"      {nm:10s} energy {E:.5f}  tension {P:.5f}  kappa {kap(E):.2f}")
print("   So w = -1 comes out whenever energy is conserved and births are free: a steady density in growing space has no other choice.\n")
print("B. Other readings of the same premise")
row = lambda n, s: print(f"   {n:66s} {s:8.4f}   kappa {kap(s):6.2f}")
row("one unit for each of three directions", 3 * T())
row("one unit per volume of fibres still whole", T() / age(lambda L: 1 / L))
row("threshold in ln(stretch) instead of stretch - 1", quad(lambda q: np.exp(-3 * q) * q / (1 + q), 0, 50)[0])
row("ceiling: every fibre at its greatest pull from birth, one unit", quad(lambda t: np.exp(-2 * t), 0, 50)[0])
row("ceiling, three units", 3 * quad(lambda t: np.exp(-2 * t), 0, 50)[0])
for b in (1.5, 2., 4., 10.): row(f"born with stretch {b:4.1f} (exact b/2 - 1/3; births then cost {work(b):.3f})", T(b))
print(f"   kappa = 1/2 asks for {16*np.pi:.1f} units, so birth at stretch {2*(16*np.pi+1/3):.0f}.")
print("   Volume of the medium kept: it cannot swell, so no fibre is stretched, tension 0 and no scale.\n")
print("C. How long to get steady (share of the final 1/6 reached after N e-folds from a fresh start)")
print("   " + "  ".join(f"N={N}: {quad(lambda t: np.exp(-3*t)*(np.exp(t)-1),0,N)[0]*6:.2f}" for N in (.25, .5, 1, 2, 3)) + "\n")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
