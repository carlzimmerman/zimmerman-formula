# OWN-079: can a thin hollow shell of calm charge, with nothing inside, rest under its own weight, and up to which Lambda? Units c = a0 = 1, energies in a0^2/(4 pi G).
# Metric -N^2 dt^2 + dr^2/f + r^2 dOmega^2. From the theory's action: N r^2 D = const outside, sqrt(f) y' = -E(D), E = D/(1-D); the push weighs as rho = -W*, p_r = -W; W = ln(1+E) - D, W* = E - ln(1+E).
# Shell: load d just outside, no flux inside; sqrt(f_in) - sqrt(f_out) = d R (1 + y_R); no stress along the shell: jump of sqrt(f)(N'/N + 1/R) = 0.   S > 0: falls in; S < 0: flies apart.
import numpy as np
from scipy.integrate import solve_ivp
def rhs(u, z):
    r = np.exp(u); m, lN, y, c = z; D = min(c / (r * r) * np.exp(-lN), 1 - 1e-13); E = D / (1 - D); f = max(1 - 2 * m / r, 1e-10)
    return [-r**3 * (E - np.log1p(E)), r * (m / r**2 - r * (np.log1p(E) - D)) / f, -r * E / np.sqrt(f), 0.]
def outside(R, d, yR, h, how):
    fi = 1 - (h * R)**2; so = np.sqrt(fi) - d * R * (1 + yR)
    if so <= 1e-6: return None
    m0 = R * (fi - so * so) / 2; z = np.array([m0, 0., yR, d * R * R]); a, b = np.log(R), np.log(R) + 9
    if how == "lib":
        s = solve_ivp(rhs, (a, b), z, rtol=1e-8, atol=1e-11); z = s.y[:, -1]
    else:                                                                                          # second way: own fixed steps, fourth order
        n = 6000; k = (b - a) / n
        for i in range(n):
            u = a + i * k; k1 = np.array(rhs(u, z)); k2 = np.array(rhs(u + k / 2, z + k / 2 * k1)); k3 = np.array(rhs(u + k / 2, z + k / 2 * k2)); k4 = np.array(rhs(u + k, z + k * k3)); z = z + k / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return z[2] - d * R * R * np.exp(-z[1]) / np.exp(b), so, m0
def stress(R, d, h, how="lib"):
    if d * R >= np.sqrt(max(0., 1 - (h * R)**2)): return None                                       # the shell would close space round itself
    a = d * R * (1 + d); A = outside(R, d, a, h, how); k = 0
    while A is None and k < 40: a *= .8; A = outside(R, d, a, h, how); k += 1
    if A is None: return None
    b = a * 1.02 + 1e-9
    for _ in range(40):                                                                             # potential on the shell so that it is zero far away
        B = outside(R, d, b, h, how)
        if B is None: b = (a + b) / 2; continue
        if abs(B[0]) < 1e-8 * max(b, 1e-3): break
        if B[0] == A[0]: return None
        a, A, b = b, B, max(b - B[0] * (b - a) / (B[0] - A[0]), b * .3)
    else: return None
    _, so, m0 = B; W = -np.log1p(-d) - d; si = np.sqrt(1 - (h * R)**2)
    return (m0 / R**2 - R * W - h * h * R) / so + h * h * R / si + (so - si) / R
def largest(R, d, how="lib"):
    s = stress(R, d, 0., how)
    if s is None: return None
    if s <= 0: return 0.
    lo, hi = 0., .999 / R
    for _ in range(18):
        h = (lo + hi) / 2; z = stress(R, d, h, how); lo, hi = (lo, h) if z is None or z < 0 else (h, hi)
    return lo
if __name__ == "__main__":
    print("1. Light shell, no Lambda: stress S against d^3 R (R - 1/3)")
    for R in (.2, 1 / 3, .5, 1.): print(f"   R = {R:.3f}: S = {stress(R, 1e-3, 0.) / 1e-9:+.4f} d^3, by hand {R * (R - 1 / 3):+.4f} d^3")
    print("2. Light shell with Lambda: largest h = c H_L/a0 against d sqrt(1 - 1/(3R)), d = 0.02")
    for R in (.4, .5, 1., 3.): print(f"   R = {R:.1f}: {largest(R, .02):.5f}, by hand {.02 * np.sqrt(1 - 1 / (3 * R)):.5f}")
    print("3. Any load: largest h at which the shell still rests (. = flies apart without any Lambda, x = closes space round itself or has no solution)")
    Rs, ds = (.25, .33, .4, .5, .55, .6, .65, .75, 1., 1.7, 3.), (.05, .1, .2, .4, .6, .7, .8, .85, .9, .95)
    print("   R \\ load " + " ".join(f"{d:6.2f}" for d in ds)); best = (0, 0, 0)
    for R in Rs:
        row = [largest(R, d) for d in ds]; print(f"   {R:6.2f}   " + " ".join("     x" if v is None else ("     ." if v == 0 else f"{v:6.3f}") for v in row)); best = max([best] + [(v, R, d) for v, d in zip(row, ds) if v])
    for step in (.02, .006):                                                                         # climb to the top
        for _ in range(8):
            new = max([best] + [(largest(best[1] + i * step, min(best[2] + j * step, .995)) or 0, best[1] + i * step, min(best[2] + j * step, .995)) for i in (-1, 0, 1) for j in (-1, 0, 1)])
            if new == best: break
            best = new
    h, R, d = best; print(f"   largest: h = {h:.3f} at R = {R:.3f} c^2/a0, load {d:.3f}; second integrator there: {largest(R, d, 'own'):.3f}")
    print(f"4. kappa = 2.894/h: at least {2.8944 / h:.1f} canonical, {2.8944 * np.sqrt(.685) / h:.1f} alt; kappa = 1/2 would need h = {2.8944 / .5:.2f} on canonical, that is a shell inside 1/h = {.5 / 2.8944:.2f} c^2/a0, where every shell flies apart (border 1/3).")
    print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
