#!/usr/bin/env python3
"""LCC16: the galaxy as it stands in the Lean proof (LCC16_Prof, _Flux, _Ball, _Halo), checked by numbers in another way: slopes by differences along r, not by the formulas for slopes used in the proof.
Made after the freeze and after the proof. It is not the galaxy of lcc16_known.py: there the pull is even from r = 1 to 4, here it grows in step with r out to 17/5, because that is shorter to prove. Both fit the frozen words.
Usage: python3 -I lcc16_lean_galaxy.py [MUTATE]   (MUTATE: wrong formulas; lines must fail)"""
import sys
import numpy as np
BAD = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
a, D0, eps = 5e-7, .0741, .003             # c = 1, 4 pi G = 1
g, R = a / 10, 17 / 5; C = g * R ** 3; edge = a * D0 / (1 - D0); door = a * D0
flux = lambda E: np.maximum(D0, E / (1 + E)) + eps * E
def slope(p):                              # the push rule turned round by halving
    lo, hi = np.zeros_like(p), np.full_like(p, 10.)
    for _ in range(90):
        m = (lo + hi) / 2; b = flux(m) < p / a; lo, hi = np.where(b, m, lo), np.where(b, hi, m)
    return np.where(p / a <= D0, 0, a * hi)
r = np.linspace(1e-4, 12, 1200001); h = r[1] - r[0]
phi = np.where(r <= R, g * (r ** 2 - 3 * R ** 2) / 2, -C / r)
n, f = 1 + phi / 2, 1 - phi / 2
E = np.sqrt(np.clip(r, 1, 2) ** 2) / (10 * (1 + g * (np.clip(r, 1, 2) ** 2 - 3 * R ** 2) / 4) * (1 - g * (np.clip(r, 1, 2) ** 2 - 3 * R ** 2) / 4) ** (2 if BAD else 3))
rc = np.clip(r, 1, 2); nc, fc = 1 + g * (rc ** 2 - 3 * R ** 2) / 4, 1 - g * (rc ** 2 - 3 * R ** 2) / 4
p = g * fc / nc * (1 / (1 + E) + eps) * 8 / np.maximum(r, 2) ** 3      # flux over r
load = p * r / f ** 4; s = slope(load)
W = np.array([np.trapezoid(slope(np.linspace(0, x, 4001)), np.linspace(0, x, 4001)) if hasattr(np, "trapezoid") else np.trapz(slope(np.linspace(0, x, 4001)), np.linspace(0, x, 4001)) for x in load[::4000]]); W = np.interp(r, r[::4000], W)
d = lambda F: np.gradient(F, h, edge_order=2)
calm = d(r ** 3 * p) / r ** 2              # the charge the flux runs into
near = lambda z, q=4 * h: np.abs(r - z) > q
ok = near(1) & near(2) & near(R) & (r > .05)
calm = np.where(r > 2 + 4 * h, 0, calm)
ordi = np.where(r < R, f * (3 * g * (4 / 3 if BAD else 1) - f ** 5 * W) - calm, 0)
Y1 = -n * f * s                            # the slope of the push's potential along r
out = []
def say(good, text): out.append(bool(good)); print("PASS" if good else "FAIL", text)
I = lambda F, m: float(((F[1:] + F[:-1]) / 2 * h)[m[1:] & m[:-1]].sum())

lap = -d(r ** 2 * d(phi)) / r ** 2 / 2     # of f = 1 - phi/2; taken from phi, or the differences drown in rounding
pull = d(phi / f)                          # of n/f = 1 + phi/f
miss = np.abs(-2 * lap - (ordi + calm) / f - f ** 5 * W)[ok].max() / (3 * g)
say(miss < 1e-3, f"the clock's own equation: off by at most {miss:.0e} of its greatest term")
shell = (r > 1.001) & (r < 1.999)
say(np.abs(pull + Y1)[shell].max() < 1e-6 * g, f"from r = 1 to 2 pull and push on the calm charge cancel to {np.abs(pull + Y1)[shell].max() / g:.0e} of the pull")
say(s[shell].min() > edge and calm[shell].min() > 0 and ordi[shell].min() > 0, f"there the push grows from {s[shell].min() / a:.3f} to {s[shell].max() / a:.3f} a0, above the edge at {edge / a:.4f}; calm density {calm[shell].min() / g:.2f} to {calm[shell].max() / g:.2f}, ordinary {ordi[shell].min() / g:.2f} to {ordi[shell].max() / g:.2f}, of 3 in all")
say(calm[ok].min() > -1e-3 * g and ordi[ok & (r < R)].min() > .05 * g, f"no density below zero: least ordinary density {ordi[ok & (r < R)].min() / g:.2f} of 3")
end = r[np.nonzero(s > 0)[0][-1]]
say(end < 4 and load[r > R].max() < door, f"the push ends at r = {end:.2f}; matter ends at 3.4")
w = 1 / np.sqrt(1 + r ** 2)
weak = max(np.abs(phi / 2).max(), (np.abs(d(phi)) / 2 / w)[ok].max(), (p * r / w).max(), (s / w).max(), ((ordi + calm) / w ** 2)[ok].max())
say(weak < 1e-5, f"weak: ep = {weak:.1e}, against 1e-5 stated in S1 and 1e-3 allowed by LCC14")

# the ripple: drift w(r) and turning th(r) times (-x2, x1, 0)
q = r ** 2; bump = lambda t: np.where(t > 0, np.exp(-1 / np.maximum(t, 1e-9)), 0)
x = 1 - (np.abs(q - 2.5) - .5) / .5; w0 = np.where(np.abs(q - 2.5) <= .5, 1, bump(x) / (bump(x) + bump(1 - x)))
H = f ** 7 / (2 * n) / 4
qq = -2 * (d(w0) / (2 * r)) * H; T = 5 * qq + r * d(qq)
th = np.where(calm > 0, -w0 - (ordi * w0 + (1 if BAD else 2) * T * n / f ** 5) / np.maximum(calm, 1e-12), 0)
lhs = -2 * d(r ** 4 * H * d(w0)) / r ** 4; rhs = -(f ** 5 / n) * (ordi * w0 + calm * (w0 + th))
m = (r > 1.15) & (r < 1.95)
say(np.abs(lhs - rhs)[m].max() < 1e-4 * np.abs(lhs)[m].max(), f"the drift's equation: the shear's spread and matter's flow agree to {np.abs(lhs - rhs)[m].max() / np.abs(lhs)[m].max():.0e}")
i = np.argmin(np.abs(q - 2.5)); go = w0 + th; top = np.abs(th)[m].max()
say(abs(w0[i] - 1) < 1e-9 and go[i] < 0, f"in the middle of the shell the drift is 1 and the calm charge moves at {go[i]:.2f} against the slices")
turn = np.sign(np.where(np.abs(th) > 1e-3 * top, th, 0)) * (r > 1.2) * (r < 1.9); cut = np.nonzero(np.diff(turn))[0]; parts = [(r[x + 1], r[y], turn[y]) for x, y in zip(cut[:-1], cut[1:]) if turn[y] != 0]
spin = I((ordi * w0 + calm * go) * r ** 4, m); most = I(np.abs(ordi * w0 + calm * go) * r ** 4, m)
say(len(parts) == 4 and abs(spin) < 1e-3 * most, f"but it turns {top:.0e} times as fast in four thin layers: " + ", ".join(f"r = {x:.2f} to {y:.2f} {'one way' if z > 0 else 'the other'}" for x, y, z in parts) + f"; all spins together come to {abs(spin) / most:.0e} of what they add up to one by one")
on = r[s > 0]; print(f"     the push is on from r = {on[0]:.2f} to {on[-1]:.2f}, above its edge from r = {r[s > edge][0]:.2f} to {r[s > edge][-1]:.2f}")

mass = lambda F, z: I(F * r ** 2, r < z)
law = lambda go: (lambda b: (b + np.sqrt(b * b + 4 * b)) / 2)(go)      # g^2/(1 + g) = go, eps left out
rows = []
for z in (1.0, 1.5, 2.0, 3.4, 8.0):
    t, o = mass(ordi + calm, z) / z ** 2 / a, mass(ordi, z) / z ** 2 / a; rows.append((z, t, law(o)))
say(all(abs(t / l - 1) < .05 for z, t, l in rows[:3]), "the pull, and the pull the law asks of the ordinary matter inside, in a0: " + "; ".join(f"r = {z:g}: {t:.3f}, {l:.3f}" for z, t, l in rows))
share = mass(ordi, 4) / mass(ordi + calm, 4)
for A, name in ((1.13e-10, "alt"), (9.36e-11, "canonical")):
    L = a * 2.99792458e8 ** 2 / A
    fall = 1 / np.sqrt((ordi + calm)[ok].max()) * L / 2.99792458e8 / 3.15576e7 / 1e6
    print(f"     {name}, a0 = {A:.3g} m/s^2: the unit of length is {L / 3.0857e19:.1f} kpc, the mass {mass(ordi + calm, 4) * 2.99792458e8 ** 2 * L / 6.6743e-11 / 1.98841e30:.1e} suns, {share:.2f} of it ordinary; one over the root of 4 pi G times the density is {fall:.0f} million years")
print(f"\n{sum(out)} of {len(out)} pass")
print("Termination line: LCC16; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.")
sys.exit(0 if all(out) else 1)
