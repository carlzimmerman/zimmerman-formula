"""Independent check of PGL1. Own formulas and methods; nothing is imported or copied from pgl1.py. kappa = 1/2 stays FITTED.
Run: nice python3 -B audit_pgl1.py        (reads A0ZB3's record and the torque runs kept in CUT2; footings are printed separately, never pooled)"""
import glob, itertools as it, json, math, os
import numpy as np
from scipy.integrate import quad
from scipy.special import binom, erfc, gamma, ive, jv, sici
pi = math.pi; HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..", "..")
c, G, hb, Mpc, yr, AU, SUN = 2.99792458e8, 6.67430e-11, 1.054571817e-34, 3.0856775814913673e22, 3.15576e7, 1.495978707e11, 1.98841e30
RC = 3 * (67.4e3 / Mpc)**2 / (8 * pi * G); RHO = {"canonical": 0.6847 * RC, "alt": RC}; MP = math.sqrt(hb * c / G)

print("1. NUMBER: integral over modes, k^2 dk/(2 pi^2) per volume, energy k/2, three branches, up to k^3 = 6 pi^2 n")
kD = (6 * pi**2)**(1/3); u1 = quad(lambda k: k**3 / (4 * pi**2), 0, kD)[0]; C = 3 * u1; K = C**-0.5
print(f"   C {C:.5f}  kappa {K:.5f}  below 1/2 by {0.5-K:.5f}")

print("2. SPRINGS (same stiffness for all three directions of motion): zero-point energy per grain and branch, hbar c/d")
sc = quad(lambda x: (1 - ive(0, 2 * x**4)**3) * 4 / x**3, 0, 60, limit=400)[0] + 2 / 60**2; sc *= 0.5 / (2 * math.sqrt(pi))    # <sqrt X> = (1/2 sqrt pi) int (1 - <e^-tX>) t^(-3/2) dt, Bessel form, t = x^4
m = np.arange(1, 200001.); p2 = np.cumprod((2 * m - 1) / (2 * m)); bcc = 0.5 * math.sqrt(6) * (4 / 3**1.5)**(1/3) * (1 + (binom(0.5, 2 * m) * p2**3).sum())    # power series in cos x cos y cos z
def grid(N):
    x = np.cos((np.arange(N) + 0.5) * pi / N); a, b, e = x[:, None, None], x[None, :, None], x[None, None, :]
    return 0.5 * math.sqrt(2) * 2**(-1/6) * np.sqrt(3 - a * b - b * e - e * a).mean()
f1, f2 = grid(48), grid(96); fcc = f2 + (f2 - f1) / 15
SPR = {"sc": sc, "bcc": bcc, "fcc": fcc}; Q = {"sc": 1.0, "bcc": 4 / 3**1.5, "fcc": 2**-0.5}
print("   " + "; ".join(f"{l} {SPR[l]:.4f} (three branches: kappa {(3*SPR[l])**-0.5:.4f}, nearest distance {(Q[l]**(4/3)/(3*SPR[l]))**0.5:.4f})" for l in SPR) + f"; Debye {u1:.4f}")

print("3. PAIR ENERGY by Ewald sums, then the whole menu")
Z = np.array(list(it.product(range(-6, 7), repeat=3)), float); Z = Z[(Z**2).sum(1) > 0]; ev = Z[Z.sum(1) % 2 == 0]; sm = Z[(Z % 2 == Z[:, :1] % 2).all(1)]
LAT = {"sc": (Z, Z), "bcc": (sm * 2**(1/3) / 2, ev / 2**(1/3)), "fcc": (ev * 4**(1/3) / 2, sm / 4**(1/3))}; MAD = {}
for l, (R, Kv) in LAT.items():
    r = np.linalg.norm(R, axis=1); k = np.linalg.norm(Kv, axis=1); MAD[l] = 1.5 - 0.5 * ((erfc(math.sqrt(pi) * r) / r).sum() + (np.exp(-pi * k * k) / (pi * k * k)).sum())
menu = {(l, w, b, e, s): math.sqrt((Q[l]**(4/3) if s else 1) / t) for l in Q for w in (0, 1) for b in (1, 2, 3) for e in (-1, 0, 1) for s in (0, 1) for t in [b * (SPR[l] if w else u1) + e * MAD[l]] if t > 0}
print("   per grain, hbar c/d: " + ", ".join(f"{l} {MAD[l]:.5f}" for l in MAD))
for t, sel in (("all", lambda q: True), ("three branches", lambda q: q[2] == 3), ("three branches, no pair energy", lambda q: q[2] == 3 and q[3] == 0)):
    v = np.array([x for q, x in menu.items() if sel(q)]); print(f"   {t}: {len(v)} values, {v.min():.3f} to {v.max():.3f}, factor {v.max()/v.min():.2f}, between 0.40 and 0.60: {100*((v>0.4)&(v<0.6)).mean():.0f} per cent")

print("4. ROWS T3, T4, T5, T7")
push = lambda E, V: -(E(V * 1.0001) - E(V * 0.9999)) / (0.0002 * V) / (E(V) / V)                  # pressure over energy density, -dE/dV
for f, rho in RHO.items():
    d = (C * hb * c / (rho * c * c))**0.25; n = d**-3; W = n * MP / rho; rate = math.sqrt(4 * pi * G * n * MP); lc = 2 * pi * c / rate; a = c * math.sqrt(G * rho)
    w = push(lambda V: C * hb * c / V**(1/3), 1 / n)
    x = kD / d * 52e-6; print(f"   [{f}] rho {rho:.4e}; step {d*1e6:.1f} um; pull/(c sqrt(G rho)) {G*MP/d**2/a:.4f}; weight ratio {W:.2e}; G M/(d c^2) {G*MP/d/c/c:.2e}, product {W*G*MP/d/c/c:.4f} = 1/C {1/C:.4f}; pressure/energy {w:+.4f}")
    print(f"      longest waves e-fold in {1/rate:.0f} s = {1/rate/60:.1f} min; critical wavelength {lc/AU:.2f} AU; at 1.01, 1.1, 2 times it: " + ", ".join(f"{1/rate/60/math.sqrt(1-t**-2):.0f} min" for t in (1.01, 1.1, 2)) + f"; stable only if the pull dies out (exp(-r/L)) within {c/rate/AU:.2f} AU")
    print(f"      point pull at 52 um without modes above the cut-off: {2/pi*(sici(x)[0]-math.sin(x)):.3f} of Newton's; 1/k_D {d/kD*1e6:.1f} um = {hb*c*kD/d/1.602176634e-22:.2f} meV; dark-energy length {(hb*c/(rho*c*c))**0.25*1e6:.0f} um")
    r5 = 0.5 * c / math.sqrt(G * rho); print(f"      light grains (W <= 1, q <= 1): pull <= G rho r, so kappa 1/2 needs r >= {r5/Mpc/1e3:.1f} Gpc (grains of {rho*r5**3/SUN:.0e} suns), kappa 0.354 needs {r5/Mpc/1e3/2**0.5:.1f} Gpc")

print("5. CLASS: kappa^2 = q W s, s = G M/(r c^2)")
rng = np.random.default_rng(11); M, r, q = 10**rng.uniform(-9, 50, 500), 10**rng.uniform(-6, 26, 500), 10**rng.uniform(-1, 30, 500); rho = RHO["alt"]; lhs = (G * M / r**2)**2 / (G * rho * c * c); rhs = q * (M / (rho * q * r**3)) * G * M / (r * c * c)
qr = 1 / (gamma(4/3) * (3 / (4 * pi))**(1/3))**3
print(f"   largest error over 500 random grains {abs(lhs/rhs-1).max():.0e}; q is 1 or less for the three lattices only: diamond {8/3**1.5:.2f}, random grains {qr:.1f}, tight pairs without limit; so s >= 1/8 becomes s >= {1/8/(8/3**1.5):.3f}, {1/8/qr:.3f}, none")
n = RHO["canonical"] / MP; r = math.sqrt(G * MP / (0.5 * c * math.sqrt(G * RHO["canonical"]))); print(f"   counterexample to 'only if' (canonical): Planck grains together as light as dark energy, bound in pairs {r*1e6:.0f} um apart: W = 1, q = {1/(n*r**3):.0e}, s = {G*MP/r/c/c:.0e}, kappa 1/2, and a bound pair does not grow with space (pressure still 0, distance unexplained)")

F0 = 2 * pi * (4 / 15)**(2/3); print(f"   random grains, the lane's rule a0 = 3/<1/noise>, from the noise's characteristic function: kappa {3*K/(2/pi*quad(lambda k: math.exp(-(F0*k)**1.5), 0, 20)[0]):.2f}")
print(f"   controls, so that the rows can also pass: a cell energy that grows with its volume gives {push(lambda V: 7 * V, 2.0):+.4f} in T4; grains as light as dark energy pass T3 and e-fold in " + ", ".join(f"{1/math.sqrt(4*pi*G*x)/yr/1e9:.1f} Gyr ({f})" for f, x in RHO.items()) + "; T5's line is 13.8")

print("6. GROWTH against A0ZB3")
J = json.load(open(os.path.join(ROOT, "closure_2026_12_07", "A0ZB3_a0z_on_halo_free_baryons", "a0zb3.json"))); b, (lo, hi) = J["primary"]["b"], J["primary"]["ci"]
z0 = J["zmed"]; ref = 2 / (math.log(10) * (1 + z0)); s = (hi - lo) / 3.92; t = math.hypot(s, 0.255); up = {k: v["ci"][1] for k, v in J["robustness"].items()}
print(f"   (1+z)^2: {ref:+.3f} at z {z0:.3f}; measured {b:+.3f} [{lo:+.3f}, {hi:+.3f}]: {(ref-b)/s:.2f} errors, {(ref-b)/((hi-b)/1.96):.2f} with the upper half-width; with 0.255 added {(ref-b)/t:.2f}, 95 per cent range up to {b+1.96*t:+.3f}; highest upper end of the other {len(up)} rows {max(up.values()):+.3f}")
E, D = J["residual_slope"]["E_canonical"], J["residual_slope"]["F_canonical"]; print(f"   twelfth row R-k (no galaxy dropped), not used by the lane: residual slope {D['b']:+.3f} [{D['ci'][0]:+.3f}, {D['ci'][1]:+.3f}] for constant a0, {E['b']:+.3f} [{E['ci'][0]:+.3f}, {E['ci'][1]:+.3f}] already for a0 growing as E(z)")

print("7. FORM B")
rng = np.random.default_rng(2); g = 10**rng.uniform(-3, 3, 2000); B = g * g / (g + 1); p = g - B
e1 = abs(np.hypot(g + p, 2) - 2 - B).max(); e2 = abs(np.hypot((g + p) / 2, 1) - 1 - B / 2).max(); nr = quad(lambda s: 2 / (1 + s)**3, 0, np.inf)[0]; mn = quad(lambda s: 2 * s / (1 + s)**3, 0, np.inf)[0]
av = max(abs(quad(lambda s: (x - s) * 2 / (1 + s)**3, 0, x)[0] / (x * x / (1 + x)) - 1) for x in (0.01, 0.5, 1, 7, 90)); go = np.sqrt(B * B + B); e3 = abs(np.hypot(go, 0.5) - 0.5 - B).max()
print(f"   sum of pulls g + p: unit 2 a0 (error {e1:.0e}), coefficient 1 at kappa 1/2; mean (g + p)/2: unit a0 (error {e2:.0e}), coefficient 1/2; K067's older law g^2 = b^2 + a0 b: unit a0/2 (error {e3:.0e}), coefficient 1/4")
print(f"   thresholds: total {nr:.6f}, mean {mn:.6f} a0, average (error {av:.0e})")

print("8. GRAINS WHOSE PULL ALTERNATES IN SIGN (simple cubic, springs of P2)")
N = 14; X = np.array(list(it.product(range(-N, N + 1), repeat=3)), float); X = X[(X**2).sum(1) > 0]; R = np.linalg.norm(X, axis=1); sg = (-1.0)**X.sum(1) * np.prod(np.where(abs(X) == N, 0.5, 1), axis=1)
T3 = np.eye(3) / R[:, None, None]**3 - 3 * X[:, :, None] * X[:, None, :] / R[:, None, None]**5; h = 0
for q in np.vstack([0.05 * np.array([[1, 0, 0], [1, 1, 0], [1, 1, 1]]), np.random.default_rng(4).uniform(-pi, pi, (12, 3))]):
    h = max(h, abs(np.linalg.eigvalsh((T3 * (sg * (np.cos((X * q).sum(1)) - 1))[:, None, None]).sum(0))).max() / (2 - 2 * np.cos(q)).sum())
d = (C * hb * c / (RHO["canonical"] * c * c))**0.25
print(f"   pull over springs, 15 waves of all lengths and directions: at most {h:.1f} G M/(d c^2) = {h*G*MP/(d*c*c):.0e}: long waves carry no net mass and the springs hold the lattice; if inertia takes the sign too it runs away in {d/c/math.sqrt(6):.0e} s")

print("9. THE TORSION BALANCE ITSELF: the 95 runs on record, patterned foils, waves above k_D missing, one free amplitude per harmonic")
D = np.array([l.split()[1:] for l in open(glob.glob(os.path.join(ROOT, "closure_2026_12_20", "CUT2_lab_floor_regrade", "inputs", "*.txt"))[0]) if l.strip() and l[0] != "#"], float)
gap, dg, y, dy = D[:, 0] * 1e-6, D[:, 1] * 1e-6, D[:, 2::2] * 1e-15, D[:, 3::2] * 1e-15; k = np.arange(20, 7e4, 40.)
IN = ((0.65749e-3, 13.0032e-3, 22.9971e-3, 1.4915, 54.33e-6), (1.19856e-3, 13.0046e-3, 22.9980e-3, 1.4895, 98.58e-6)); OUT = ((0.22402e-3, 23.5052e-3, 25.9983e-3, 9.9809, 54.13e-6), (0.40955e-3, 23.5062e-3, 25.9997e-3, 9.9837, 98.62e-6))
def form(n, a, b, beta, nodes):                            # n-fold part of a ring of wedges between radii a and b
    x, w = np.polynomial.legendre.leggauss(nodes); r = (a + b) / 2 + (b - a) / 2 * x; return np.sinc(n * beta / 360) * (jv(n, np.outer(k, r)) * r * w).sum(1) / (a + b)
AMP = [(2 * n * G * p[0][0] * p[1][0] * form(n, *p[0][1:4], m) * form(n, *p[1][1:4], m) * 40, p[0][4], p[1][4]) for n, p, m in ((120, IN, 600), (18, OUT, 200), (54, OUT, 200))]
def newton():
    e = np.exp(-np.outer(gap, k)); a = [A * np.expm1(-k * h1) * np.expm1(-k * h2) / (k * k * h1 * h2) for A, h1, h2 in AMP]; return np.array([(e * v).sum(1) for v in a]).T, np.array([-(e * v * k).sum(1) for v in a]).T
def cut(kc):
    x, w = np.polynomial.legendre.leggauss(160); q = k[k < kc][:, None]; top = np.sqrt(kc**2 - q**2); kz = top * (x + 1) / 2; T = []
    for A, h1, h2 in AMP:
        v = A[:len(q), None] * q / pi * top * w * np.sinc(kz * h1 / 2 / pi) * np.sinc(kz * h2 / 2 / pi) / (q**2 + kz**2); T.append([(v * np.cos(kz * (t + (h1 + h2) / 2))).sum() for t in gap])
    return np.array(T).T
TN, dT = newton(); g = dT * (TN * y / dy**2).sum(0) / (TN**2 / dy**2).sum(0); W = np.linalg.inv(np.array([np.diag(a**2) + b**2 * np.outer(e, e) for a, b, e in zip(dy, dg, g)]))
def chi(T):
    a = np.linalg.solve(np.einsum("ia,iab,ib->ab", T, W, T), np.einsum("ia,iab,ib->a", T, W, y)); r = y - a * T; return np.einsum("ia,iab,ib->", r, W, r)
x0 = chi(TN); near = gap < 1e-4; j = np.argmin(abs(gap - 52.1e-6)); print(f"   Newton: chi2 {x0:.2f} (278.516 on record in CUT2)")
for f, rho in RHO.items():
    T = cut(kD / (C * hb * c / (rho * c * c))**0.25); q = (T / TN)[:, 0]; print(f"   [{f}] chi2 worse than Newton's by {chi(T)-x0:.0f}; but the 120-fold torque at the {gap[j]*1e6:.0f} um gap is {q[j]:.3f} of Newton's, and {q[near].min():.3f} to {q[near].max():.3f} over all gaps below 100 um")
