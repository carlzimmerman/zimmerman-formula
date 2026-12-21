"""SHO9c. Finite region, higher-derivative terms, growth rates in SI."""
import numpy as np
import scipy.linalg as la


# point mass, x=1/r^2 (r in sqrt(GM/a0)), beta+lambda=0, |A|<<1 (metric response dropped)
def P(x, q):
    return x / (1 + x) * (1 - q * 0.5 * (1 + np.tanh((x - 50) / 8)))


def modes(n, l, q, r0=0.05, r1=0.35):
    r = np.linspace(r0, r1, n + 2)
    h = r[1] - r[0]
    rm = (r[1:] + r[:-1]) / 2
    rn = r[1:-1]
    f = lambda x: P(x, q)
    x = 1 / rm**2
    d = 1e-4 * x
    pp = (f(x + d) - f(x - d)) / (2 * d)
    perp = f(1 / rn**2) * rn**2
    F = lambda s: s**2 * f(1 / s**2)
    W = lambda s: (F(s + 1e-6) - F(s - 1e-6)) / 2e-6 / s**2

    def mat(cr, ct):
        a = cr * rm**2 / h
        return np.diag(a[:-1] + a[1:] + ct * l * (l + 1) * h) - np.diag(a[1:-1], 1) - np.diag(a[1:-1], -1)
    e = la.eigh(mat(pp, perp), mat(W(rm), W(rn)), eigvals_only=True)  # K u = V u / omega^2, V positive
    return 1 / e, W(rm).min(), pp.min()


print("[1] finite region (drop centred at x=50), beta+lambda=0; rates in units of the orbital rate at x=50")
for q in (0.0, 0.2, 0.9):
    for l in (0, 2, 10):
        out = []
        for n in (100, 200, 400):
            w, Wmin, ppm = modes(n, l, q)
            neg = w[w < 0]
            out.append((n, len(neg)) + ((0, 0) if len(neg) == 0 else
                       (round(float(np.sqrt(-neg.max() / 50**1.5)), 2), round(float(np.sqrt(-neg.min() / 50**1.5)), 1))))
        print("  drop %.1f l=%2d  min rho_ph %8.2f  min p' %8.4f | (grid, growing modes, slowest, fastest):" % (q, l, Wmin, ppm), out)
print("  The number of growing modes rises with the grid: the finite region sets no cut-off. drop 0 (p rising): none.")

print("[2] extra +sigma L^2 (D_i a^i)^2 in L: A_eff = A + sigma (Lk)^2; omega^2 Z/k^2 = 4/A_eff - 2; A = -0.04")
for sg in (1, -1):
    for Lk in (0.05, 0.15, 0.19, 0.21, 0.5, 1.0, 1.4, 1.45, 3, 30):
        Ae = -0.04 + sg * Lk**2
        w2 = 4 / Ae - 2
        print("   sigma=%+d Lk=%5.2f A_eff=%9.4f omega^2 Z/k^2=%9.2f %s" % (sg, Lk, Ae, w2, 'UNSTABLE' if w2 < 0 else 'ok'))

G, c, Ms, a0 = 6.674e-11, 2.998e8, 1.989e30, 1e-10
pc, AU, yr = 3.086e16, 1.496e11, 3.156e7
print("[3] growth rates; p = (x/50)^-s near x=50, s=1 -> A_par = 2p' = -0.04")
for name, M in (("galaxy 1e11 Msun", 1e11 * Ms), ("Sun", Ms)):
    r = np.sqrt(G * M / (50 * a0))
    om = np.sqrt(50 * a0 / r)
    R = r * (1 - 1 / np.sqrt(2))
    print(" %s: r(x=50) = %.3e m = %.3g pc = %.4g AU; shell x=50..100 width %.3e m = %.3g pc = %.4g AU; orbital rate %.3e /s"
          % (name, r, r / pc, r / AU, R, R / pc, R / AU, om))
    for s in (0.3, 1, 3):
        g = np.sqrt(2 * (1 + s) / s) * om
        print("   beta+lambda=0, radial, s=%s: rate %.3e /s, e-fold %.4g yr (all waves short against the shell)" % (s, g, 1 / g / yr))
    for lm in (1e-15, 1e-7, 1e-2, 0.04):
        cs = np.sqrt(2.04 * lm / (0.04 * (2 + 3 * lm)))
        for tag, wl in (("shell width", R), ("1% of shell", R / 100)):
            g = 2 * np.pi / wl * c * cs
            print("   lambda=%g |c_s|=%.3g c, wavelength %s: rate %.3e /s, e-fold %.3g yr = %.3g h"
                  % (lm, cs, tag, g, 1 / g / yr, 1 / g / 3600))
    Lmin = 0.2 * R / np.pi
    print("   L needed so that no growing radial wave fits, sqrt|A| R/pi = %.3e m = %.3g pc = %.3g AU" % (Lmin, Lmin / pc, Lmin / AU))
    if name[0] == 'g':
        Lg = Lmin
print("[4] with the galaxy value of L (same L everywhere), (L/size)^2 = %.1e at 1 AU, %.1e for the Sun's radius;" % ((Lg / AU)**2, (Lg / 6.96e8)**2))
print("    static response to a source of size 1/k is 1/(1-A_eff/2): Newtonian gravity is lost for every body smaller than L.")
print("[5] clock term M^2 phi^2 (1/M >= 1 Mpc) shifts A by (M/k)^2 = %.1e at k = pi/(0.49 kpc); 0.04 would be needed." % ((0.49e3 / np.pi / 1e6)**2))
print("[6] neglected J' g psi dphi terms relative to kept ones: g/(k c^2) = %.1e at the shell width." % (5e-9 * 1.5e19 / np.pi / c**2))
