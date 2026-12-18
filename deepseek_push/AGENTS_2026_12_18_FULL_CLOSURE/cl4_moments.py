#!/usr/bin/env python3
"""CL4 — exact moments of the TVP one-point law away from the isotropic Gaussian.

kappa_eff/kappa_PT = m2/m1 with m1 = E|A|, m2 = sqrt(E|A|^2), kappa_PT = sqrt(8pi/3)/(2pi),
kappa(3,iso) = 1/2 exactly.  Everything below is quadrature at 40 digits (mpmath) or an exact
hypergeometric form, not Monte Carlo.
"""
import mpmath as mp
import numpy as np
from scipy.special import hyp1f1, gamma as Gamma

mp.mp.dps = 40
KPT = float(mp.sqrt(8 * mp.pi / 3) / (2 * mp.pi))
R3 = np.sqrt(3 * np.pi / 8)


# ---------------------------------------------------------------- exact forms
def kappa_iso_d(d):
    """isotropic d-component Gaussian: m1 = sqrt2 G((d+1)/2)/G(d/2) sigma, m2 = sqrt(d) sigma."""
    m1 = np.sqrt(2) * Gamma((d + 1) / 2) / Gamma(d / 2)
    return (np.sqrt(d) / m1) * KPT


def kappa_noncentral(mu):
    """3-D Gaussian + coherent vector mu*sigma along z (non-central chi_3, exact 1F1)."""
    m1 = np.sqrt(2) * Gamma(2.0) / Gamma(1.5) * hyp1f1(-0.5, 1.5, -0.5 * mu ** 2)
    m2 = np.sqrt(3 + mu ** 2)
    return (m2 / m1) * KPT


def _m1_aniso_np(s):
    """E|A| for a centred Gaussian diag(s), mpmath 40 digits."""
    s = [mp.mpf(float(x)) for x in s]
    f = lambda t: mp.power(t, mp.mpf(-1.5)) * (1 - mp.fprod([(1 + 2 * t * x * x) ** mp.mpf(-0.5) for x in s])) / (2 * mp.sqrt(mp.pi))
    # breakpoints at 1/(2 s_i^2); integrate in log blocks
    pts = sorted({mp.mpf(0), mp.mpf('1e-12')} | {1 / (2 * x * x) for x in s} | {mp.mpf('1e8')})
    tot = mp.mpf(0)
    for a, b in zip(pts[:-1], pts[1:]):
        tot += mp.quad(f, [a, b])
    tot += mp.quad(f, [pts[-1], mp.inf])
    return float(tot)


def kappa_aniso(s):
    return (np.sqrt(sum(np.asarray(s, float) ** 2)) / _m1_aniso_np(s)) * KPT


print("=" * 78)
print("A  canonical value and the isotropic chain")
print("=" * 78)
print(f"  kappa_PT = sqrt(8pi/3)/(2pi) = {KPT:.12f}")
print(f"  kappa(3, isotropic)          = {kappa_iso_d(3):.12f}   (must be 1/2)")
print(f"  d-table kappa(d): " + ", ".join(f"d={d}:{kappa_iso_d(d):.6f}" for d in range(1, 7)))
print(f"  d-table Dlog10(a0): " + ", ".join(f"d={d}:{np.log10(kappa_iso_d(d)/0.5):+.6f}" for d in range(1, 7)))
h = 1e-3
dk = (kappa_iso_d(3 + h) - kappa_iso_d(3 - h)) / (2 * h)
print(f"  dkappa/dd at d=3 (analytic FD) = {dk:+.7f}   (K8 quotes -0.0132403)")

print()
print("=" * 78)
print("B  anisotropy (volume preserving: sigma_z = 1+eps, sigma_perp = (1+eps)^-1/2)")
print("=" * 78)
print("   eps    kappa_eff/kappa    Dlog10 a0 [dex]")
rows = []
for eps in (-0.9, -0.5, -0.2, 0.0, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0, 20.0, 100.0):
    s = np.array([(1 + eps) ** -0.5, (1 + eps) ** -0.5, 1 + eps])
    k = kappa_aniso(s)
    rows.append((eps, k))
    print(f"  {eps:6.2f}   {k/0.5:12.8f}    {np.log10(k/0.5):+.8f}")
for eps in (0.05, 0.1, 0.2):
    k1 = kappa_aniso(np.array([(1 + eps) ** -0.5] * 2 + [1 + eps]))
    c2 = np.log10(k1 / 0.5) / eps ** 2
    print(f"  small-eps: eps={eps}: Dlog10/eps^2 = {c2:+.6f} (K8 c2 = 1/15 -> {1/15/np.log(10):+.6f})")
print(f"  pancake limit (eps->-1) -> d=2 value {np.log10(kappa_iso_d(2)/0.5):+.6f} dex")
print(f"  needle  limit (eps->inf) -> d=1 value {np.log10(kappa_iso_d(1)/0.5):+.6f} dex   <-- UPWARD CEILING")

print()
print("=" * 78)
print("C  coherent mean field (non-central chi_3, exact)")
print("=" * 78)
print("    mu     kappa_eff/kappa   Dkappa/kappa     Dlog10 a0 [dex]")
for mu in (0.0, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0):
    k = kappa_noncentral(mu)
    print(f"  {mu:6.2f}   {k/0.5:14.9f}   {k/0.5-1:+.4e}   {np.log10(k/0.5):+.9f}")
print("  mu^2 terms cancel; fit of the mu^4 coefficient near 0:")
for mu in (0.05, 0.1, 0.2):
    k = kappa_noncentral(mu)
    print(f"     mu={mu}: (k/k0-1)/mu^4 = {(k/kappa_noncentral(0)-1)/mu**4:+.6f}"
          f"   (K8 leading -1/180 = {-1/180:+.6f})")
print(f"  monotone decreasing: " +
      str(all(kappa_noncentral(a) > kappa_noncentral(b) for a, b in zip([0, .1, .2, .5, 1, 2, 5], [.1, .2, .5, 1, 2, 5, 10]))))
print(f"  total variation over mu in [0,inf): kappa: {kappa_noncentral(0):.6f} -> {kappa_noncentral(1e6):.6f}"
      f"  ({np.log10(kappa_noncentral(1e6)/kappa_noncentral(0)):+.4f} dex)")

print()
print("=" * 78)
print("D  variance / field mass / coth: the ratio is sigma-free (analytic)")
print("=" * 78)
print("  m1 and m2 both scale linearly in sigma -> m2/m1 independent of sigma, of the mass m_A")
print("  (sigma^2 = hbar/(2 m_A) coth(hbar omega/2k_BT)) and of any coth factor. dln kappa/dln sigma = 0.")

print()
print("=" * 78)
print("E  the Gibbs-state window: a 6 x 9 grid over (anisotropy, coherent mean)")
print("=" * 78)


def m1_aniso_shift(s, m0):
    s = [mp.mpf(float(x)) for x in s]
    m0 = mp.mpf(float(m0))
    f = lambda t: t ** mp.mpf(-1.5) * (1 - mp.fprod([(1 + 2 * t * x * x) ** mp.mpf(-0.5) for x in s])
                                       * mp.exp(-t * m0 * m0 / (1 + 2 * t * s[2] ** 2))) / (2 * mp.sqrt(mp.pi))
    pts = sorted({mp.mpf('1e-14')} | {1 / (2 * x * x) for x in s} | {mp.mpf('1e8')})
    tot = mp.mpf(0)
    for a, b in zip(pts[:-1], pts[1:]):
        tot += mp.quad(f, [a, b])
    return float(tot + mp.quad(f, [pts[-1], mp.inf]))


best, worst = -9.0, 9.0
for eps in (-0.99, -0.9, -0.5, 0.0, 0.5, 1.0, 3.0, 10.0, 1e3):
    for mu in (0.0, 0.1, 0.5, 1.0, 3.0, 10.0):
        s = [(1 + eps) ** -0.5, (1 + eps) ** -0.5, 1 + eps]
        m2v = np.sqrt(sum(x * x for x in s) + mu * mu)
        d = np.log10((m2v / m1_aniso_shift(s, mu)) * KPT / 0.5)
        best, worst = max(best, d), min(worst, d)
print(f"  max over the 54-point grid: {best:+.6f} dex  (attained only as eps->inf)")
print(f"  min over the grid:          {worst:+.6f} dex")
print(f"  rigorous lower bound (m2 >= m1 by Cauchy-Schwarz): {np.log10(KPT/0.5):+.6f} dex")
print(f"  upper bound (d=1, half-normal):                     {np.log10(kappa_iso_d(1)/0.5):+.6f} dex")
print(f"  window width {np.log10(kappa_iso_d(1)/0.5)-np.log10(KPT/0.5):.4f} dex;"
      f" observed span 0.271 dex = {0.271/(np.log10(kappa_iso_d(1)/0.5)-np.log10(KPT/0.5)):.2f} windows")
