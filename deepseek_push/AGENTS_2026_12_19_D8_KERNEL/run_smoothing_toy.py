"""
Existence check for a *nonlocal* (integral-kernel) reading, which the record
does not contain: smooth the source over a fixed length L and let
    a0_eff(x) = a0 * (rho_smooth(x)/rho_ref)^(1/2)          (the record's one square root)
then ask what slope dlog10 a0_eff / dlog10 Sigma the kernel produces for
exponential disks at fixed mass.  L = 0.5, 1, 2 kpc; also solve for the L that
would give the observed +0.1312.

rho_smooth(x) = int rho(x') W(|x-x'|/L) d^3x'  (normalised 3-D Gaussian).
"""
import numpy as np
import json

G = 4.300917e-6
A0 = 2888.42


def rho_disk(R, z, M, Rd, h):
    Sig = M / (2 * np.pi * Rd**2) * np.exp(-R / Rd)
    p = 1 / (4 * h * np.cosh(z / (2 * h))**2)
    return Sig * p


def smooth_rho(Rq, M, Rd, h, L, nR=400, nz=200):
    """3-D Gaussian smoothing of an axisymmetric disk at (R=Rq, z=0)."""
    Rs = np.linspace(0, 12 * Rd, nR)
    zs = np.linspace(-8 * h, 8 * h, nz)
    RR, ZZ = np.meshgrid(Rs, zs, indexing="ij")
    rho = rho_disk(RR, ZZ, M, Rd, h)
    dR = Rs[1] - Rs[0]
    dz = zs[1] - zs[0]
    # 3-D distance between (Rq,0,0) and (R',0,z') averaged over azimuth
    # |x-x'|^2 = Rq^2 + R'^2 - 2 Rq R' cos(phi) + z'^2 ; Gaussian smoothing is
    # separable only in Cartesian, so integrate the azimuth numerically.
    ph = np.linspace(0, 2 * np.pi, 64, endpoint=False)
    W = np.zeros_like(rho)
    for p in ph:
        d2 = (Rq**2 + RR**2 - 2 * Rq * RR * np.cos(p) + ZZ**2)
        W += np.exp(-0.5 * d2 / L**2)
    W /= (2 * np.pi)**1.5 * L**3 * len(ph)
    return float((rho * W * 2 * np.pi * RR).sum() * dR * dz)


print("=" * 78)
print("nonlocal-kernel existence check: a0_eff = a0 (rho_smooth/rho_ref)^(1/2)")
print("=" * 78)
OUT = {}
for L in (0.5, 1.0, 2.0, 4.0):
    rows = []
    for Rd in (1.0, 1.6, 2.5, 4.0, 6.0):
        h = 0.1 * Rd
        M = 1e10
        RS = np.logspace(np.log10(0.5 * Rd), np.log10(4 * Rd), 7)
        vals = [smooth_rho(r, M, Rd, h, L) for r in RS]
        # a0_eff at fixed M but with the *same* reference: use the density at
        # (R=Rd) of the median galaxy as rho_ref, so absolute values are arbitrary
        a = np.sqrt(np.array(vals))
        rows.append((M / (2 * np.pi * Rd**2), float(np.mean(np.log10(a)))))
    x = np.log10([r[0] for r in rows])
    y = np.array([r[1] for r in rows])
    A = np.vstack([x, np.ones_like(x)]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    e = np.sqrt(np.diag(np.linalg.inv(A.T @ A)) *
                np.sum((y - A @ c)**2) / (len(x) - 2))
    print(f"  L = {L:4.1f} kpc : slope dlog a0_eff/dlog Sigma = {c[0]:+.4f} +- {e[0]:.4f}"
          f"   (observed +0.1312 +- 0.0345)")
    OUT[f"L{L}"] = [float(c[0]), float(e[0])]

# what L would give 0.1312?
Ls = np.array([0.2, 0.3, 0.5, 0.7, 1.0])
sl = []
for L in Ls:
    rows = []
    for Rd in (1.0, 1.6, 2.5, 4.0, 6.0):
        h = 0.1 * Rd
        RS = np.logspace(np.log10(0.5 * Rd), np.log10(4 * Rd), 7)
        a = np.sqrt(np.array([smooth_rho(r, 1e10, Rd, h, L) for r in RS]))
        rows.append((1e10 / (2 * np.pi * Rd**2), float(np.mean(np.log10(a)))))
    x = np.log10([r[0] for r in rows]); y = np.array([r[1] for r in rows])
    A = np.vstack([x, np.ones_like(x)]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    sl.append(c[0])
sl = np.array(sl)
print("\n  slope vs L:", dict(zip(Ls.tolist(), np.round(sl, 4).tolist())))
if sl.min() > 0.1312:
    print("  no L in [0.2,1.0] kpc gives as SHALLOW a slope as the observed 0.1312"
          " -- the smoothing kernel overshoots")
else:
    Lneed = np.interp(0.1312, sl[::-1], Ls[::-1])
    print(f"  slope 0.1312 requires L ~ {Lneed:.2f} kpc")
OUT["Ls"] = Ls.tolist(); OUT["slopes"] = sl.tolist()
json.dump(OUT, open("d8_smoothing.json", "w"), indent=1)
