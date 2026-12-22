"""SDA1 addendum: what a catalogue's Sersic half-light semi-major axis means for an exponential disc seen exactly edge-on. An image x K1(x) sech^2(z/h), scale length 1, is fitted with a flattened Sersic model as the NASA-Sloan Atlas does (index 0.5 to 6 free, axis ratio free but not below 0.15), by least squares with equal weight per pixel (sky noise). python3 -B sda1_size.py -> .out. Reads the catalogue's axis ratios and indices, no measured warp."""
import numpy as np, os, sys
from scipy.special import k1, gammaincinv; from scipy.optimize import least_squares; from scipy.ndimage import gaussian_filter
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); O = open(os.path.join(HERE, "sda1_size.out"), "w")
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
D = 0.05; x = (np.arange(-240, 240) + 0.5) * D; z = (np.arange(-80, 80) + 0.5) * D; X, Z = np.meshgrid(x, z, indexing="ij"); A = np.abs(X)
def ser(p, sm): Re, n, ba, am = p; b = gammaincinv(2 * n, 0.5); g = am * np.exp(-b * ((np.sqrt(X ** 2 + (Z / ba) ** 2) / Re) ** (1 / n) - 1)); return gaussian_filter(g, sm / D) if sm else g
def fit(I, sm, lo=0.15):
    best = None
    for s in ((1.5, 0.9, 0.2, 0.4), (1.2, 1.5, 0.25, 0.4)):
        q = least_squares(lambda p: (ser(p, sm) - I).ravel(), s, bounds=((0.3, 0.5, lo, 0), (6, 6, 1, 20)), x_scale=(1, 1, 0.1, 0.5)); best = q if best is None or q.cost < best.cost else best
    return best.x
r0 = fit(ser((1.7, 1.0, 0.3, 1.0), 0.14), 0.14); P(f"known answer: a Sersic image of half-light axis 1.7, index 1, axis ratio 0.3 comes back as {r0[0]:.3f}, {r0[1]:.3f}, {r0[2]:.3f}"); assert abs(r0[0] / 1.7 - 1) < 0.01
for sm in (0.0, 0.14, 0.3):
    for h in (0.1, 0.2, 0.3): I = A * k1(A) / np.cosh(Z / h) ** 2; I = gaussian_filter(I, sm / D) if sm else I; p = fit(I, sm); P(f"blur sigma {sm:.2f}, height {h}: half-light semi-major axis {p[0]:.3f} scale lengths, index {p[1]:.2f}, axis ratio {p[2]:.3f}")
u = np.linspace(1e-6, 40, 400001); L = u * k1(u); c = np.cumsum(L); P(f"for comparison: half of the light along the long axis, all heights counted, lies within {u[np.searchsorted(c, 0.5*c[-1])]:.3f}")
from astropy.io import fits; ED = os.path.join(ROOT, "_external_data", "syn14_warps"); N = np.load(ED + "/measurement/measurement/new_w1.npz"); I_ = np.load(ED + "/sources.npz")["rows"]; c_ = fits.open(ED + "/catalogue/catalogue/warp_match.fits")[1].data[N["warp_match_row"][I_]]; pc = lambda v: np.round(np.percentile(np.asarray(v, float), [5, 16, 50, 84, 95]), 3)
P("the catalogue's names with SERSIC or PETRO:", [k for k in c_.names if "SERSIC" in k.upper() or "PETRO" in k.upper()][:24]); P("real discs, 5, 16, 50, 84, 95 per cent: axis ratio", pc(c_["SERSIC_BA"]), "index", pc(c_["SERSIC_N"])); P("size used by SYN14 over SERSIC_TH50:", pc(N["th50"][I_] / np.asarray(c_["SERSIC_TH50"], float)))
