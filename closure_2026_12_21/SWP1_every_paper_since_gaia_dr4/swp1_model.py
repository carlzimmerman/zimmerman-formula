"""The Milky Way model form of arXiv:2612.27403 as printed: bulge 1.2e10 (a point), exponential disc 5e10 (scale 3 kpc assumed), standard halo with M200 for H0 = 67.6. Shared by swp1.py and swp1_counts.py."""
import numpy as np
from scipy.special import iv, kv
GK = 4.30091e-6; RHO = 3 * .0676 ** 2 / (8 * np.pi * GK); m_ = lambda x: np.log1p(x) - x / (1 + x)
def halo(M, c, r): return M * m_(r * c / (3 * M / (800 * np.pi * RHO)) ** (1 / 3)) / m_(c)
def disc(r, M=5e10, d=3.): y = r / (2 * d); return M * (1 - (1 + r / d) * np.exp(-r / d)), 2 * GK * M / d * y * y * (iv(0, y) * kv(0, y) - iv(1, y) * kv(1, y))
