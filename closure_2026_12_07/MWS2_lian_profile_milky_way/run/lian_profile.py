"""MWS2: the Lian+2025 (arXiv:2508.13665) Milky Way stellar density, built as frozen in MWS2_CRITERIA.md section 2.
Units: R, z in kpc; density in Msun/kpc^3 (the record's units). Lian's own Galactocentric R (R0 = 8.2) is used as published.

  Sigma_tot(R): Fig. 2 total (living stars + remnants) annulus values at R = 0.5 ... 16.5 kpc (lian2025_fig2_profile.csv,
                read from the figure's vector paths), recalibrated x 31.563 / 43.218 as the paper does; log-linear between
                bin centres; beyond 16.5 kpc the paper's outer exponential, h_R = 2.1 kpc.
  disc:         Sigma_tot for R >= 4 kpc; inside 4 kpc the paper's own bulge split: the log-linear fit to the 4-7 kpc
                profile extended inward (bin centres 4.5, 5.5, 6.5).
  bulge:        M = 0.673e10 (paper), in the record's Binney & McMillan / McMillan 2017 bulge shape (the shape the paper
                itself uses for its rotation curve).
  vertical:     the paper's Table 1 asymmetric exponential, N/S scale heights averaged: thin h 0.265 kpc, rho0 0.036;
                thick h 0.705 kpc, rho0 0.0042 Msun/pc^3 -> thick share 5.922 / 25.002 of Sigma; same at every R (no
                flaring is given); remnants follow the living stars.
"""
import math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_d = np.genfromtxt(os.path.join(HERE, "lian2025_fig2_profile.csv"), delimiter=",", skip_header=2)
RECAL = 31.563 / 43.218
R_BIN = _d[:, 0]
LOGS = _d[:, 1] + math.log10(RECAL)                  # log10 Msun/pc^2, recalibrated
H_OUT = 2.1
_inner = (R_BIN >= 4.0) & (R_BIN <= 7.0)
FIT = np.polyfit(R_BIN[_inner], LOGS[_inner], 1)      # log10 Sigma_disc = FIT[0] R + FIT[1] inside 4 kpc
M_BULGE = 0.673e10
H_THIN, H_THICK = 0.265, 0.705
S_THIN, S_THICK = 2 * 0.036 * 265.0, 2 * 0.0042 * 705.0   # Msun/pc^2 at R0 (Table 1)
F_THICK = S_THICK / (S_THIN + S_THICK)
PC2 = 1e6
# the record's bulge shape (CFG514: McMillan 2017 Table 3 / Binney & McMillan)
ALPHA_B, R0_B, RCUT_B, Q_B = 1.8, 0.075, 2.1, 0.5


def _bulge_shape(R, z):
    rp = np.maximum(np.sqrt(R * R + (np.abs(z) / Q_B) ** 2), 1e-7)
    return 1.0 / (1 + rp / R0_B) ** ALPHA_B * np.exp(-(rp / RCUT_B) ** 2)


def _bulge_unit_mass():
    # integral of the unit-amplitude shape (oblate: volume factor q), radial integral on a fine log grid
    r = np.logspace(-6, 1.5, 200001)
    f = 1.0 / (1 + r / R0_B) ** ALPHA_B * np.exp(-(r / RCUT_B) ** 2)
    return float(4 * math.pi * Q_B * np.trapz(f * r * r, r))


RHO0_BULGE = M_BULGE / _bulge_unit_mass()           # Msun/kpc^3


def sigma_disc(R):
    """disc surface density, Msun/pc^2."""
    R = np.asarray(R, float)
    lin = np.interp(R, R_BIN, LOGS)
    out = np.where(R > R_BIN[-1], LOGS[-1] - (R - R_BIN[-1]) / (H_OUT * math.log(10)), lin)
    out = np.where(R < 4.0, FIT[0] * R + FIT[1], out)
    return 10 ** out


def sigma_total_published(R):
    """Sigma_tot as plotted (recalibrated), Msun/pc^2, log-linear; for checks only."""
    return 10 ** np.interp(np.asarray(R, float), R_BIN, LOGS)


def rho_lian(R, z):
    R = np.asarray(R, float); z = np.abs(np.asarray(z, float))
    S = sigma_disc(R) * PC2
    disc = S * ((1 - F_THICK) / (2 * H_THIN) * np.exp(-z / H_THIN) + F_THICK / (2 * H_THICK) * np.exp(-z / H_THICK))
    return disc + RHO0_BULGE * _bulge_shape(R, z)
