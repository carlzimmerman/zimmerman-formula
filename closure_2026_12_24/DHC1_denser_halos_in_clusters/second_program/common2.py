"""Shared numbers and small tools of the second program of DHC1 (written blind from the frozen page)."""
import os
for _v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
np.seterr(all="ignore")          # the Accelerate library raises false alarms in matmul

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
EXT = os.path.join(ROOT, "_external_data")
OUT = os.path.join(EXT, "dhc1b")
SDSS = os.path.join(EXT, "dhc1", "sdssz.npy")
JAM = os.path.join(EXT, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")

C = 299792.458              # km/s
G = 4.30091e-6              # kpc (km/s)^2 / Msun
H0, OM = 67.74, 0.3075      # the distances in the MaNGA file are these to 0.1 per cent
KPC_M = 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11 * KPC_M / 1e6, "alt": 1.1312e-10 * KPC_M / 1e6}   # (km/s)^2 / kpc
CM2G = 2.0891e-10           # kpc^2/Msun in one cm^2/g
K_MEET, K_DRAG, W_B = 500.0, 75.0, 900.0
D0, EPS = 0.0741, 0.003
GYR = 0.9777922             # Gyr in one kpc/(km/s)
COLD = 5.41 / 6.41

_z = np.linspace(0, 0.25, 5001)
_e = np.sqrt(OM * (1 + _z) ** 3 + 1 - OM)
_dc = np.concatenate([[0], np.cumsum(0.5 * (1 / _e[1:] + 1 / _e[:-1]) * np.diff(_z))]) * C / H0


def DA(z):
    """angular-diameter distance in Mpc"""
    return np.interp(z, _z, _dc) / (1 + np.asarray(z))


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


def gapper(v):
    v = np.sort(np.asarray(v, float))
    n = len(v)
    if n < 3:
        return np.nan
    i = np.arange(1, n)
    return np.sqrt(np.pi) / (n * (n - 1.0)) * np.sum(i * (n - i) * np.diff(v))


def r200_of(sig):
    """kpc"""
    return np.sqrt(3.0) * sig / (10 * H0) * 1e3
