"""Blind second program of LDR1: shared pieces (paths, distances, catalogue readers, star-mass scale).
Written from FROZEN_CRITERIA.md, AMENDMENT_A1.md and AMENDMENT_A2.md only. Information only.
The extra component is called cold dark energy, never a particle."""
import os, sys, tempfile
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(_v, "1")
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
CACHE = os.environ.get("LDR1B_CACHE", tempfile.gettempdir())
F_DESI = os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
F_WISC = os.path.join(os.path.dirname(REPO), "_external_data", "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz")
F_JAM = os.path.join(REPO, "_external_data", "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")
F_UM = os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin")
CKMS = 299792.458
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
FEET = ("canonical", "alt")
EDGES = np.array([10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8])
NB = 6
GN = 6.6743e-11; MSUN = 1.98841e30; KPC = 3.0856775814913673e19
_zz = np.linspace(0, .6, 12001); _iE = 1 / np.sqrt(.3 * (1 + _zz) ** 3 + .7)
_dc = np.r_[0, np.cumsum(.5 * (_iE[1:] + _iE[:-1]) * np.diff(_zz))] * CKMS / 70.
def dcom(z): return np.interp(z, _zz, _dc)                      # Mpc, flat 0.3/0.7, H0 70
def dang(z): return dcom(z) / (1 + z)
def unit(ra, de):
    a, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
def chord(arcsec): return 2 * np.sin(np.radians(arcsec / 3600.) / 2)
def read_desi():
    from astropy.io import fits
    with fits.open(F_DESI, memmap=True) as h:
        d = h[1].data
        c = {k: np.array(d[k]).astype(float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "ABS_MAG_R", "APP_MAG_R", "G_R")}
    c["meas"] = (c["Z_ASSIGNED_FLAG"] == 0) | (c["Z_ASSIGNED_FLAG"] == -1)
    return c
def read_wisc():
    from astropy.io import fits
    with fits.open(F_WISC) as h:
        d = h[1].data
        return {k: np.array(d[k]).astype(float) for k in ("RA", "DEC", "Z", "VDISP_MEDIAN", "VDISP_ERR", "MSTELLAR_MEDIAN", "WARNING", "SPECPRIMARY")}
