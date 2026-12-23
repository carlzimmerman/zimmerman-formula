"""LDR3 second program, shared: paths, distances, sky geometry. Information only."""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings, numpy as np
warnings.filterwarnings("ignore", message=".*encountered in matmul")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
CACHE = os.path.join(HERE, "cache")
F_DESI = os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
F_WISC = os.path.join(REPO, "..", "_external_data", "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz")
F_JAM = os.path.join(REPO, "_external_data", "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")
F_UM = os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin")
C = 299792.458; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); FEET = ("canonical", "alt")
G, MSUN, KPC = 6.6743e-11, 1.98841e30, 3.0856775814913673e19
_z = np.linspace(0, .6, 6001); _f = 1/np.sqrt(.3*(1 + _z)**3 + .7); _d = np.r_[0, np.cumsum((_f[1:] + _f[:-1])/2*np.diff(_z))]*C/70
def dcom(z): return np.interp(z, _z, _d)
def dang(z): return dcom(z)/(1 + z)
def unit(ra, de): ra, de = np.radians(ra), np.radians(de); return np.c_[np.cos(de)*np.cos(ra), np.cos(de)*np.sin(ra), np.sin(de)]
def chord(arcsec): return 2*np.sin(np.radians(arcsec/3600.)/2)
def ang(u, v): return 2*np.arcsin(np.linalg.norm(u - v, axis=1)/2)
def clipline(A, y, k=4.):
    g = np.ones(len(y), bool)
    for _ in range(25):
        B = np.linalg.lstsq(A[g], y[g], rcond=None)[0]; e = y - A @ B; n = np.abs(e) < k*e[g].std()
        if (n == g).all(): break
        g = n
    return B, e[g].std(), g
class Log:
    def __init__(s, name): s.f = open(os.path.join(CACHE, name + ".txt"), "w")
    def __call__(s, *a): t = " ".join(str(x) for x in a); print(t, flush=True); s.f.write(t + "\n"); s.f.flush()
