"""CLF5 blind program, common parts. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; information only."""
import os, sys; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
EXT = os.path.join(REPO, "_external_data"); W = os.path.join(EXT, "clf5_blind")
DESI = os.path.join(EXT, "mss1", "shadow", "repo", "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")  # MSS1's repaired masses
SIM = os.environ.get("CLF5_SIM", "")          # path of simbase.npz (area 2680)
G = 4.30091727e-9                              # Mpc (km/s)^2 / Msun
MPC = 3.0856775814913673e22
A0 = {"canonical": 9.3603e-11 * MPC / 1e6, "alt": 1.1312e-10 * MPC / 1e6}   # (km/s)^2 / Mpc
CL = 299792.458
BINS = np.array([10.3, 10.7, 11.0, 11.2, 11.5])
ED = np.concatenate([np.geomspace(60, 100, 4), np.geomspace(100, 160, 4)[1:], np.geomspace(160, 250, 4)[1:], [400., 630., 1000.]])
NV = 11                                        # rings that vote


def chi(z):
    """comoving distance, Mpc, flat 0.3/0.7, H0 70"""
    x, w = np.polynomial.legendre.leggauss(24); z = np.atleast_1d(np.asarray(z, float)); t = .5 * z[:, None] * (x + 1)
    return (CL / 70) * .5 * z * (w / np.sqrt(.3 * (1 + t) ** 3 + .7)).sum(1)


def uv(ra, de):
    r, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
