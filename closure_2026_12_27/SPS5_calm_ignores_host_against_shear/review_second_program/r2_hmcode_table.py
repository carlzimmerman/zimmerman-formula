"""SPS5 blind second program: HMcode-2020 (mead2020_feedback) nonlinear matter power table from CAMB
on a grid of sigma8 (0.15 to 1.00) x log10 T_AGN (7.3 to 8.3). Fixed cosmology of the frozen rules.
Output: cache_r2/r2_hmcode_table.npz (not committed)."""
import os
import sys
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, 'cache_r2')
H0, OMBH2, OMCH2, MNU, NS = 67.36, 0.02237, 0.1200, 0.06, 0.965
AS_REF = 2.1e-9
ZP = np.linspace(0.0, 3.5, 50)
S8 = np.round(np.arange(0.15, 1.0001, 0.05), 3)
LT = np.array([7.3, 7.55, 7.8, 8.05, 8.3])
KMAX = 60.0


def run(As, logT):
    import camb
    p = camb.set_params(H0=H0, ombh2=OMBH2, omch2=OMCH2, mnu=MNU, ns=NS, As=As,
                        halofit_version='mead2020_feedback', HMCode_logT_AGN=logT,
                        WantTransfer=True, kmax=KMAX, redshifts=list(ZP[::-1]),
                        NonLinear=camb.model.NonLinear_both)
    r = camb.get_results(p)
    k, z, pnl = r.get_nonlinear_matter_power_spectrum(hubble_units=False, k_hunit=False)
    return r, k, z, pnl


def job(args):
    s8, logT, s8ref = args
    As = AS_REF * (s8 / s8ref)**2
    r, k, z, pnl = run(As, logT)
    return s8, logT, float(r.get_sigma8_0()), pnl


if __name__ == '__main__':
    os.makedirs(CACHE, exist_ok=True)
    r, k, z, pnl = run(AS_REF, 7.8)
    s8ref = float(r.get_sigma8_0())
    _, _, plin = r.get_linear_matter_power_spectrum(hubble_units=False, k_hunit=False)
    zc = np.linspace(0, 6.5, 651)
    chi = r.comoving_radial_distance(zc)
    Hz = r.hubble_parameter(zc)
    # linear growth from the linear power at large scales
    D = np.sqrt(plin[:, 5] / plin[0, 5])
    tasks = [(s8, lt, s8ref) for s8 in S8 for lt in LT]
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    with Pool(nproc) as pool:
        res = pool.map(job, tasks, chunksize=1)
    P = np.zeros((len(S8), len(LT), len(z), len(k)))
    s8got = np.zeros((len(S8), len(LT)))
    for s8, lt, s8g, p in res:
        i = int(np.argmin(abs(S8 - s8)))
        j = int(np.argmin(abs(LT - lt)))
        P[i, j] = p
        s8got[i, j] = s8g
    np.savez(os.path.join(CACHE, 'r2_hmcode_table.npz'), P=P, k=k, z=z, s8=S8, logT=LT,
             s8got=s8got, zc=zc, chi=chi, Hz=Hz, Dz=D, zD=z, s8ref=s8ref)
    print('done; sigma8 grid check max rel err', float(np.max(abs(s8got / S8[:, None] - 1))))
