#!/usr/bin/env python3
"""Audit of OVL1 light: own xi+- (own distances, own linear-in-z Limber integral, own Hankel by angle-averaged sums over multipoles, matter power fresh from CAMB) against the lane's model(); then kinder variations of R through the lane's fit().
   python3 -W ignore -B light_shear.py      prints only. The lane's file is executed only up to its first known answer."""
import os, sys, math, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np, astropy.io.fits as fits
from scipy.integrate import quad, cumulative_trapezoid
from scipy.interpolate import RegularGridInterpolator, CubicSpline
from scipy.special import eval_legendre, j0, jv
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.join(HERE, ".."); FN = os.path.join(LANE, "ovl1_light.py")
sys.argv = ["x"]; src = open(FN).read(); g = {"__file__": FN, "__name__": "lib"}
exec(compile(src[:src.index('P("\\n== 1. Known answers")')], FN, "exec"), g)
Om, h, S8 = g["Om"], g["h"], g["S8"]
print(f"Omega_m {Om:.4f}, h {h}")


# ---------- own prediction
def own(pairs, Rfun, A, logT, s8, shift):
    import camb
    p = camb.CAMBparams(); p.set_cosmology(H0=100 * h, ombh2=0.02237, omch2=0.12, mnu=0.06, omk=0); p.InitPower.set_params(ns=0.965, As=2.1e-9)
    zs = np.r_[np.linspace(0, 3.4, 40)]; p.set_matter_power(redshifts=list(zs[::-1]), kmax=40.0)
    s0 = camb.get_results(p).get_sigma8_0(); p.InitPower.set_params(ns=0.965, As=2.1e-9 * (s8 / s0) ** 2)
    p.NonLinear = camb.model.NonLinear_both; p.NonLinearModel.set_params(halofit_version="mead2020_feedback", HMCode_logT_AGN=logT)
    r = camb.get_results(p); PI = r.get_matter_power_interpolator(nonlinear=True, hubble_units=False, k_hunit=False, extrap_kmax=300.0); grow = np.array(r.get_sigma8())[::-1]; grow = CubicSpline(zs, grow / grow[0])
    z = np.linspace(1e-3, 3.0, 1200); dz = z[1] - z[0]; chi = np.array(r.comoving_radial_distance(z)); H = np.array(r.hubble_parameter(z)) / 299792.458
    F = fits.open(os.path.join(g["LEG"], "data", "KiDS_Legacy_xipm.fits")); nz = F["NZ_SOURCE"].data
    q, ia = {}, {}
    for b in {i for pr in pairs for i in pr}:
        n = np.interp(z - shift[b - 1], nz["Z_MID"], nz[f"BIN{b}"], left=0, right=0); n /= n.sum() * dz
        tail = np.array([(n[i:] * (1 - chi[i] / chi[i:])).sum() * dz for i in range(len(z))])
        q[b] = 1.5 * Om * (h / 2997.92458) ** 2 * (1 + z) * chi * tail; ia[b] = -A * 0.0134 * Om / grow(z) * n * H           # F(chi) = -A C1 rho_crit Om / D, n(chi) = n(z) H
    ell = np.unique(np.r_[np.arange(2, 60), np.geomspace(60, 6e4, 260).astype(int)]).astype(float); out = {}
    C = {pr: np.zeros((3, len(ell))) for pr in pairs}
    for i, l in enumerate(ell):
        k = (l + 0.5) / chi; pk = np.array([PI.P(zz, kk) if kk < 290 else 0.0 for zz, kk in zip(z[::4], k[::4])]).ravel(); pk = np.interp(z, z[::4], pk); w = pk / chi ** 2 / H * dz; R = Rfun(k, z)
        for (a, b) in pairs: C[a, b][:, i] = (w * R * q[a] * q[b]).sum(), (w * np.sqrt(R) * (q[a] * ia[b] + q[b] * ia[a])).sum(), (w * ia[a] * ia[b]).sum()
    L = np.arange(2, 60001, dtype=float); edges = np.geomspace(2, 300, 10)
    for pr in pairs:
        cl = [np.exp(np.interp(np.log(L), np.log(ell), np.log(np.abs(c) + 1e-60))) * np.sign(c[len(c) // 2]) for c in C[pr]]; res = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            th = (np.linspace(lo, hi, 25)[:-1] + (hi - lo) / 48); W = th / th.sum(); jj = [sum(w_ * jv(nu, L * t * math.pi / 10800) for w_, t in zip(W, th)) for nu in (0, 4)]
            res.append([[(L * c * j).sum() / (2 * math.pi) for c in cl] for j in jj])
        out[pr] = np.array(res)                                                                   # angle bin, +/-, (GG, GI, II)
    return out


def table(run, foot):
    zs, kk, T = g["Rtab"](run, foot); I = RegularGridInterpolator((zs, np.log(kk)), T, bounds_error=False, fill_value=None)
    return lambda k, z: np.exp(I(np.stack([np.minimum(z, 3.2), np.log(np.clip(k, kk[0], kk[-1]))], -1)))


if __name__ == "__main__":
    np.set_printoptions(precision=3, suppress=True, linewidth=170)
    MU = g["MU"]; sh = g["SH"] @ MU; print("mean shifts of the redshift bins", sh); pairs = [(2, 5), (4, 6), (1, 1)]; t0 = time.time()
    for tag, Rf, Rg in (("R = 1", lambda k, z: np.ones_like(k), np.ones_like(g["KK"])), ("R first canonical", table("first", "canonical"), g["Rgrid"]("first", "canonical"))):
        o = own(pairs, Rf, 0.5, 7.8, S8, sh)
        m = {A: g["model"](MU, A, g["pmat"](S8, 7.8), Rg) for A in (0.0, 0.5)}
        for pr in pairs:
            row = {s: np.array([m[0.5][i] for i, r in enumerate(g["ROW"]) if r[0] == s and {r[1] + 1, r[2] + 1} == set(pr) and (r[1] + 1, r[2] + 1) in (pr, pr[::-1])]) for s in (0, 1)}
            gg = np.array([m[0.0][i] for i, r in enumerate(g["ROW"]) if r[0] == 0 and (r[1] + 1, r[2] + 1) in (pr, pr[::-1])])
            print(f"{tag}, bins {pr}: own / lane, xi+ {o[pr][:, 0].sum(1) / row[0]}  xi- {o[pr][:, 1].sum(1) / row[1]}; own alignment share of xi+ {(o[pr][:, 0, 1:].sum(1) / o[pr][:, 0].sum(1))}, lane {1 - gg / row[0]}", flush=True)
    print(f"{time.time() - t0:.0f} s")
