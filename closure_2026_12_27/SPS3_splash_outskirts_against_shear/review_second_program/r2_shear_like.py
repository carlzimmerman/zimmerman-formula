"""SPS3 second program: own KiDS-Legacy xi+- likelihood (Limber, NLA, correlated n(z) shifts, HMcode-2020 feedback).

Usage: python3 -I r2_shear_like.py            -> fits Newton's web and SPS on both footings, writes r2_shear_result.json
       python3 -I r2_shear_like.py --zero-extra -> uses the zero-extra R files (mutation), writes r2_shear_zero_extra.json
"""
import os, sys, json, time
import numpy as np
from astropy.io import fits
from scipy.interpolate import CubicSpline
from scipy.special import j0, jv
from scipy.optimize import minimize
import camb

HERE = os.path.dirname(os.path.abspath(__file__))
DREL = os.path.join(HERE, "../../../../_external_data/kl1_kids_legacy_2026_11_10/KiDS_Legacy_cosmic_shear_data_release")
UNCORR_MEAN = np.array([2.5374, -2.44484, -1.37982, -0.494275, 1.40234, 6.26323])
C_KMS = 299792.458
S8_PRIOR = (0.811, 0.02)
C1RHOCRIT = 0.0134

# ---------------- data ----------------
hd = fits.open(os.path.join(DREL, "data", "KiDS_Legacy_xipm.fits"))
xp, xm = hd["xiP"].data, hd["xiM"].data
cov_full = np.array(hd["COVMAT"].data, dtype=float)
data_full = np.concatenate([xp["VALUE"], xm["VALUE"]])
ang = np.concatenate([xp["ANG"], xm["ANG"]])
ispl = np.concatenate([np.ones(len(xp), bool), np.zeros(len(xm), bool)])
keep = np.where(ispl, ang >= 2.0, ang >= 4.0)
b1 = np.concatenate([xp["BIN1"], xm["BIN1"]]) - 1
b2 = np.concatenate([xp["BIN2"], xm["BIN2"]]) - 1
abin = np.concatenate([xp["ANGBIN"], xm["ANGBIN"]])
NPT = int(keep.sum())
data = data_full[keep]
cov = cov_full[np.ix_(keep, keep)]
icov = np.linalg.inv(cov)
PAIRS = [(i, j) for i in range(6) for j in range(i, 6)]
pair_index = {p: n for n, p in enumerate(PAIRS)}

nzt = hd["NZ_SOURCE"].data
zmid = np.array(nzt["Z_MID"], float)
NZ = np.array([nzt[f"BIN{i+1}"] for i in range(6)], float)
DZ = zmid[1] - zmid[0]

nzcov = np.loadtxt(os.path.join(DREL, "data", "Nz_covariance.txt"))
L = np.linalg.cholesky(nzcov)
DZ_MEAN = L @ UNCORR_MEAN
DZ_ICOV = np.linalg.inv(nzcov)

# ---------------- background ----------------
pb = camb.CAMBparams()
pb.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, mnu=0.06, omk=0.0)
pb.InitPower.set_params(As=2.1e-9, ns=0.965)
bg = camb.get_background(pb)
OM = (pb.ombh2 + pb.omch2 + pb.omnuh2) / (pb.H0 / 100) ** 2
ZL = np.linspace(0.005, 4.0, 320)  # lens grid
CHIL = bg.comoving_radial_distance(ZL)
DCHIL = np.gradient(CHIL)
HZL = bg.hubble_parameter(ZL)  # km/s/Mpc
ZS = np.linspace(0.0, 6.0, 1201)[1:]  # source grid
CHIS = bg.comoving_radial_distance(ZS)
DZS = ZS[1] - ZS[0]
PREF = 1.5 * OM * (67.36 / C_KMS) ** 2
GK = PREF * (CHIL * (1 + ZL))[:, None] * np.clip(1 - CHIL[:, None] / CHIS[None, :], 0, None) * DZS  # (nl, ns)

# ---------------- power grid ----------------
cg = np.load(os.path.join(HERE, "r2_camb_grid.npz"))
KG, ZG, S8G, TG, PG = cg["K"], cg["Z"], cg["S8"], cg["T"], cg["P"]
ELL = np.geomspace(1.0, 1.0e5, 150)
KLZ = (ELL[:, None] + 0.5) / CHIL[None, :]  # (nell, nl)


def project_P(Pzk):
    """Pzk on (ZG, KG) -> P at (ELL, ZL) via log-log interpolation in k, linear in z."""
    lp = np.log(Pzk)
    # interpolate in z to ZL
    lpz = np.array([np.interp(ZL, ZG, lp[:, ik]) for ik in range(len(KG))]).T  # (nl, nk)
    lk = np.log(np.clip(KLZ, KG[0], None))
    out = np.empty_like(KLZ)
    lkg = np.log(KG)
    for il in range(len(ZL)):
        x = lk[:, il]
        y = lpz[il]
        v = np.interp(x, lkg, y)
        hi = x > lkg[-1]
        if np.any(hi):  # power-law extrapolation from the last two nodes
            s = (y[-1] - y[-2]) / (lkg[-1] - lkg[-2])
            v[hi] = y[-1] + s * (x[hi] - lkg[-1])
        out[:, il] = v
    return out  # log P


cache = os.path.join(HERE, "r2_cache_logP_ell_z.npz")
if os.path.exists(cache):
    LPG = np.load(cache)["LPG"]
else:
    LPG = np.array([[project_P(PG[i, j]) for j in range(len(TG))] for i in range(len(S8G))])
    np.savez(cache, LPG=LPG)
# growth for NLA from the low-k ratio
ik0 = np.argmin(abs(KG - 1e-3))
Dz = np.sqrt(cg["Pnofb"][:, ik0] / cg["Pnofb"][0, ik0])
DL = np.interp(ZL, ZG, Dz)
FIA = C1RHOCRIT * OM / DL


def lagrange_w(x, nodes):
    """4-point Lagrange weights (cubic) for x in nodes; returns indices and weights."""
    n = len(nodes)
    i = np.searchsorted(nodes, x) - 2
    i = int(np.clip(i, 0, n - 4))
    idx = np.arange(i, i + 4)
    xs = nodes[idx]
    w = np.ones(4)
    for a in range(4):
        for b in range(4):
            if a != b:
                w[a] *= (x - xs[b]) / (xs[a] - xs[b])
    return idx, w


def logP_at(s8, T):
    i1, w1 = lagrange_w(s8, S8G)
    i2, w2 = lagrange_w(T, TG)
    return np.einsum("a,b,abij->ij", w1, w2, LPG[np.ix_(i1, i2)])


# ---------------- Hankel matrices (bin-averaged with the release's pair weights) ----------------
def build_hankel():
    cachef = os.path.join(HERE, "r2_cache_hankel.npz")
    if os.path.exists(cachef):
        return np.load(cachef)["MP"], np.load(cachef)["MM"]
    lf = np.concatenate([np.geomspace(1.0, 1000.0, 3000, endpoint=False), np.arange(1000.0, 1.0e5 + 1, 3.0)])
    wtr = np.zeros_like(lf)
    dl = np.diff(lf)
    wtr[:-1] += dl / 2
    wtr[1:] += dl / 2
    lw = lf * wtr / (2 * np.pi)
    # spline basis: fine C = S @ C_coarse, splining l(l+1)C in log l
    lle = np.log(ELL)
    S = np.empty((len(lf), len(ELL)))
    eye = np.eye(len(ELL))
    fac_c = ELL * (ELL + 1)
    fac_f = lf * (lf + 1)
    for a in range(len(ELL)):
        cs = CubicSpline(lle, eye[a] * fac_c)
        S[:, a] = cs(np.log(lf)) / fac_f
    edges = np.geomspace(2.0, 300.0, 10)
    MP = np.zeros((21, 9, len(ELL)))
    MM = np.zeros((21, 9, len(ELL)))
    files = {}
    for (i, j) in PAIRS:
        fn = os.path.join(DREL, "data", "cosmosis_xipm", f"XI_KiDS_Legacy_NScomb_nBins_6_Bin{i+1}_Bin{j+1}.ascii")
        files[(i, j)] = np.loadtxt(fn, skiprows=1)
    rnom = files[(0, 0)][:, 0]
    for b in range(9):
        sel = (rnom >= edges[b]) & (rnom < edges[b + 1])
        th = rnom[sel] / 60 * np.pi / 180
        x = np.outer(th, lf)
        J0 = j0(x)
        J4 = jv(4, x)
        for (i, j) in PAIRS:
            d = files[(i, j)]
            th_p = d[sel, 1]
            w = d[sel, 11]
            w = w / w.sum()
            # use the pair's own mean radius: small correction via nominal-grid Bessel (difference < 0.1 per cent in theta)
            kp = (w @ J0) * lw
            km = (w @ J4) * lw
            n = pair_index[(i, j)]
            MP[n, b] = kp @ S
            MM[n, b] = km @ S
        print("hankel bin", b, flush=True)
    np.savez(cachef, MP=MP, MM=MM)
    return MP, MM


MP, MM = build_hankel()
# map each kept data point to (pair, angbin, plus/minus)
ROWS = []
for n in np.where(keep)[0]:
    i, j = sorted((b1[n], b2[n]))
    ROWS.append((pair_index[(i, j)], abin[n] if abin.min() == 0 else abin[n] - 1, ispl[n]))
ROWS = np.array(ROWS, dtype=int)


def nz_shifted(dz):
    """n_i(z - dz_i) on ZS, normalised (per unit z)."""
    out = np.empty((6, len(ZS)))
    for i in range(6):
        v = np.interp(ZS - dz[i], zmid, NZ[i], left=0.0, right=0.0)
        v = np.clip(v, 0, None)
        out[i] = v / (v.sum() * DZS)
    return out


IU = np.array([p[0] for p in PAIRS])
JU = np.array([p[1] for p in PAIRS])


def theory(p, Rlz):
    s8, T, A, *dz = p
    lp = logP_at(s8, T)
    P = np.exp(lp)
    n = nz_shifted(np.array(dz))
    q = n @ GK.T  # (6, nl)
    nl = np.array([np.interp(ZL, ZS, n[i]) for i in range(6)]) * (HZL / C_KMS)  # per unit chi
    w = DCHIL / CHIL**2
    PG_ = P * Rlz * w
    PM_ = P * w
    Cgg = (q[IU] * q[JU]) @ PG_.T
    Cgi = -A * ((q[IU] * nl[JU] + nl[IU] * q[JU]) * FIA) @ PM_.T
    Cii = A**2 * (nl[IU] * nl[JU] * FIA**2) @ PM_.T
    C = Cgg + Cgi + Cii  # (21, nell)
    xip = np.einsum("pbl,pl->pb", MP, C)
    xim = np.einsum("pbl,pl->pb", MM, C)
    return np.where(ROWS[:, 2] == 1, xip[ROWS[:, 0], ROWS[:, 1]], xim[ROWS[:, 0], ROWS[:, 1]])


def chi2_parts(p, Rlz):
    r = data - theory(p, Rlz)
    c_data = r @ icov @ r
    dz = np.array(p[3:]) - DZ_MEAN
    c_pri = ((p[0] - S8_PRIOR[0]) / S8_PRIOR[1]) ** 2 + dz @ DZ_ICOV @ dz
    return c_data, c_pri


def fit(Rlz, starts):
    best = None
    bounds = [(S8G[0] + 1e-3, S8G[-1] - 1e-3), (7.3, 8.3), (-6, 10)] + [(m - 0.15, m + 0.15) for m in DZ_MEAN]
    f = lambda p: sum(chi2_parts(p, Rlz))
    for s in starts:
        x0 = np.concatenate([s, DZ_MEAN])
        r = minimize(f, x0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 2000})
        r2 = minimize(f, r.x, method="Powell", bounds=bounds, options={"maxiter": 20000, "xtol": 1e-5, "ftol": 1e-9})
        rr = r2 if r2.fun < r.fun else r
        if best is None or rr.fun < best.fun:
            best = rr
    cd, cp = chi2_parts(best.x, Rlz)
    return {"chi2_total": float(best.fun), "chi2_data": float(cd), "chi2_prior": float(cp), "params": [float(v) for v in best.x]}


def R_on_grid(fn):
    d = np.load(os.path.join(HERE, fn))
    k, z, R = d["k"], d["z"], d["R"]
    lk = np.log(np.clip(KLZ, k[0], k[-1]))
    out = np.empty_like(KLZ)
    for il, zz in enumerate(ZL):
        zc = min(zz, z[-1])
        iz = np.searchsorted(z, zc)
        iz = int(np.clip(iz, 1, len(z) - 1))
        t = (zc - z[iz - 1]) / (z[iz] - z[iz - 1])
        Rk = (1 - t) * R[iz - 1] + t * R[iz]
        out[:, il] = np.interp(lk[:, il], np.log(k), Rk)
    return out


def main():
    zero = "--zero-extra" in sys.argv
    t0 = time.time()
    print("points kept:", NPT, " DZ_MEAN:", np.round(DZ_MEAN, 4))
    starts = [[0.81, 7.8, 0.5], [0.70, 7.5, 1.0], [0.60, 8.1, 0.0], [0.50, 7.8, 2.0]]
    one = np.ones_like(KLZ)
    res = {"n_points": NPT, "newton": fit(one, starts)}
    print("Newton:", res["newton"], time.time() - t0, flush=True)
    for foot in ["canonical", "alt"]:
        fn = f"r2_R_{foot}_zero_extra.npz" if zero else f"r2_R_{foot}.npz"
        if zero and not os.path.exists(os.path.join(HERE, fn)):
            fn = "r2_R_canonical_zero_extra.npz"
        Rlz = R_on_grid(fn)
        sp = fit(Rlz, starts + [[0.42, 7.3, 1.0], [0.30, 8.3, 3.0], [0.25, 8.0, 4.0]])
        sp["d_total"] = sp["chi2_total"] - res["newton"]["chi2_total"]
        sp["d_data_only"] = sp["chi2_data"] - res["newton"]["chi2_data"]
        sp["R_file"] = fn
        res["sps_" + foot] = sp
        print(foot, sp, time.time() - t0, flush=True)
    out = "r2_shear_zero_extra.json" if zero else "r2_shear_result.json"
    json.dump(res, open(os.path.join(HERE, out), "w"), indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()
