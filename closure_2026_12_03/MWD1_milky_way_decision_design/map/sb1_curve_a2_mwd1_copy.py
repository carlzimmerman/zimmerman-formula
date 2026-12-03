#!/usr/bin/env python3
"""MWD1 map: a PARAMETERISED COPY of closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py
(sha256 4b431be25cfdf0e84a4327b8faf38b35d69234ff1fc45fed66640d52a337ecfa). The frozen file is not edited and not run.

Changes against the frozen code, and nothing else:
  * the frozen constants (R0, z_sun, Vsun, HNU, wedge, |z| cut) become arguments with the frozen values as defaults;
  * curve(): the h fit can be restricted to R < rmax (the post hoc diagnostic) or h can be fixed; a bin with fewer than
    `nmin_eval` stars returns NaN instead of a mean over an empty slice (frozen behaviour = nmin_eval 1);
  * spectrophotometric parallax (and its error) can be multiplied by a factor (distance-scale variants);
  * the measurement covariance can be zeroed, and the five lowest parallax-S/N stars of each bin can be removed;
  * the Monte Carlo also keeps v_z, to give C_Rz and C_zz (used only by the cross-term estimate);
  * the bootstrap can also evaluate a fixed-h curve on the same resample (no extra random draw).
With every argument at its default, run() repeats the frozen computation operation for operation (same seed, same
random draws in the same order). Information only; kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import hashlib, math, os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "2"
import numpy as np
from astropy.io import fits
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential

# ---- frozen constants (FROZEN_CRITERIA section 3, Ou+24), unchanged ----
R0, ZSUN = 8.178, 0.0208
VSUN = (5.1, 247.3, 7.8)
ALPHA_MAX, VZ_MAX, ZMAX, TAN6, WEDGE = 0.12, 100.0, 1.0, math.tan(math.radians(6.0)), 30.0
RMIN, BINW, NMIN, HNU = 6.0, 0.5, 5, 3.0
NBOOT, NMC, SEED = 100, 50, 20261125


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 24), b""): h.update(c)
    return h.hexdigest()


def frame(r0=R0, zsun=ZSUN, vsun=VSUN):
    return Galactocentric(galcen_distance=r0 * u.kpc, z_sun=zsun * u.kpc,
                          galcen_v_sun=CartesianDifferential(list(vsun) * (u.km / u.s)))


def to_cyl(ra, dec, plx, pmra, pmdec, rv, fr):
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=(1.0 / plx) * u.kpc, pm_ra_cosdec=pmra * u.mas / u.yr,
                 pm_dec=pmdec * u.mas / u.yr, radial_velocity=rv * u.km / u.s, frame="icrs").transform_to(fr)
    x, y, z = c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc)
    vx, vy, vz = c.v_x.to_value(u.km / u.s), c.v_y.to_value(u.km / u.s), c.v_z.to_value(u.km / u.s)
    R = np.hypot(x, y); phi = np.arctan2(y, x)
    vR = (x * vx + y * vy) / R
    vphi = -(x * vy - y * vx) / R
    return R, phi, z, vR, vphi, vz


def load(path):
    d = fits.open(path, memmap=True)[1].data
    cols = dict(ra=d["ra_g3"], dec=d["dec_g3"], plx=d["spec_parallax"], eplx=d["spec_parallax_err"],
                pmra=d["GAIAEDR3_PMRA"], epmra=d["GAIAEDR3_PMRA_ERROR"], pmdec=d["GAIAEDR3_PMDEC"],
                epmdec=d["GAIAEDR3_PMDEC_ERROR"], rho=d["pmra_pmdec_corr"], rv=d["VHELIO_AVG"], erv=d["VERR"],
                alpha=d["ALPHA_M"], vr_ou=d["vr"], vphi_ou=d["vphi"], vz_ou=d["vz"], sid=d["GAIAEDR3_SOURCE_ID_x"])
    return {k: np.asarray(v).astype(np.int64 if k == "sid" else np.float64) for k, v in cols.items()}


def merge_dr4(D, pm_path):
    """The frozen --run dr4 branch (A2.10), verbatim in effect."""
    pm = np.genfromtxt(pm_path, delimiter=",", names=True)
    with open(pm_path, encoding="utf-8") as fh:
        col = fh.readline().strip().split(",").index("source_id")
        ids = [int(ln.split(",")[col]) for ln in fh if ln.strip()]
    if len(ids) != np.atleast_1d(pm["pmra"]).size: raise SystemExit("A2.10: identifier rows do not match the proper-motion rows")
    idx = {s: i for i, s in enumerate(ids)}
    take = np.array([idx.get(int(s), -1) for s in D["sid"]])
    for k in ("pmra", "pmdec"):
        D[k] = np.where(take >= 0, pm[k][np.clip(take, 0, None)], np.nan); D["e" + k] = np.where(take >= 0, pm[k + "_error"][np.clip(take, 0, None)], np.nan)
    D["rho"] = np.where(take >= 0, pm["pmra_pmdec_corr"][np.clip(take, 0, None)], np.nan)
    good = np.isfinite(D["plx"]) & (D["plx"] > 0) & np.isfinite(D["pmra"]) & np.isfinite(D["pmdec"]) & np.isfinite(D["rv"]) & np.isfinite(D["alpha"])
    return {k: v[good] for k, v in D.items()}


def bins_for(R):
    edges = list(np.arange(RMIN, R.max() + BINW, BINW)); out = []; i = 0
    while i < len(edges) - 1:
        j = i + 1
        while j < len(edges) - 1 and ((R >= edges[i]) & (R < edges[j])).sum() < NMIN: j += 1
        if ((R >= edges[i]) & (R < edges[j])).sum() >= NMIN: out.append((edges[i], edges[j]))
        i = j
    return out


def moments(R, vR, vphi, CRR, Cpp, edges, nmin_eval=1, labels=None):
    Rm, vR2, vp2, N = [], [], [], []
    for i, (a, b) in enumerate(edges):
        m = ((R >= a) & (R < b)) if labels is None else (labels == i); k = int(m.sum()); N.append(k)
        if k < max(nmin_eval, 1):
            Rm.append(np.nan); vR2.append(np.nan); vp2.append(np.nan); continue
        Rm.append(R[m].mean()); vR2.append(np.mean(vR[m] ** 2) - np.mean(CRR[m])); vp2.append(np.mean(vphi[m] ** 2) - np.mean(Cpp[m]))
    return np.array(Rm), np.array(vR2), np.array(vp2), np.array(N)


def fit_h(Rm, vR2, hmode):
    if hmode[0] == "fixed": return float(hmode[1])
    ok = vR2 > 0
    if hmode[0] == "rmax": ok = ok & (Rm < hmode[1])
    A, B = np.polyfit(Rm[ok], np.log(vR2[ok]), 1)
    return -1.0 / A if A < 0 else float("inf")


def vc_from(Rm, vR2, vp2, h, hnu):
    vc2 = vp2 - vR2 * (1.0 - Rm / hnu - Rm / h)
    return np.sqrt(np.clip(vc2, 0, None))


def curve(R, vR, vphi, CRR, Cpp, edges, hnu=HNU, hmode=("all",), nmin_eval=1, labels=None):
    Rm, vR2, vp2, N = moments(R, vR, vphi, CRR, Cpp, edges, nmin_eval, labels)
    h = fit_h(Rm, vR2, hmode)
    return Rm, vc_from(Rm, vR2, vp2, h, hnu), h, vR2, vp2, N


def slope(R, v, lo=15.0, hi=27.5):
    R = np.asarray(R); v = np.asarray(v)
    m = (R >= lo) & (R <= hi) & (v > 0) & np.isfinite(v) & np.isfinite(R)
    return float(np.polyfit(np.log(R[m]), np.log(v[m]), 1)[0]) if m.sum() >= 3 else float("nan")


def plx_factor(plx, spec):
    """spec: ('const', f) -> plx * f;  ('dlin', s) -> plx * (1 + s * d / 10 kpc), d = 1/plx, |s d/10| capped at 0.5."""
    if spec is None: return np.ones_like(plx)
    kind, s = spec
    if kind == "const": return np.full_like(plx, s)
    d = 1.0 / plx
    return 1.0 + np.clip(s * d / 10.0, -0.5, 0.5)


def run(D0, r0=R0, zsun=ZSUN, vsun=VSUN, hnu=HNU, hmode=("all",), wedge=WEDGE, zmax=ZMAX, keep_flare=True,
        plx_spec=None, no_cov=False, trim_low_snr=0, edges=None, boot=False, boot_fixed_h=None, keep_stars=False,
        nmin_eval_main=1, fixed_disc=None, labels_all=None, plx_noise_seed=None):
    """One full rerun of the frozen pipeline with the given assumptions changed. Returns a dict.
    fixed_disc / labels_all (per input row): keep the baseline's stars and their baseline bins (star-tagged variant).
    plx_noise_seed: add one more Gaussian draw of each star's parallax error and multiply the error by sqrt 2 (noise
    re-injection; rows whose parallax becomes <= 0 are dropped, as the frozen 'parallax > 0' cut would drop them)."""
    D = {k: v.copy() for k, v in D0.items()}
    if plx_noise_seed is not None:
        g = np.random.default_rng(plx_noise_seed); D["plx"] = D["plx"] + D["eplx"] * g.standard_normal(D["plx"].size)
        D["eplx"] = D["eplx"] * math.sqrt(2.0)          # the re-injected data carry twice the variance; the Monte Carlo is told so
        keep = D["plx"] > 0; D = {k: v[keep] for k, v in D.items()}
    if plx_spec is not None:
        f = plx_factor(D["plx"], plx_spec); D["plx"] = D["plx"] * f; D["eplx"] = D["eplx"] * f
    fr = frame(r0, zsun, vsun)
    R, phi, z, vR, vphi, vz = to_cyl(D["ra"], D["dec"], D["plx"], D["pmra"], D["pmdec"], D["rv"], fr)
    all_RZ = (R.copy(), z.copy())
    dphi = np.degrees(np.abs(np.angle(np.exp(1j * (phi - math.pi)))))
    zc = ((np.abs(z) < zmax) | (np.abs(z) / R < TAN6)) if keep_flare else (np.abs(z) < zmax)
    disc_noR = (D["alpha"] < ALPHA_MAX) & (np.abs(vz) < VZ_MAX) & zc & (dphi < wedge)
    cuts = dict(alpha=D["alpha"] < ALPHA_MAX, vz=np.abs(vz) < VZ_MAX, z=zc, wedge=dphi < wedge)
    disc = disc_noR & (R > RMIN)
    if fixed_disc is not None: disc = fixed_disc.copy()
    dropped = []
    if trim_low_snr:
        if edges is None: raise ValueError("trim needs fixed edges")
        snr = D["plx"] / D["eplx"]; idx = np.where(disc)[0]
        for a, b in edges:
            m = idx[(R[idx] >= a) & (R[idx] < b)]
            if m.size == 0: continue
            lo = m[np.argsort(snr[m])[:trim_low_snr]]; disc[lo] = False; dropped.extend(lo.tolist())
    disc_mask = disc.copy()
    sel = {k: v[disc] for k, v in D.items()}; R, phi, z, vR, vphi, vz = R[disc], phi[disc], z[disc], vR[disc], vphi[disc], vz[disc]
    labels = labels_all[disc] if labels_all is not None else None
    rng = np.random.default_rng(SEED); n = len(R)
    e1 = rng.standard_normal((NMC, n)); e2 = rng.standard_normal((NMC, n))
    pa = sel["pmra"] + sel["epmra"] * e1; pd = sel["pmdec"] + sel["epmdec"] * (sel["rho"] * e1 + np.sqrt(np.clip(1 - sel["rho"] ** 2, 0, None)) * e2)
    pl = sel["plx"] + sel["eplx"] * rng.standard_normal((NMC, n)); pl = np.where(pl > 0.01, pl, 0.01)
    rv = sel["rv"] + sel["erv"] * rng.standard_normal((NMC, n))
    t = lambda A: np.broadcast_to(A, (NMC, n)).ravel()
    _, _, _, mR, mP, mZ = to_cyl(t(sel["ra"]), t(sel["dec"]), pl.ravel(), pa.ravel(), pd.ravel(), rv.ravel(), fr)
    mR, mP, mZ = mR.reshape(NMC, n), mP.reshape(NMC, n), mZ.reshape(NMC, n)
    CRR, Cpp = mR.var(axis=0), mP.var(axis=0)
    CRz = ((mR - mR.mean(axis=0)) * (mZ - mZ.mean(axis=0))).mean(axis=0); Czz = mZ.var(axis=0)
    del mR, mP, mZ, pa, pd, pl, rv, e1, e2
    if no_cov: CRR, Cpp = np.zeros_like(CRR), np.zeros_like(Cpp)
    if edges is None: edges = bins_for(R)
    Rm, vc, h, vR2, vp2, N = curve(R, vR, vphi, CRR, Cpp, edges, hnu, hmode, nmin_eval_main, labels)
    out = dict(R=Rm, vc=vc, h=h, vR2=vR2, vp2=vp2, N=N, edges=edges, n=n, dropped=dropped, disc_mask=disc_mask)
    if keep_stars:
        out["stars"] = dict(R=R, z=z, vR=vR, vphi=vphi, vz=vz, CRR=CRR, Cpp=Cpp, CRz=CRz, Czz=Czz,
                            snr=sel["plx"] / sel["eplx"], plx=sel["plx"], eplx=sel["eplx"])
        out["all_RZ"] = all_RZ; out["disc_noR"] = disc_noR; out["cuts"] = cuts
        out["all_snr"] = D["plx"] / D["eplx"]
    if boot:
        if isinstance(boot_fixed_h, str) and boot_fixed_h == "self": boot_fixed_h = h
        boots, bootsF, hs = [], [], []
        for b in range(NBOOT):
            ii = rng.integers(0, n, n)
            Rb, vcb, hb, vR2b, vp2b, _ = curve(R[ii], vR[ii], vphi[ii], CRR[ii], Cpp[ii], edges, hnu, hmode, 1)
            boots.append(vcb); hs.append(hb)
            if boot_fixed_h is not None: bootsF.append(vc_from(Rb, vR2b, vp2b, boot_fixed_h, hnu))
        boots = np.array(boots)
        out.update(boots=boots, lo=np.nanpercentile(boots, 16, axis=0), hi=np.nanpercentile(boots, 84, axis=0), h_boot=np.array(hs))
        if boot_fixed_h is not None:
            bootsF = np.array(bootsF)
            out.update(loF=np.nanpercentile(bootsF, 16, axis=0), hiF=np.nanpercentile(bootsF, 84, axis=0))
    return out
