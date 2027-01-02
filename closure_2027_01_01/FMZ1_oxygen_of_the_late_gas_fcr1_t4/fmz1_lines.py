"""FMZ1: the lane's own fit of the emission lines in the SDSS spectra that lie on a galaxy at its HI speed.
Each group: Gaussians sharing one speed and one width (in km/s) over a straight continuum, least squares weighted by ivar.
Groups: Halpha + [NII]6548,6584 (6548 = 6584/3.05); Hbeta; [OIII]4959,5007 (4959 = 5007/2.98); [OIII]4363; [OII]3726,3729 (one blend).
Fluxes in 1e-17 erg/s/cm^2. Writes fmz1_lines.csv. No stellar-absorption correction (said in RESULT.md)."""
import os, glob, numpy as np, pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); SP = os.path.join(ROOT, "_external_data", "fmz1", "spectra")
C = 299792.458
GROUPS = {"ha": [(6564.61, "h_alpha", 1.), (6585.27, "nii_6584", 1.), (6549.86, "nii_6584", 1 / 3.05)],
          "hb": [(4862.68, "h_beta", 1.)], "o3": [(5008.24, "oiii_5007", 1.), (4960.30, "oiii_5007", 1 / 2.98)],
          "o4363": [(4364.44, "oiii_4363", 1.)], "o2": [(3728.48, "oii_3727", 1.)]}   # vacuum wavelengths (SDSS spectra are vacuum)
def fit_group(lam, f, iv, z, lines, sig0=60.):
    names = list(dict.fromkeys(n for _, n, _ in lines)); lc = np.mean([l for l, _, _ in lines]) * (1 + z)
    m = (lam > min(l for l, _, _ in lines) * (1 + z) - 40) & (lam < max(l for l, _, _ in lines) * (1 + z) + 40) & (iv > 0)
    if m.sum() < 15: return None
    x, y, w = lam[m], f[m], np.sqrt(iv[m])
    def model(p):
        v, s, c0, c1 = p[:4]; A = dict(zip(names, p[4:])); out = c0 + c1 * (x - lc)
        for l0, n, r in lines:
            mu = l0 * (1 + z) * (1 + v / C); sg = np.hypot(l0 * (1 + z) * s / C, 1.0)   # instrument ~ 1 A added in quadrature
            out = out + A[n] * r * np.exp(-0.5 * ((x - mu) / sg) ** 2) / (np.sqrt(2 * np.pi) * sg)
        return out
    p0 = [0., sig0, np.median(y), 0.] + [max(1., (y.max() - np.median(y)) * 3)] * len(names)
    r = least_squares(lambda p: (model(p) - y) * w, p0, bounds=([-150, 20, -np.inf, -np.inf] + [-np.inf] * len(names), [150, 150, np.inf, np.inf] + [np.inf] * len(names)), x_scale=[30., 30., abs(np.median(y)) + 1, 0.1] + [10.] * len(names))
    J = r.jac; cov = np.linalg.pinv(J.T @ J) * max(1., 2 * r.cost / max(1, len(x) - len(p0)))
    return {n: (r.x[4 + i], np.sqrt(cov[4 + i, 4 + i])) for i, n in enumerate(names)} | {"_v": r.x[0], "_s": r.x[1]}
def fit_spectrum(path, z):
    if path.endswith(".npz"):
        d = np.load(path); lam, f, iv = d["wavelength"], d["flux"], d["ivar"] * (d["mask"] == 0)
    else:
        d = fits.open(path)[1].data; lam = 10 ** d["loglam"]; f = d["flux"]; iv = d["ivar"] * (d["and_mask"] == 0)
    out = {}
    for g, lines in GROUPS.items():
        if min(l for l, _, _ in lines) * (1 + z) - 40 < lam.min(): continue
        r = fit_group(lam, f, iv, z, lines)
        if r: out.update({k: v for k, v in r.items() if not k.startswith("_")}); out["v_" + g] = r["_v"]
    return out
if __name__ == "__main__":
    S = pd.read_csv(os.path.join(ROOT, "_external_data", "fmz1", "sdss_near.csv")).drop_duplicates(["name", "specobjid"])
    rows = []
    for p in sorted(glob.glob(os.path.join(SP, "spec-*.fits"))):
        pl, mj, fi = [int(x) for x in os.path.basename(p)[5:-5].split("-")]
        s = S[(S.plate == pl) & (S.mjd == mj) & (S.fiberid == fi)].iloc[0]
        r = fit_spectrum(p, s.z); row = dict(name=s["name"], source="SDSS", plate=pl, mjd=mj, fiber=fi, z=s.z, sep_arcsec=s.sep_arcsec, ra=s.ra, dec=s.dec)
        for k, v in r.items():
            if isinstance(v, tuple): row[k + "_flux"], row[k + "_err"] = v
            else: row[k] = v
        rows.append(row)
    Dn = pd.read_csv(os.path.join(ROOT, "_external_data", "fmz1", "desi_near.csv")).drop_duplicates(["targetid", "survey", "program"])
    for p in sorted(glob.glob(os.path.join(ROOT, "_external_data", "fmz1", "desi_spectra", "*.npz"))):
        tid, sv, pg = os.path.basename(p)[:-4].split("_"); s = Dn[(Dn.targetid == int(tid)) & (Dn.survey == sv) & (Dn.program == pg)]
        if not len(s): s = Dn[Dn.targetid == int(tid)]
        s = s.iloc[0]; r = fit_spectrum(p, s.z)
        row = dict(name=s["name"], source="DESI", targetid=str(int(tid)), survey=sv, program=pg, z=s.z, ra=s.mean_fiber_ra, dec=s.mean_fiber_dec)
        for k, v in r.items():
            if isinstance(v, tuple): row[k + "_flux"], row[k + "_err"] = v
            else: row[k] = v
        rows.append(row)
    D = pd.DataFrame(rows); D.to_csv(os.path.join(HERE, "fmz1_lines.csv"), index=False, float_format="%.8g")
    pd.set_option("display.width", 250)
    for a in ("h_alpha", "nii_6584", "h_beta", "oiii_5007", "oiii_4363"): D["sn_" + a] = D[a + "_flux"] / D[a + "_err"]
    print(D[["name", "source", "targetid", "survey", "program", "h_alpha_flux", "sn_h_alpha", "sn_nii_6584", "sn_h_beta", "sn_oiii_5007", "sn_oiii_4363", "v_ha"]].round(2).to_string())
