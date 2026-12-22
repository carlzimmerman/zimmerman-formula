"""WFI2 addendum A5, step 1: four copies of the DESI group catalogue (O as published; M masses on one scale; ML masses and labels; B the blind program's masses) and of the unedited programs of WFI1 to WFI3, outside git.
python3 -W ignore -B wfi2_a5_build.py <folder outside git> -> wfi2_a5_build.out. Reads no speed. kappa = 1/2, 5.41 and L* are FITTED; adopts nothing."""
import glob, os, shutil, subprocess, sys; sys.dont_write_bytecode = True
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); C22 = os.path.dirname(HERE); REPO = os.path.dirname(C22); sys.path.insert(0, os.path.join(C22, "MSS1_one_mass_scale")); import mss1_build as B
X, DG, FN = B.X, B.DG, B.FN; OUT = []; SMP = ((.02, .09), (.09, .15), (.15, .20))
def say(t): print(t, flush=True); OUT.append(t)
def fit(y, A):
    u = np.ones(len(y), bool)
    for _ in range(10): c = np.linalg.lstsq(A[u], y[u], rcond=None)[0]; r = y - A @ c; sd = 1.4826 * np.median(np.abs(r[u] - np.median(r[u]))); u = np.abs(r) < 4 * sd
    return c
def labels():
    """MSS1's label repair (mss1_label.py), same split and seed: new QUIESCENT and the masses that go with it"""
    D = fits.open(os.path.join(X, DG, FN), memmap=True)[1].data; ra, de, z, lm = (np.array(D[n], float) for n in ("RA", "DEC", "Z", "LOGMSTAR")); q = np.array(D["QUIESCENT"]).astype(bool); fl = np.array(D["Z_ASSIGNED_FLAG"]); w = fits.open(os.path.join(REPO, "..", "_external_data", "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz"))[1].data; wm, wz = np.array(w["MSTELLAR_MEDIAN"], float), np.array(w["Z"], float); g = np.flatnonzero((wm > 10) & (wz > .005) & (wz < .27)); ca = np.array(w["CALPHA"])[g].astype(float); nn = np.array(w["CALPHA_NORM"])[g].astype(float); ca = ca / (nn[:, None] if nn.ndim == 1 else nn)
    s = np.flatnonzero(((fl == 0) | (fl == -1)) & (z > .02) & (z < .25) & (lm > 9.5)); e, i = cKDTree(B.U(np.array(w["RA"], float)[g], np.array(w["DEC"], float)[g])).query(B.U(ra[s], de[s])); m = (e * 206265 < 1.5) & (np.abs(wz[g[i]] - z[s]) < .002) & np.isfinite(ca[i]).all(1) & (np.abs(ca[i]) < 1e3).all(1); s, i = s[m], i[m]; M = wm[g[i]]; b = fl[s] == 0; hi = (M > 10.6) & (M < 11.6); tr = b & hi & (np.random.default_rng(1).random(len(s)) < .5); A = np.c_[np.ones(len(s)), ca[i]]; v = A @ np.linalg.lstsq(A[tr], q[s][tr].astype(float), rcond=None)[0]; cut = np.quantile(v[tr], 1 - q[s][tr].mean()); Q = q.copy(); Q[s[~b]] = v[~b] > cut; new = lm.copy()
    for c in (True, False):
        t = b & (q[s] == c) & (M > 10); C = fit(lm[s[t]] - M[t], np.c_[np.ones(t.sum()), M[t] - 11, z[s[t]] - .1, (M[t] - 11) ** 2]); n = (fl == -1) & (Q == c); new[n] = lm[n] + C[0] + C[1] * (lm[n] - 11) + C[2] * (np.clip(z[n], .02, .25) - .1) + C[3] * (np.clip(lm[n], 10, 12) - 11) ** 2
    h = (fl == -1) & (z > .02) & (z < .20) & (lm > 10.3); say(f"label repair: of {h.sum():,} flag -1 galaxies above log M 10.3 at z 0.02 to 0.20, {np.isin(np.flatnonzero(h), s).mean():.3f} have a spectrum in the Wisconsin catalogue; labelled red {q[h].mean():.3f} before, {Q[h].mean():.3f} after; blue made red {(~q & Q & h).sum():,}, red made blue {(q & ~Q & h).sum():,}"); return new, Q
def tree(root, lm, q):
    r = os.path.join(root, "repo"); x = os.path.join(r, "_external_data"); os.makedirs(os.path.join(x, DG)); os.makedirs(os.path.join(root, "cache")); os.makedirs(os.path.join(root, "cache2")); os.makedirs(os.path.join(root, "cache3"))
    for n in os.listdir(X):
        if n != DG: os.symlink(os.path.join(X, n), os.path.join(x, n))
    for n in ("WFI1_what_fell_in", "WFI2_same_average_company", "WFI3_second_yardstick"):
        for sub in ("", "second_program"):
            d = os.path.join(r, os.path.basename(C22), n, sub); os.makedirs(d, exist_ok=True)
            for f in glob.glob(os.path.join(C22, n, sub, "*.py")): shutil.copy(f, d)
    t = os.path.join(x, DG, FN); subprocess.run(["cp", "-c", os.path.join(X, DG, FN), t], check=True); os.chmod(t, 0o644)
    if lm is not None:
        with fits.open(t, mode="update", memmap=True) as h: h[1].data["LOGMSTAR"][:] = lm; h[1].data["QUIESCENT"][:] = q; h.flush()
    a, b = (fits.open(p, memmap=True)[1].data for p in (os.path.join(X, DG, FN), t)); fl = np.array(a["Z_ASSIGNED_FLAG"]); dm = np.array(b["LOGMSTAR"], float) - np.array(a["LOGMSTAR"], float); dq = np.array(a["QUIESCENT"]) != np.array(b["QUIESCENT"]); same = all(np.array_equal(np.array(a[k]), np.array(b[k]), equal_nan=a[k].dtype.kind == "f") for k in ("RA", "DEC", "Z", "Z_ASSIGNED_FLAG", "G_R", "APP_MAG_R", "ABS_MAG_R")); z = np.array(a["Z"], float); l1 = np.array(b["LOGMSTAR"], float); qb = np.array(b["QUIESCENT"]).astype(bool); ms = (fl == 0) | (fl == -1)
    say(f"{os.path.basename(root)}: masses changed {(np.abs(dm) > 1e-6).sum():,}, labels {dq.sum():,}; any outside flag -1: {bool((((np.abs(dm) > 1e-6) | dq) & (fl != -1)).any())}; other columns the same: {same}; median shift at log M above 10.3, flag -1: {np.median(dm[(fl == -1) & (l1 > 10.3)]):+.3f}; galaxies above 10.3 by sample, red / blue: " + "; ".join(f"{(ms & (z > c) & (z < d) & (l1 > 10.3) & qb).sum():,} / {(ms & (z > c) & (z < d) & (l1 > 10.3) & ~qb).sum():,}" for c, d in SMP)); assert same
if __name__ == "__main__":
    top = os.path.abspath(sys.argv[1]); os.makedirs(top); D = fits.open(os.path.join(X, DG, FN), memmap=True)[1].data; q = np.array(D["QUIESCENT"]).astype(bool); B.P = say; mass = B.shift(); lm2, q2 = labels(); blind = np.load(os.path.join(X, "mss1_blind", "lm_cor.npy")); sh = np.array(fits.open(os.path.join(B.SX, DG, FN), memmap=True)[1].data["LOGMSTAR"], float); say(f"M against the copy MSS1 itself used: largest difference {np.abs(sh - mass).max():.1e}")
    for n, l, k in (("O", None, None), ("M", mass, q), ("ML", lm2, q2), ("B", blind, q)): tree(os.path.join(top, n), l, k)
    open(os.path.join(HERE, "wfi2_a5_build.out"), "w").write("\n".join(OUT) + "\n")
