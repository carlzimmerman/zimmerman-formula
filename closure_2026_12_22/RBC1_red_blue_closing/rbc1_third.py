#!/usr/bin/env python3
"""RBC1, added after check R2 failed (DEPARTURES D4), before any companion speed on the new sky was read: which star mass is the noisy one, DESI's or the one used here (Wisconsin's put on DESI's scale)? Judge: masses weighed by the stars' motions inside (MaNGA JAM, table 4), which use neither. python3 -W ignore -B rbc1_third.py -> rbc1_third.out. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); C22 = os.path.dirname(HERE); REPO = os.path.dirname(C22); X = os.path.join(REPO, "_external_data"); sys.path.insert(0, os.path.join(C22, "MSS2_all_repairs")); from mss2_build import U, DG, FN, np, fits, cKDTree
O = []; P = lambda s: (print(s, flush=True), O.append(s)); c = np.load(os.path.join(X, "rbc1", "columns.npz")); n = len(c["RA"]) - 1; ra, de, z, new, red = (c[k][:n] for k in ("RA", "DEC", "Z", "LOGMSTAR", "QUIESCENT")); red = red.astype(bool)
D = fits.open(os.path.join(X, DG, FN), memmap=True)[1].data; dr, dd, dz, dl = (np.array(D[k], float) for k in ("RA", "DEC", "Z", "LOGMSTAR")); fl = np.array(D["Z_ASSIGNED_FLAG"]); e, i = cKDTree(U(dr, dd)).query(U(ra, de)); hit = (e * 206265 < 1.5) & (np.abs(dz[i] - z) < .002) & np.isin(fl[i], (0, -1)); old, f0 = dl[i], fl[i] == 0
P("RBC1, a third mass as judge. here = Wisconsin's star mass put on DESI's scale (recipe R2); DESI = the catalogue's own")
for q, cc in (("red", True), ("blue", False)):
    for t, u in (("DESI redshift", f0), ("SDSS redshift", ~f0)):
        k = hit & u & (red == cc) & (new > 10.6) & (new < 11.6) & (z < .16); d = (old - new)[k]; d = d - np.median(d); P(f"  {q}, {t}: {k.sum():,} galaxies in both, scatter of DESI less here {np.diff(np.percentile(d, [16, 84]))[0] / 2:.3f} dex")
J = fits.open(os.path.join(X, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")); a, t4 = J[1].data, J[4].data; mz = np.array(a["z"], float); e, j = cKDTree(U(ra, de)).query(U(np.array(a["obj_ra"], float), np.array(a["obj_dec"], float))); Mt, rh = np.array(t4["log_Mt_rhalf"], float), np.array(t4["rhalf_arcsec"], float) / 206265 * np.array(a["DA"], float) * 1e3
G, MS, KPC, A0 = 6.674e-11, 1.989e30, 3.0857e19, 9.3603e-11; g = G * MS * 10 ** Mt / (rh * KPC) ** 2; y = Mt + np.log10(2 * g / (g + A0)); _, uq = np.unique(np.array(a["mangaid"]).astype(str), return_index=True); one = np.zeros(len(a), bool); one[uq] = True
ok = one & (e * 206265 < 1.5) & (np.abs(z[j] - mz) < .002) & (np.array(a["Qual"]) >= 1) & np.isfinite(y) & (Mt > 8) & (rh > 0) & hit[j]; rng = np.random.default_rng(1)
P("Weighed mass = b (here) + c (DESI less here): c / b is the share of DESI's own difference that is real, 0 = noise in DESI's mass, 1 = noise in the mass used here")
for q, cc in (("red", True), ("blue", False)):
    for t, u in (("all", np.ones(len(ok), bool)), ("SDSS redshift", ~f0[j]), ("DESI redshift", f0[j])):
        k = np.flatnonzero(ok & u & (red[j] == cc) & (new[j] > 10.4) & (new[j] < 11.6))
        if len(k) < 30: P(f"  {q}, {t}: only {len(k)}"); continue
        dl_ = old[j][k] - new[j][k]; F = f0[j][k].astype(float); A = np.c_[np.ones(len(k)), new[j][k] - 11, dl_ - np.median(dl_), F if t == "all" else 0 * F]; Y = y[k]; R = []
        for b in range(1001):
            i_ = np.arange(len(k)) if b == 0 else rng.integers(0, len(k), len(k)); a_, v = A[i_], Y[i_]; w = np.ones(len(v), bool)
            for _ in range(6): B = np.linalg.lstsq(a_[w], v[w], rcond=None)[0]; r = v - a_ @ B; w = np.abs(r - np.median(r)) < 4 * 1.48 * np.median(np.abs(r - np.median(r)))
            R.append([B[1], B[2], B[2] / B[1]])
        R = np.array(R); P(f"  {q}, {t}: {len(k)} galaxies, b {R[0, 0]:.2f} +- {R[1:, 0].std():.2f}, c {R[0, 1]:.2f} +- {R[1:, 1].std():.2f}, real share {R[0, 2]:.2f} +- {R[1:, 2].std():.2f}")
open(os.path.join(HERE, "rbc1_third.out"), "w").write("\n".join(O) + "\n")
