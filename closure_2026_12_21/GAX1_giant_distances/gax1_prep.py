#!/usr/bin/env python3
"""GAX1 prep: the giants' tables with DR4's own parallaxes next to the spectral ones. No density, radius profile or speed average is computed or printed.
  python3 -B gax1_prep.py WORKDIR GDL1_GIANTS.npz OUTDIR      (all outside the repository)"""
import hashlib, importlib.util, math, os, sys, time
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sp = importlib.util.spec_from_file_location("mwd1_run", os.path.join(ROOT, "closure_2026_12_03/MWD1_milky_way_decision_design/run/mwd1_run.py")); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
wd, gd, out = sys.argv[1:4]; t = time.time()
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()[:16]
X = np.load(os.path.join(wd, "mwd1_xmatch.npz")); g = {k: X[k] for k in ("l", "b", "bp", "rp", "logg", "z_w", "z_werr", "z_qf", "z_feh", "parallax", "parallax_error", "tentative_parallax_bias")}; ps = g["parallax"] - g["tentative_parallax_bias"]; fin = np.isfinite(ps) & (g["parallax_error"] > 0); print(f"{len(ps)} rows; {time.time() - t:.0f} s")
with np.errstate(all="ignore"):
    m1 = (g["l"] > 80) & (g["l"] < 280) & (g["bp"] - g["rp"] >= 1) & (g["logg"] < 3) & (g["z_w"] > 0)                                  # GDL1's own mask: same rows, same order
    m2 = (g["z_qf"] < 8) & (g["logg"] < 3) & (g["logg"] >= 0) & (g["bp"] - g["rp"] >= 1) & (g["z_w"] / g["z_werr"] >= 2) & (g["z_w"] > 0) & (np.abs(g["b"]) < 15) & (g["l"] > 55) & (g["l"] < 305)
    m3 = (g["z_qf"] < 8) & (g["bp"] - g["rp"] >= 1) & fin & (ps > 0) & (ps / g["parallax_error"] >= 3) & (g["z_feh"] >= M.FEH_MIN) & (g["z_w"] > 0)
ref = np.load(gd); assert np.array_equal(ref["l"], g["l"][m1]) and np.array_equal(ref["z_w"], g["z_w"][m1]); w = np.where(fin, ps, -1.)[m1]; e = np.where(fin, g["parallax_error"], 1.)[m1]; np.savez(os.path.join(out, "gax1_density.npz"), wD=w, sD=e, ruwe=X["ruwe"][m1]); print(f"density table: {len(w)} rows, the same as GDL1's; finite DR4 parallax {np.mean(w > -1):.4f}")
i = np.where(m2)[0]; np.savez(os.path.join(out, "gax1_giants.npz"), **{k: X[k][i].astype(np.float64 if k in ("source_id", "ra", "dec") and k != "source_id" else (np.int64 if k == "source_id" else np.float32)) for k in ("source_id", "ra", "dec", "l", "b", "bp", "rp", "logg", "z_logg", "z_w", "z_werr", "z_feh", "z_E", "parallax", "parallax_error", "tentative_parallax_bias", "ruwe")}); print(f"simulation table: {len(i)} rows")
i = np.where(m3)[0]; lz = X["z_logg"][i]; k = ((g["logg"][i] >= M.LOGG_LO) & (g["logg"][i] <= M.LOGG_HI)) | ((lz >= M.LOGG_LO) & (lz <= M.LOGG_HI)); i = i[k]; T = {k: X[k][i] for k in ("source_id", "ra", "dec", "l", "b", "rp", "logg", "z_logg", "ruwe", "z_feh", "z_w", "z_werr")}; T.update(plx=ps[i].astype(float), eplx=g["parallax_error"][i].astype(float), epmra=X["pmra_error"][i], epmdec=X["pmdec_error"][i], rho=X["pmra_pmdec_corr"][i], erv=X["radial_velocity_error"][i], chem=np.ones(len(i), bool))
V = np.load(os.path.join(wd, "mwd1_vel.npz")); vs = V["source_id"]; o = np.argsort(vs); j = o[np.clip(np.searchsorted(vs[o], T["source_id"]), 0, len(vs) - 1)]; hit = vs[j] == T["source_id"]
for a, b in (("pmra", "pmra"), ("pmdec", "pmdec"), ("rv", "radial_velocity")): T[a] = np.where(hit, V[b][j], np.nan)
ok = np.ones(len(hit), bool)
for k in ("pmra", "pmdec", "rv", "epmra", "epmdec", "rho", "erv"): ok &= np.isfinite(T[k])
lr, br, d = np.radians(T["l"]), np.radians(T["b"]), 1 / T["plx"]; x = d * np.cos(br) * np.cos(lr) - 8.122; R = np.hypot(x, d * np.cos(br) * np.sin(lr)); z = d * np.sin(br); keep = ok & (R > 5.5) & (R < 26) & ((np.abs(z) < 1.6) | (np.abs(z) / R < math.tan(math.radians(9)))); np.savez(os.path.join(out, "gax1_kin_dr4.npz"), **{k: v[keep] for k, v in T.items()}); print(f"kinematic table with DR4 distances: {int(keep.sum())} rows (loose cuts)")
for f in ("gax1_density.npz", "gax1_giants.npz", "gax1_kin_dr4.npz"): print(f, sha(os.path.join(out, f)))
print(f"{time.time() - t:.0f} s")
