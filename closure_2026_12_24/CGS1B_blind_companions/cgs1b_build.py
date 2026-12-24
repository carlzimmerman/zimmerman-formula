#!/usr/bin/env python3
"""CGS1B, blind second program: step 1, the tables (hosts seen in hydrogen, one list of all galaxies with a redshift). No companion speed is looked at here.
python3 -B cgs1b_build.py    writes _external_data/cgs1b/{hosts,cat}.npz
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, csv, glob; sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); E = os.path.join(REPO, "_external_data"); OUT = os.path.join(E, "cgs1b"); C = 299792.458; AS = np.pi / 180 / 3600
def uv(ra, de): ra, de = np.radians(ra), np.radians(de); return np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)
def ff(s):
    try: return float(s)
    except ValueError: return np.nan
def atlas():
    p = os.path.join(OUT, "atlas.npz")
    if not os.path.exists(p):
        with open(os.path.join(E, "dtf1_desi_tf", "sga.csv")) as h: R = [[ff(r[k]) for k in ("ra", "dec", "z_leda", "d26", "ba", "r_sma50", "g_mag_sb26", "r_mag_sb26", "ebv")] for r in csv.DictReader(h)]
        R = np.array(R); np.savez(p, **dict(zip(("ra", "dec", "z", "d26", "ba", "a50", "g", "r", "ebv"), R.T)))
    return dict(np.load(p))
def catalogue(maxcz=24500., sep=8., dv=500.):
    n = np.load(os.path.join(E, "lsp1", "near.npz")); z = np.load(os.path.join(E, "cnl1", "zpix.npz")); S = np.concatenate([np.genfromtxt(f, delimiter=",", skip_header=2, usecols=(1, 2, 3)).reshape(-1, 3) for f in sorted(glob.glob(os.path.join(E, "lam1_sdss_specobj_2026_11_03", "*.csv")))])
    U = np.concatenate([n["u"], uv(z["ra"], z["de"]), uv(S[:, 0], S[:, 1])]); cz = np.r_[n["cz"], z["z"] * C, S[:, 2] * C]; lm = np.r_[n["lm"], np.full(len(z["z"]) + len(S), np.nan)]; src = np.r_[n["src"].astype(int), np.full(len(z["z"]), 3), np.full(len(S), 4)]   # 0 atlas, 1 DESI groups, 2 2MRS, 3 DESI all, 4 SDSS
    k = (cz > 600) & (cz < maxcz); U, cz, lm, src = U[k], cz[k], lm[k], src[k]; print("entries per list below", maxcz, np.bincount(src))
    t = cKDTree(U); p = t.query_pairs(sep * AS, output_type="ndarray"); p = p[np.abs(cz[p[:, 0]] - cz[p[:, 1]]) < dv]; nc, lab = connected_components(coo_matrix((np.ones(len(p)), (p[:, 0], p[:, 1])), shape=(len(cz), len(cz))), directed=False)
    zr = np.array([2, 1, 4, 0, 3])[src]        # redshift: DESI first, then SDSS, atlas, 2MRS
    o = np.lexsort((zr, lab)); f = o[np.r_[True, lab[o][1:] != lab[o][:-1]]]; Z = dict(u=U[f], cz=cz[f], zsrc=src[f])
    mr = np.where(np.isfinite(lm), np.array([0, 1, 2, 9, 9])[src], 9); o = np.lexsort((mr, lab)); f = o[np.r_[True, lab[o][1:] != lab[o][:-1]]]; Z["lm"] = lm[f]; Z["msrc"] = np.where(np.isfinite(lm[f]), src[f], -1)
    b = np.zeros(nc, int); 
    for s in range(5): b |= (np.bincount(lab[src == s], minlength=nc) > 0) * (1 << s)
    Z["bits"] = b; print("galaxies", nc, "with star mass", int(np.isfinite(Z["lm"]).sum()), "in DESI", int(((b & 10) > 0).sum()), "in SDSS", int(((b & 16) > 0).sum())); return Z
def hosts(A):
    F = np.load(os.path.join(E, "gsh1", "fashi.npz")); d = json.load(open(os.path.join(E, "dsc2", "discs.json"))); d = {k: np.array(v) for k, v in d.items()}
    # ALFALFA carries no atlas row: found again by place, and proved by the atlas's own shape and size
    ok = np.isfinite(d["a50"]) & np.isfinite(d["sba"]); g = np.isfinite(A["ra"]) & np.isfinite(A["dec"]); ix = np.flatnonzero(g); t = cKDTree(uv(A["ra"][g], A["dec"][g])); row = np.full(len(d["ra"]), -1)
    for i in np.flatnonzero(ok):
        for r in (60, 400):
            v = ix[t.query_ball_point(uv(d["ra"][i], d["dec"][i]), r * AS)]; v = v[(np.abs(A["ba"][v] - d["sba"][i]) < 1e-6) & (np.abs(A["a50"][v] / d["a50"][i] - 1) < 1e-6)]
            if len(v): row[i] = v[0]; break
    print("ALFALFA rows", len(row), "with atlas values", int(ok.sum()), "row found", int((row >= 0).sum())); chk = np.abs(A["ba"][F["sga"]] - F["sba"]); print("FASHI row check, largest shape difference", np.nanmax(chk))
    H = {k: np.r_[np.asarray(F[k], float), np.asarray(d[k], float)] for k in ("cz", "D", "W", "snr", "mhi", "msS")}; H["hra"], H["hde"] = np.r_[F["ra"], d["ra"]], np.r_[F["dec"], d["dec"]]; H["tel"] = np.r_[np.zeros(len(F["n"]), int), np.ones(len(row), int)]; H["row"] = np.r_[F["sga"], row]; H["comp"] = np.r_[F["comp"], np.full(len(row), -1)]; H["code"] = np.r_[np.ones(len(F["n"])), d["code"]]
    k = (H["row"] >= 0) & np.isfinite(H["msS"]) & np.isfinite(H["mhi"]) & (H["mhi"] > 6); H = {q: v[k] for q, v in H.items()}
    for q in ("ra", "dec", "d26", "ba", "z", "g", "r", "ebv", "a50"): H["a_" + q] = A[q][H["row"]]
    return H
if __name__ == "__main__":
    A = atlas(); print("atlas rows", len(A["ra"])); Z = catalogue(); np.savez(os.path.join(OUT, "cat.npz"), **Z); H = hosts(A); np.savez(os.path.join(OUT, "hosts.npz"), **H); print("host table", len(H["cz"]), np.bincount(H["tel"]))
