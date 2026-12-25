#!/usr/bin/env python3
"""WBM15 step 1: split Gaia's visit-by-visit files in two, so that what the search can see is worked out before any position is looked at.
geometry.npz: per visit the time, scan angle, parallax factor, stated error, number of CCDs.   positions.npz: the positions and their scatter within a visit.
Nothing about the positions is printed.   python3 -B -I wbm15_split.py NPROC
One visit = one crossing of a field of view: weighted mean of the AF1 to AF9 positions that Gaia's own solution used (the reader of DR4EA1, unchanged in what it takes)."""
import sys, os, json, gzip, csv, math, glob
import multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); RAW = os.path.join(ROOT, "real_research/data/widebinaries/dr4ea1/raw"); OUT = os.path.join(ROOT, "_external_data/wbm15")
YR = 365.25 * 86400e9; T0 = 7.5 * YR; NEED = ("source_id", "obs_time_tcb", "obs_time_bary_corr", "scan_pos_angle", "parallax_factor_al", "centroid_pos_al", "centroid_pos_error_al", "used_by_agis_al", "multipeak", "blended", "g_mag", "ra0", "dec0")


def arr(s): return np.array(json.loads(s.replace("null", "NaN")), float) if s else None


def num(s):
    try: return float(s)
    except ValueError: return np.nan


def one(path):
    out = os.path.join(OUT, "parts", os.path.basename(path).replace(".ecsv.gz", ".npz"))
    if os.path.exists(out): return out
    rows, sr = [], []
    with gzip.open(path, "rt") as f:
        rd = csv.reader(x for x in f if x[0] != "#"); h = next(rd); ix = {k: h.index(k) for k in NEED}
        for r in rd:
            if not r: continue
            t, th, w, e = (arr(r[ix[k]]) for k in ("obs_time_tcb", "scan_pos_angle", "centroid_pos_al", "centroid_pos_error_al")); u = r[ix["used_by_agis_al"]]
            if any(x is None or len(x) < 10 for x in (t, th, w, e)) or not u: continue
            s = np.array(json.loads(u.replace("null", "false")), bool) & np.isfinite(t) & np.isfinite(th) & np.isfinite(w) & np.isfinite(e) & (e > 0); s[0] = False
            if not s.any(): continue
            iv = 1 / e[s] ** 2; m = (w[s] * iv).sum() / iv.sum(); bc = num(r[ix["obs_time_bary_corr"]]); sr.append(int(r[ix["source_id"]]))
            rows.append(((t[s].mean() + (bc if np.isfinite(bc) else 0) - T0) / YR, math.radians(th[s].mean()), num(r[ix["parallax_factor_al"]]), 1 / math.sqrt(iv.sum()), s.sum(), r[ix["multipeak"]].lower() == "true", r[ix["blended"]].lower() == "true", num(r[ix["g_mag"]]), num(r[ix["ra0"]]), num(r[ix["dec0"]]), m, ((w[s] - m) ** 2 * iv).sum()))
    np.savez(out + ".tmp.npz", sid=np.array(sr, np.int64), x=np.array(rows, float).reshape(-1, 12)); os.replace(out + ".tmp.npz", out); return out


if __name__ == "__main__":
    os.makedirs(os.path.join(OUT, "parts"), exist_ok=True); F = sorted(glob.glob(os.path.join(RAW, "*.ecsv.gz")))
    with mp.get_context("fork").Pool(int(sys.argv[1])) as p: P = list(p.imap(one, F, chunksize=4))
    Z = [np.load(f) for f in P]; sid = np.concatenate([z["sid"] for z in Z]); x = np.concatenate([z["x"] for z in Z]); o = np.lexsort((x[:, 0], sid)); sid, x = sid[o], x[o]; dup = np.r_[False, (sid[1:] == sid[:-1]) & (x[1:, 0] == x[:-1, 0])]; sid, x = sid[~dup], x[~dup]; u, first, n = np.unique(sid, return_index=True, return_counts=True); off = np.r_[first, len(sid)]
    np.savez(os.path.join(OUT, "geometry.npz"), sid=u, off=off, t=x[:, 0], th=x[:, 1], fw=x[:, 2], s=x[:, 3], nccd=x[:, 4].astype(np.int8), two=x[:, 5].astype(bool), blend=x[:, 6].astype(bool), g=x[:, 7], ra=x[first, 8], dec=x[first, 9])
    np.savez(os.path.join(OUT, "positions.npz"), sid=u, off=off, w=x[:, 10], chi=x[:, 11])
    print("files %d, stars %d, visits %d, doubled visits dropped %d; visits a star: %s (5, 50, 95 per cent)" % (len(F), len(u), len(sid), dup.sum(), np.percentile(n, [5, 50, 95])))
