#!/usr/bin/env python3
"""WBM16 step 1: read the visit files of the field stars, the controls and the late pairs. LOCKED until the fetch says DONE (wbm16_lib.open_ok).
One file is read once, for both ways to make a visit out of its nine CCD positions: WBM15's first program (`wbm15_split.py`: all CCDs Gaia used) and its second one (`s2_read.py`: far-off CCDs dropped; needed for the skies' link with RUWE).
python3 -B wbm16_split.py test NPROC     twelve files WBM15 has read already, against WBM15's own tables
python3 -B wbm16_split.py read NPROC     after DONE; -> _external_data/wbm16/geometry.npz, positions.npz, second.npz. Prints numbers of stars and visits only"""
import csv, gzip, json, math, sys
from wbm16_lib import *
import multiprocessing as mp
csv.field_size_limit(10 ** 9); sys.path.insert(0, W15)
from wbm15_split import arr, num, NEED, YR, T0
RAW = os.path.join(DATA, "raw"); TB = 236682000000000000


def second(r):
    """one visit in the manner of WBM15's second program (s2_read.py, same steps)"""
    fa = lambda s: np.array([np.nan if v is None else v for v in json.loads(s)], float)
    try:
        x = fa(r["centroid_pos_al"])[1:10]; e = fa(r["centroid_pos_error_al"])[1:10]; u = np.array(json.loads(r["used_by_agis_al"])[1:10]) == True
        if not u.any(): return None
        t = np.array([np.nan if v is None else v - TB for v in json.loads(r["obs_time_tcb"])], float)[1:10]; th = np.radians(fa(r["scan_pos_angle"])[1:10]); bc = float(r["obs_time_bary_corr"]); pf = float(r["parallax_factor_al"])
    except (ValueError, TypeError): return None
    k = u & np.isfinite(x) & np.isfinite(e) & (e > 0) & np.isfinite(t) & np.isfinite(th)
    if not k.any(): return None
    if k.sum() >= 4: m = np.median(x[k]); s = 1.4826 * np.median(np.abs(x[k] - m)); k &= np.abs(x - m) <= 5 * np.maximum(s, e)
    w = 1 / e[k] ** 2; W = w.sum(); m = (w * x[k]).sum() / W
    return ((w * t[k]).sum() / W + bc) / YR, (w * np.sin(th[k])).sum() / W, (w * np.cos(th[k])).sum() / W, pf, m, W ** -.5, k.sum(), ((x[k] - m) ** 2).sum(), r["multipeak"].lower() == "true", r["blended"].lower() == "true"


def one(a):
    path, want = a; A, B, sa, sb = [], [], [], []
    with gzip.open(path, "rt") as f:
        for r in csv.DictReader(x for x in f if x[0] != "#"):
            sid = int(r["source_id"])
            if want is not None and sid not in want: continue
            q = second(r)
            if q is not None: B.append(q); sb.append(sid)
            t, th, w, e = (arr(r[k]) for k in ("obs_time_tcb", "scan_pos_angle", "centroid_pos_al", "centroid_pos_error_al")); u = r["used_by_agis_al"]
            if any(x is None or len(x) < 10 for x in (t, th, w, e)) or not u: continue
            s = np.array(json.loads(u.replace("null", "false")), bool) & np.isfinite(t) & np.isfinite(th) & np.isfinite(w) & np.isfinite(e) & (e > 0); s[0] = False
            if not s.any(): continue
            iv = 1 / e[s] ** 2; m = (w[s] * iv).sum() / iv.sum(); bc = num(r["obs_time_bary_corr"]); sa.append(sid)
            A.append(((t[s].mean() + (bc if np.isfinite(bc) else 0) - T0) / YR, math.radians(th[s].mean()), num(r["parallax_factor_al"]), 1 / math.sqrt(iv.sum()), s.sum(), r["multipeak"].lower() == "true", r["blended"].lower() == "true", num(r["g_mag"]), num(r["ra0"]), num(r["dec0"]), m, ((w[s] - m) ** 2 * iv).sum()))
    return np.array(sa, np.int64), np.array(A, float).reshape(-1, 12), np.array(sb, np.int64), np.array(B, float).reshape(-1, 10)


def files(want):
    """the files that hold these stars, by the fetch's own record (it never asks twice for a star: five controls that are pair stars lie in files WBM15 has read)"""
    R = [json.loads(l) for l in open(os.path.join(DATA, "manifest.jsonl")) if l.strip()]; return sorted({os.path.join(RAW, r["file"]) for r in R if r["file"] and not want.isdisjoint(int(i) for i in r["ids"])})


def tables(R):
    """sorted by star and time, doubled rows out; first program's names, then the second's"""
    def order(sid, x): o = np.lexsort((x[:, 0], sid)); sid, x = sid[o], x[o]; d = np.r_[False, (sid[1:] == sid[:-1]) & (x[1:, 0] == x[:-1, 0])]; sid, x = sid[~d], x[~d]; u, f, n = np.unique(sid, return_index=True, return_counts=True); return u, np.r_[f, len(sid)], f, x, d.sum()
    u, off, f, x, d1 = order(np.concatenate([r[0] for r in R]), np.concatenate([r[1] for r in R])); G = dict(sid=u, off=off, t=x[:, 0], th=x[:, 1], fw=x[:, 2], s=x[:, 3], nccd=x[:, 4].astype(np.int8), two=x[:, 5].astype(bool), blend=x[:, 6].astype(bool), g=x[:, 7], ra=x[f, 8], dec=x[f, 9]); P = dict(sid=u, off=off, w=x[:, 10], chi=x[:, 11])
    u, off, f, x, d2 = order(np.concatenate([r[2] for r in R]), np.concatenate([r[3] for r in R])); B = dict(sid=u, off=off, **{k: x[:, i] for i, k in enumerate("t s c f w e n ss multi blend".split())}); return G, P, B, d1, d2


if __name__ == "__main__":
    np_ = int(sys.argv[2])
    if sys.argv[1] == "test":
        done = sorted(f for f in os.listdir(os.path.join(O15, "parts")) if f.startswith("A1_")); F = [os.path.join(RAW, f.replace(".npz", ".ecsv.gz")) for f in done[3::50]]; W = np.load(os.path.join(O, "who.npz")); shut = np.r_[W["field"], W["ctrl"]]; f15 = load(os.path.join(O15, "found.npz")); want = set(f15["sid"][f15["used"]].tolist()) - set(shut.tolist())
        with mp.get_context("fork").Pool(np_) as p: G, P, B, d1, d2 = tables(p.map(one, [(f, want) for f in F]))
        g0, p0 = load(os.path.join(O15, "geometry.npz")), load(os.path.join(O15, "positions.npz")); at = np.searchsorted(g0["sid"], G["sid"]); ix = np.concatenate([np.arange(g0["off"][i], g0["off"][i + 1]) for i in at]); bad = {k: float(np.nanmax(np.abs(v.astype(float) - g0[k][ix].astype(float)))) for k, v in G.items() if k not in ("sid", "off", "ra", "dec")}; bad["w"] = float(np.max(np.abs(P["w"] - p0["w"][ix]))); print("files %d (all read by WBM15), stars %d, visits %d; largest difference from WBM15's first tables: %s" % (len(F), len(G["sid"]), len(P["w"]), max(bad.values())))
        v = load(os.path.join(O2, "visits_padded.npz")); q = np.isin(B["sid"], v["ids"]); d = 0.; n = 0
        for i in np.flatnonzero(q): j = np.searchsorted(v["ids"], B["sid"][i]); ok = v["ok"][j]; a, b = B["off"][i], B["off"][i + 1]; assert ok.sum() == b - a, "visits differ"; d = max(d, *(np.max(np.abs(B[k][a:b] - v[k][j][ok].astype(float))) for k in ("t", "s", "c", "f", "w", "e", "n", "ss", "multi", "blend"))); n += b - a
        print("   against the second program's tables: stars %d, visits %d, largest difference %s" % (q.sum(), n, d)); both = set(W["ctrl"].tolist()) & set(np.load(os.path.join(DATA, "samples_base.npz"))["cat"].tolist()); print("   files by the fetch's record: the twelve found again from their stars: %s; the %d controls that are pair stars lie in %d files" % (set(F) == set(files(set(G["sid"].tolist()))), len(both), len(files(both))))
    else:
        need_open(); known = set(load(os.path.join(O15, "found.npz"))["sid"].tolist()); W = np.load(os.path.join(O, "who.npz")); mine = set(np.r_[W["field"], W["ctrl"]].tolist()); cat = set(np.load(os.path.join(DATA, "samples_base.npz"))["cat"].tolist()); want = mine | (cat - known); F = files(want)
        with mp.get_context("fork").Pool(np_) as p: G, P, B, d1, d2 = tables(p.map(one, [(f, want) for f in F], chunksize=2))
        np.savez(os.path.join(O, "geometry.npz"), **G); np.savez(os.path.join(O, "positions.npz"), **P); np.savez(os.path.join(O, "second.npz"), **B); print("files %d; stars %d of %d wanted (field %d, controls %d, late pairs' %d), visits %d; doubled rows dropped %d and %d" % (len(F), len(G["sid"]), len(want), np.isin(W["field"], G["sid"]).sum(), np.isin(W["ctrl"], G["sid"]).sum(), sum(int(s) in cat and int(s) not in mine for s in G["sid"]), len(P["w"]), d1, d2))
