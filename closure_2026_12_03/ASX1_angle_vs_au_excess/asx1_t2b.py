#!/usr/bin/env python3
"""ASX1 test 2b (AMENDMENT_A1_TEST2B.md): the 11 fetched variables scored by criteria section 5's rule unchanged (the
tercile block of asx1_run.py, same cells, same 64 Newton and template skies, same data weights), fingerprint line 3.82
sigma over 20 variables; the 9 earlier variables re-read at 3.82 beside their 3.6-sigma words. POST HOC; adopts nothing.
  python3 -B asx1_t2b.py --scr <scratch>"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os
import numpy as np
from astropy.table import Table
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import asx1_run as A  # noqa: E402

Z20 = 3.8171538402033893
HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser(); ap.add_argument("--scr", required=True); a = ap.parse_args()
S = {"U": A.load_sample("U", A.CAT_U, A.EXT_U), "V": A.load_sample("V", os.path.join(a.scr, "asx1_sample_V_copy.csv"), A.EXT_V)}
TAGS = list(S)
skX, vtX, _ = A.SX.SM.extended_model("thermal")
modmed = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < A.wbp.VTCAP)]) for lo, hi in zip(A.S_EDGES[:-1], A.S_EDGES[1:])])
del skX, vtX
sky = {t: {h: (z[h + "_s"].astype(float), z[h + "_v"].astype(float)) for h in A.HYPS for z in [np.load(os.path.join(a.scr, f"asx1_skies_{t}.npz"))]} for t in TAGS}
lines = ["ASX1 test 2b (AMENDMENT A1; POST HOC, information only). Rule of criteria section 5 unchanged; fingerprint line 3.82 sigma over 20 variables."]
# ---- per-star values -> pair values (max of the two; spurious_class: any non-zero)
tabs = {k: Table.read(os.path.join(a.scr, f"asx1_t2b_{k}.fits")) for k in ("asa", "ss")}
VARS = [("asa", "scan_direction_strength_k1"), ("asa", "scan_direction_strength_k2"), ("asa", "scan_direction_strength_k3"),
        ("asa", "scan_direction_strength_k4"), ("asa", "astrometric_excess_noise"), ("asa", "ipd_gof_harmonic_amplitude"),
        ("asa", "spurious_class"), ("ss", "astro_scanangle_sig35"), ("ss", "astro_scanangle_ampl35_over_error"),
        ("ss", "phot_g_scanangle_sig24"), ("ss", "astro_scanangle_red_chi2")]
for k, t_ in tabs.items():
    lines.append(f"  table {k}: {len(t_)} rows")
import csv  # noqa: E402
def ids_of(t):
    p = A.CAT_U if t == "U" else os.path.join(a.scr, "asx1_sample_V_copy.csv")
    rows = list(csv.DictReader(open(p)))
    return np.array([int(r["source_id1"]) for r in rows]), np.array([int(r["source_id2"]) for r in rows])
for t in TAGS:
    i1, i2 = ids_of(t)
    for tb, col in VARS:
        T = tabs[tb]; sid = np.asarray(T["source_id"], np.int64); o = np.argsort(sid)
        v = np.ma.filled(np.ma.asarray(T[col]).astype(float), np.nan)
        def look(x):
            j = o[np.clip(np.searchsorted(sid[o], x), 0, len(sid) - 1)]
            return np.where(sid[j] == x, v[j], np.nan)
        x1, x2 = look(i1), look(i2)
        if col == "spurious_class":
            pv = np.where(np.isfinite(x1) & np.isfinite(x2), np.where((x1 != 0) | (x2 != 0), 1.0, 0.0), np.nan)
        else:
            pv = np.where(np.isfinite(x1) & np.isfinite(x2), np.maximum(x1, x2), np.nan)
        S[t]["var"][col] = pv
        lines.append(f"  {t} {col}: pairs with both values {int(np.isfinite(pv).sum())} of {S[t]['n']}")


def cell_means(t, h, lab):
    ss, vv = sky[t][h]
    M = np.array([A.cell_rb(ss[k], vv[k], lab, 1, modmed)[0] for k in range(A.R)])
    return np.nanmean(M, 0), np.nanstd(M, 0, ddof=1)


def score(vn, vi_):
    labs = {}
    for t in TAGS:
        sm = S[t]; x = sm["var"][vn]; jb = A.sbin(sm["s"]); lab = np.full(sm["n"], -1)
        if vn == "ipd_max":
            lab = np.where(np.isfinite(x), np.clip(x, 0, 2).astype(int), -1)
        elif vn == "spurious_class":
            lab = np.where(np.isfinite(x), np.where(x > 0, 2, 0), -1)
        else:
            for j in range(A.NS):
                ib = np.flatnonzero((jb == j) & np.isfinite(x))
                if len(ib) < 3:
                    continue
                q1, q2 = np.quantile(x[ib], [1 / 3, 2 / 3])
                lab[ib] = np.where(x[ib] <= q1, 0, np.where(x[ib] <= q2, 1, 2))
        labs[t] = lab
    res_v = {k: [] for k in ["DATA"] + A.HYPS[1:]}
    for q in range(3):
        ys, ss, th_ = [], [], {k: [] for k in A.HYPS[1:]}
        for t in TAGS:
            sm = S[t]; lq = np.where(labs[t] == q, 0, -1)
            mH, sH = cell_means(t, "H0", lq)
            r, e, n = A.cell_rb(sm["s"], sm["vt"], lq, 1, modmed, A.NBOOT, (20261203, A.SIDX[t], 50 + vi_, q))
            ok = n[:, 0] >= A.NMIN
            ys += list((r[:, 0] - mH[:, 0])[ok]); ss += list(np.sqrt(e[:, 0] ** 2 + sH[:, 0] ** 2 / A.R)[ok])
            for key in A.HYPS[1:]:
                th_[key] += list((cell_means(t, key, lq)[0][:, 0] - mH[:, 0])[ok])
        ys, ss = np.array(ys), np.array(ss)
        if len(ys) == 0:
            for key in res_v:
                res_v[key].append((float("nan"), float("nan")))
            continue
        w = 1 / ss ** 2
        res_v["DATA"].append((float(np.sum(w * ys) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))))
        for key in A.HYPS[1:]:
            res_v[key].append((float(np.sum(w * np.array(th_[key])) / np.sum(w)), 0.0))
    d0, d2 = res_v["DATA"][0], res_v["DATA"][2]
    trend = d2[0] - d0[0]; st = math.hypot(d0[1], d2[1])
    tr = {k: res_v[k][2][0] - res_v[k][0][0] for k in res_v if k != "DATA"}
    stt = math.hypot(st, max(abs(tr["H0_flat"]), abs(tr["H0_f1.3"])))
    def w_(z):
        if all(abs(trend - tr[k]) >= z * stt for k in ("T_canonical", "T_alt", "H2_canonical", "H2_alt")):
            return "ARTEFACT FINGERPRINT"
        return "NO TREND" if abs(trend) < 2 * stt else "UNDECIDED"
    return dict(terciles=res_v["DATA"], trend=trend, sigma=stt, z=trend / stt, template_trends=tr, word_382=w_(Z20), word_36=w_(3.6153))


out = {}
old = list(S["U"]["var"])
for vi_, vn in enumerate(old):
    out[vn] = score(vn, vi_ if vi_ < 8 else 100 + vi_)
lines.append("  variable                         bottom            middle            top               trend (z)                templates T/H2 can   word 3.82 (word 3.6)")
for vn, x in out.items():
    tc = x["terciles"]
    f = lambda p: "      n/a       " if not np.isfinite(p[0]) else f"{p[0]:+.4f}+-{p[1]:.4f}"
    lines.append(f"  {vn:32s} {f(tc[0])} {f(tc[1])} {f(tc[2])} {x['trend']:+.4f}+-{x['sigma']:.4f} ({x['z']:+.2f}) "
                 f"{x['template_trends']['T_canonical']:+.4f}/{x['template_trends']['H2_canonical']:+.4f}  {x['word_382']} ({x['word_36']})")
lines.append("Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.")
print("\n".join(lines))
open(os.path.join(HERE, "asx1_t2b.out"), "w").write("\n".join(lines) + "\n")
json.dump(out, open(os.path.join(HERE, "asx1_t2b.json"), "w"), indent=1, default=float)
