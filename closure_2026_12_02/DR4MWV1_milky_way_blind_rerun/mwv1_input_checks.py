#!/usr/bin/env python3
"""DR4MWV1 step 2: independent checks of the SB1 DR4 proper-motion file (own code, not the lane's).

  python3 -B mwv1_input_checks.py CATALOGUE.fits PM.csv [PM_SINGLE.csv]
Reads only; writes nothing; no network. kappa = 1/2 FITTED; footings never pooled. Not a result about any theory.
"""
import csv, hashlib, math, socket, sys
socket.socket.connect = socket.create_connection = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("no network"))
import numpy as np
from astropy.io import fits


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 24), b""):
            h.update(c)
    return h.hexdigest()


def read_pm(path):
    with open(path, newline="", encoding="utf-8") as fh:
        r = csv.reader(fh); hdr = next(r); rows = [row for row in r if row]
    col = {h: i for i, h in enumerate(hdr)}
    sid = [int(x[col["source_id"]]) for x in rows]           # exact integers
    d4 = [int(x[col["dr4_source_id"]]) for x in rows]
    num = {k: np.array([float(x[col[k]]) for x in rows]) for k in
           ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "n_candidates", "ang_dist", "mag_diff")}
    tab = [x[col["pm_table"]] for x in rows]
    return hdr, sid, d4, num, tab


def report(path, cat_sid, cat_pmra, cat_pmdec):
    hdr, sid, d4, num, tab = read_pm(path)
    n = len(sid)
    print(f"\n== {path.split('/')[-1]}: sha256 {sha(path)[:16]}; data rows {n}; columns {hdr}")
    print(f"pm_table counts: " + ", ".join(f"{t} {tab.count(t)}" for t in sorted(set(tab))))
    print(f"duplicate source_id: {n - len(set(sid))}; duplicate dr4_source_id: {n - len(set(d4))}; "
          f"dr4_source_id != source_id: {sum(a != b for a, b in zip(sid, d4))}")
    for k, v in num.items():
        print(f"  {k:<16} non-finite {int((~np.isfinite(v)).sum())}; exact zeros {int((v == 0).sum())}; "
              f"min {np.nanmin(v):.6g} median {np.nanmedian(v):.6g} max {np.nanmax(v):.6g}")
    print(f"  |pmra_pmdec_corr| > 1: {int((np.abs(num['pmra_pmdec_corr']) > 1).sum())}; errors <= 0: "
          f"{int((num['pmra_error'] <= 0).sum() + (num['pmdec_error'] <= 0).sum())}")
    nc = num["n_candidates"]
    print("  n_candidates distribution: " + ", ".join(f"{int(k)}: {int((nc == k).sum())}" for k in np.unique(nc)))
    idx = {s: i for i, s in enumerate(cat_sid)}
    j = np.array([idx.get(s, -1) for s in sid])
    print(f"  rows whose source_id is in the catalogue: {int((j >= 0).sum())} of {n}; catalogue stars without a row: "
          f"{len(cat_sid) - len(set(sid) & set(cat_sid))}")
    dra = np.abs(num["pmra"] - cat_pmra[j]); dde = np.abs(num["pmdec"] - cat_pmdec[j])
    print(f"  K4 recomputed: median |DR4 - DR3| pmra {np.median(dra):.5f}, pmdec {np.median(dde):.5f} mas/yr")
    for q in (90, 99, 99.9):
        print(f"    {q}th percentile |dpm|: pmra {np.percentile(dra, q):.4f}, pmdec {np.percentile(dde, q):.4f} mas/yr")
    big = np.hypot(dra, dde)
    for t in (0.5, 1.0, 2.0, 5.0):
        print(f"    rows with |dpm| > {t} mas/yr: {int((big > t).sum())}")
    ad, md = num["ang_dist"], num["mag_diff"]
    print(f"  ang_dist (mas): median {np.median(ad):.3f}; > 60 mas {int((ad > 60).sum())}; > 120 mas {int((ad > 120).sum())}; "
          f"> 1000 mas {int((ad > 1000).sum())}; max {ad.max():.1f}")
    print(f"  mag_diff: |dG| > 0.5 {int((np.abs(md) > 0.5).sum())}; outside ESA's probable window [-0.25, 0.35] "
          f"{int(((md < -0.25) | (md > 0.35)).sum())}; ang > 60 mas or outside window {int(((ad > 60) | (md < -0.25) | (md > 0.35)).sum())}")
    return dict(sid=np.array(sid, dtype=np.int64), ad=ad, md=md, big=big, tab=np.array(tab), nc=nc)


def main():
    cat, pm = sys.argv[1], sys.argv[2]
    print(f"catalogue sha256 {sha(cat)[:16]}")
    d = fits.open(cat, memmap=True)[1].data
    cat_sid = [int(x) for x in np.asarray(d["GAIAEDR3_SOURCE_ID_x"]).astype(np.int64)]
    cat_pmra = np.asarray(d["GAIAEDR3_PMRA"], dtype=np.float64); cat_pmdec = np.asarray(d["GAIAEDR3_PMDEC"], dtype=np.float64)
    print(f"catalogue rows {len(cat_sid)}; distinct ids {len(set(cat_sid))}")
    report(pm, cat_sid, cat_pmra, cat_pmdec)
    for extra in sys.argv[3:]:
        report(extra, cat_sid, cat_pmra, cat_pmdec)


if __name__ == "__main__":
    main()
