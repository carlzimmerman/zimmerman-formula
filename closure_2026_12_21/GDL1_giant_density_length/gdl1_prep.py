#!/usr/bin/env python3
"""GDL1 prep (criteria sections 1-2): the anticentre giants and the completeness tables. No density and no radius is computed here.
  python3 -B gdl1_prep.py DR4_DIR WORKDIR COUNTS.csv OUT.npz      (all outside the repository)"""
import csv, glob, hashlib, os, sys, time
import numpy as np, pyarrow as pa, pyarrow.csv as pc
pa.set_cpu_count(6); d4, wd, cf, out = sys.argv[1:5]; t0 = time.time()
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()
xp = os.path.join(wd, "mwd1_xmatch.npz"); s = sha(xp); print("xmatch", s[:16]); assert s.startswith("4318dcaae1864c8e")
Z = np.load(xp); sid = Z["source_id"]; order = np.sort(sid)
RPE, BE, LE, CE = np.arange(8, 17.01, .25), np.array([0, 2.5, 5, 10, 15.01]), np.arange(80, 281, 20.), np.array([1, 1.4, 1.7, 2, 2.3, 2.6, 3, 3.5, 4.2, 9.])
tot = np.zeros((len(RPE) - 1, len(BE) - 1, len(LE) - 1)); hit = tot.copy(); n = 0; col = ["source_id", "l", "b", "phot_bp_mean_mag", "phot_rp_mean_mag", "logg"]
for f in sorted(glob.glob(os.path.join(d4, "mwd1_dr4_chunk_*.csv"))):
    if os.path.getsize(f) < 1000: continue
    T = pc.read_csv(f, convert_options=pc.ConvertOptions(include_columns=col, column_types={"source_id": pa.int64(), **{c: pa.float64() for c in col[1:]}})); A = {c: T[c].to_numpy(zero_copy_only=False) for c in col}; n += len(A["l"])
    m = (A["l"] > 80) & (A["l"] < 280) & (A["phot_bp_mean_mag"] - A["phot_rp_mean_mag"] >= 1) & (A["logg"] < 3); i = A["source_id"][m]; j = np.clip(np.searchsorted(order, i), 0, len(order) - 1); ok = order[j] == i
    P = np.stack([A["phot_rp_mean_mag"][m], np.abs(A["b"][m]), A["l"][m]], 1); tot += np.histogramdd(P, (RPE, BE, LE))[0]; hit += np.histogramdd(P[ok], (RPE, BE, LE))[0]
print(f"DR4 rows {n}; anticentre giants {int(tot.sum())}, with a Zhang match {hit.sum() / tot.sum():.4f}; {time.time() - t0:.0f} s"); assert n == 24615914
X = {k: Z[k] for k in ("l", "b", "bp", "rp", "logg", "z_w", "z_werr", "z_E", "z_qf", "z_feh")}
m = (X["l"] > 80) & (X["l"] < 280) & (X["bp"] - X["rp"] >= 1) & (X["logg"] < 3) & (X["z_w"] > 0); X = {k: v[m] for k, v in X.items()}; P = np.stack([X["rp"], X["bp"] - X["rp"], np.abs(X["b"])], 1); q = X["z_qf"] < 8
qt, qh = np.histogramdd(P, (RPE, CE, BE))[0], np.histogramdd(P[q], (RPE, CE, BE))[0]
r = np.array([[float(v) for v in l] for l in list(csv.reader(open(cf)))[1:]]); rv = np.zeros((2, len(RPE) - 1, len(BE) - 1)); ab = np.where(r[:, 2] >= 0, r[:, 2], -r[:, 2] - 1) * 2.5
for c in range(2): rv[c] = np.histogram2d(r[:, 0] / 4 + .1, ab + .1, (RPE, BE), weights=r[:, 3 + c])[0]
np.savez(out, RPE=RPE, BE=BE, LE=LE, CE=CE, m_all=tot, m_hit=hit, q_all=qt, q_hit=qh, rv_all=rv[0], rv_hit=rv[1], **X)
for a in range(9, 16): i = (RPE[:-1] >= a) & (RPE[:-1] < a + 1); print(f"  RP {a}-{a + 1}: matched {hit[i].sum() / tot[i].sum():.3f} (by latitude {(hit[i].sum((0, 2)) / tot[i].sum((0, 2))).round(3)}); quality {qh[i].sum() / qt[i].sum():.3f} (by latitude {(qh[i].sum((0, 1)) / qt[i].sum((0, 1))).round(3)})")
b = (X["z_w"] > 0) & q & (X["rp"] + 5 * np.log10(X["z_w"] / 100) - 1.6 * X["z_E"] < -1.5); h = np.histogram(X["logg"][b], np.arange(0, 3.01, .25))[0]; print("  bright giants (M < -1.5) by DR4 logg, 0 to 3 in steps of 0.25:", h.tolist())
print(f"kept {len(X['l'])}; {time.time() - t0:.0f} s; sha256 {sha(out)}")
