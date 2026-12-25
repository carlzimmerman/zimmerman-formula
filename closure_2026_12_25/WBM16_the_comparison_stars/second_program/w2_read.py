"""WBM16 second program, step 1: own reader. One visit = weighted mean of the AF1..AF9 positions Gaia's own solution used.
 python3 -B w2_read.py part parts
Mode real: field, controls, all pair stars, after the lock. Mode dry: only stars read in WBM15, from A1 files, never one of the field or control lists.
Choice: inside a visit a position over 3 widths off gets a smaller weight (Huber), none is dropped; of two rows for one crossing the one with more positions stays."""
from w2_lib import *
import gzip, csv
csv.field_size_limit(10 ** 9); part, parts = int(sys.argv[1]), int(sys.argv[2])
if MODE == "real": where = lock()
elif MODE == "dry":
    W = who(); old = np.load(os.path.join(EXT, "wbm15_second/visits_padded.npz"))["ids"]; allow = set(old[~np.isin(old, np.r_[W["field"], W["ctrl"]])].tolist())
    where = {int(i): r["file"] for r in records() if r["queue"] == "A1" for i in r["ids"] if int(i) in allow}
    if any(not f.startswith("A1_") for f in where.values()): sys.exit("a star outside the A1 files")
else: sys.exit("mode?")
files = sorted(set(where.values()))[part::parts]; by = {}
for i, f in where.items(): by.setdefault(f, set()).add(str(i))
YR = 365.25 * 86400e9; T0 = 236682 * 10 ** 12                    # 2017.5, in ns after 2010.0
cut = lambda s: s.strip().strip("[]").replace(" ", "").split(",")[1:10]
num = lambda s: np.array([a if a != "null" else "nan" for a in cut(s)], float)


def visit(x, e):
    m = np.median(x); w = 1 / e ** 2; s = 1.4826 * np.median(np.abs(x - m)) if len(x) > 3 else 0.
    for _ in range(8): q = w * np.minimum(1, 3 * np.maximum(e, s) / np.maximum(np.abs(x - m), 1e-12)); m = (q * x).sum() / q.sum()
    return m, q


out = []; bad = none = 0
for f in files:
    with gzip.open(os.path.join(EA, "raw", f), "rt") as h:
        rd = csv.reader(l for l in h if not l.startswith("#")); C = {k: i for i, k in enumerate(next(rd))}
        for r in rd:
            if r[C["source_id"]] not in by[f]: continue          # nothing of any other star is looked at
            try:
                x, e, th = num(r[C["centroid_pos_al"]]), num(r[C["centroid_pos_error_al"]]), np.radians(num(r[C["scan_pos_angle"]])); used = np.array([a.lower() == "true" for a in cut(r[C["used_by_agis_al"]])])
                t = np.array([np.nan if a == "null" else int(a) - T0 for a in cut(r[C["obs_time_tcb"]])], float); bc, pf = float(r[C["obs_time_bary_corr"]]), float(r[C["parallax_factor_al"]])
            except (ValueError, IndexError): bad += 1; continue
            k = used & np.isfinite(x + e + th + t) & (e > 0)
            if not k.any(): none += 1; continue
            m, w = visit(x[k], e[k]); full = w.sum(); mean = lambda a: (w * a).sum() / full
            out.append((int(r[C["source_id"]]), (mean(t[k]) + bc) / YR, mean(np.sin(th[k])), mean(np.cos(th[k])), pf, m, full ** -.5, k.sum(), ((x[k] - m) ** 2).sum(), r[C["multipeak"]] == "True", r[C["blended"]] == "True"))
V = {k: np.array(v) for k, v in zip("sid t s c f w e n ss multi blend".split(), zip(*out))}; V["n"] = V["n"].astype(float); assert V["sid"].dtype == np.int64
o = np.lexsort((-V["n"], V["t"].round(5), V["sid"])); V = {k: v[o] for k, v in V.items()}; twin = np.r_[False, (np.diff(V["sid"]) == 0) & (np.abs(np.diff(V["t"])) * 365.25 * 1440 < 1)]; V = {k: v[~twin] for k, v in V.items()}
np.savez(os.path.join(OUT, "visits_%d.npz" % part), **V)
say("part", part, "files", len(files), "stars", len(np.unique(V["sid"])), "of", sum(len(by[f]) for f in files), "wanted, visits", len(V["t"]), "rows Gaia left empty", bad, "without a used position", none, "second rows of one crossing", int(twin.sum()))
