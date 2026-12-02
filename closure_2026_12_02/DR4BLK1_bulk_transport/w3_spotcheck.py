#!/usr/bin/env python3
"""DR4BLK1 W3, check C7 (ADDENDUM_W3_2026-12-02.md W3.2, as B6 of the criteria): the archive spot-check of the bulk cones.
READ-ONLY on the archive fetch's folder (real_research/data/widebinaries/dr4_extract/dp3_q1/) and on W3's output; no
network; writes nothing but its own report (stdout, and --report if given, outside the archive folder).

units  (default) The archive fetch's cache (q1_<tag>_cache/index.jsonl and its accepted batch files b*.fits, read
       through the fetcher's own table_arrays) is compared in full with W3's raw rows (q1_<tag>_bulkcache/fits/p*.fits)
       for the same source_id ranges (the union of the archive's completed units): same identifier set, same values
       (integers exact; floats equal after casting both to the archive column's datatype; NaN = NaN), same NULL G. Run
       only when the completed units cover at least --min-pairs pairs (a pair counts when every level-12 pixel of its
       plan lies in a completed unit); otherwise the word is SPOT-CHECK PENDING.
full   The two neighbour files (q1_<tag>_neighbours.fits of the archive fetch and of W3) compared in full: same
       (pair_id, comp, source_id) set and the same values, after checking both manifests name the same pairs file.
Words: SPOT-CHECK PENDING / TRANSPORT IDENTICAL (with pairs and rows compared) / TRANSPORT DIFFERS (with counts). If they
differ, the archive rows govern. No cut, no statistic, no verdict on any science question.
Run (examples):
  python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_spotcheck.py --stage-a real_research/data/widebinaries/dr4_extract/stage_A.npz \
     --pairs-csv dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/candidates_dr4.csv --tag dr4_all
  python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_spotcheck.py --full --tag dr4_all"""
import sys
sys.dont_write_bytecode = True
import argparse, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w3_cones as WC
WC.guard_network(allow="(no host)")
REPO = WC.REPO
ARCH = REPO / "real_research" / "data" / "widebinaries" / "dr4_extract" / "dp3_q1"
BULK = REPO / "real_research" / "data" / "widebinaries" / "dr4_extract_bulk" / "dp3_q1_bulk"
ARCH_DT = {"source_id": np.int64, "ra": np.float64, "dec": np.float64, "parallax": np.float64, "parallax_error": np.float32, "pmra": np.float64, "pmdec": np.float64,
           "pmra_error": np.float32, "pmdec_error": np.float32, "phot_g_mean_mag": np.float32}       # vosi_tables.xml datatypes (long, double, float)


def read_arrays(F, path):
    from astropy.table import Table
    return F.table_arrays(Table.read(path, format="fits"))


def cast(a, c):
    return np.asarray(a).astype(ARCH_DT[c])


def compare_rows(A, B, cols):
    """A, B: dicts of arrays keyed by source_id order; returns (n_only_A, n_only_B, {col: n value differences}, n_null_g_diff)."""
    sa, sb = np.asarray(A["source_id"], np.int64), np.asarray(B["source_id"], np.int64)
    oa, ob = np.argsort(sa, kind="stable"), np.argsort(sb, kind="stable")
    sa, sb = sa[oa], sb[ob]
    ia = np.isin(sa, sb); ib = np.isin(sb, sa)
    diffs = {}
    for c in cols:
        va, vb = cast(A[c], c)[oa][ia], cast(B[c], c)[ob][ib]
        if len(va) != len(vb):
            diffs[c] = -1; continue
        if va.dtype.kind == "f":
            same = (va == vb) | (np.isnan(va) & np.isnan(vb))
        else:
            same = va == vb
        diffs[c] = int((~same).sum())
    ga, gb = cast(A["phot_g_mean_mag"], "phot_g_mean_mag")[oa][ia], cast(B["phot_g_mean_mag"], "phot_g_mean_mag")[ob][ib]
    null_diff = int((np.isnan(ga) != np.isnan(gb)).sum()) if len(ga) == len(gb) else -1
    return int((~ia).sum()), int((~ib).sum()), diffs, null_diff, int(len(sa)), int(len(sb)), int(len(sa) - len(np.unique(sa))), int(len(sb) - len(np.unique(sb)))


def units_mode(a, F, Q1):
    cache = Path(a.archive_dir) / f"q1_{a.tag}_cache"
    idx = cache / "index.jsonl"
    if not idx.exists():
        return "SPOT-CHECK PENDING", f"no archive cache index at {idx.relative_to(REPO) if REPO in idx.parents else idx}"
    recs = [json.loads(l) for l in idx.read_text().splitlines() if l.strip()]
    batches = [r for r in recs if r["type"] == "batch"]
    units = sorted((int(u[0]), int(u[1])) for r in batches for u in r["units"])
    if not units:
        return "SPOT-CHECK PENDING", "the archive cache holds no accepted batch yet"
    spec = F.load_spec(WC.SPEC_NAME, a.spec_json)[0]
    P = F.plan_pairs(a.stage_a, a.pairs_csv, spec)
    import healpy as hp
    lo = np.array([u[0] for u in units], np.int64); hi = np.array([u[1] for u in units], np.int64)
    div = int(spec["range_div"])
    covered = 0
    for k in range(P["n_pairs"]):
        pix = set()
        for v in (P["va"][k], P["vb"][k]):
            pix.update(hp.query_disc(2 ** Q1.LEVEL, v, np.radians((P["R"][k] + Q1.MARGIN_ARCSEC) / 3600), inclusive=True, nest=True).tolist())
        p = np.array(sorted(pix), np.int64) * div
        j = np.searchsorted(lo, p, side="right") - 1
        ok = (j >= 0) & (p + div <= hi[np.clip(j, 0, None)])
        covered += bool(ok.all())
    msg = f"archive cache: {len(batches)} accepted batches, {len(units)} completed units; {covered} of {P['n_pairs']:,d} pairs fully covered"
    if covered < a.min_pairs:
        return "SPOT-CHECK PENDING", msg + f" (fewer than {a.min_pairs})"
    # the archive rows of the completed units, and W3's raw rows of the same ranges
    arr = {}
    for r in batches:
        x = read_arrays(F, cache / r["file"])
        for k, v in x.items():
            arr.setdefault(k, []).append(v)
    A = {k: np.concatenate(v) for k, v in arr.items()}
    bdir = Path(a.bulk_dir) / f"q1_{a.tag}_bulkcache" / "fits"
    bl = {}
    for f in sorted(bdir.glob("p*.fits")):
        x = read_arrays(F, f)
        s = np.asarray(x["source_id"], np.int64)
        j = np.searchsorted(lo, s, side="right") - 1
        m = (j >= 0) & (s < hi[np.clip(j, 0, None)])
        if m.any():
            for k, v in x.items():
                bl.setdefault(k, []).append(v[m])
    if not bl:
        return "TRANSPORT DIFFERS", msg + "; W3 holds no raw row in those ranges (is the bulk run done?)"
    B = {k: np.concatenate(v) for k, v in bl.items()}
    oa, ob, diffs, nd, na, nb, ra, rb = compare_rows(A, B, [c for c in F.OUT_COLS if c != "source_id"])
    same = oa == 0 and ob == 0 and not any(diffs.values()) and nd == 0 and ra == 0 and rb == 0
    detail = (msg + f"; compared {na:,d} archive rows with {nb:,d} bulk rows in the same ranges: only in the archive {oa}, only in the bulk {ob}, repeated ids {ra} / {rb}, "
              f"value differences {diffs}, NULL-G differences {nd}")
    return ("TRANSPORT IDENTICAL" if same else "TRANSPORT DIFFERS"), detail + f"; pairs covered {covered}"


def full_mode(a, F):
    pa_, pb_ = Path(a.archive_dir) / f"q1_{a.tag}_neighbours.fits", Path(a.bulk_dir) / f"q1_{a.tag}_neighbours.fits"
    if not pa_.exists():
        return "SPOT-CHECK PENDING", "the archive neighbours file does not exist yet"
    ma, mb = json.loads(Path(a.archive_manifest).read_text()), json.loads(Path(a.bulk_manifest).read_text())
    if ma.get("pairs_csv_sha256") != mb.get("pairs_csv_sha256") or ma.get("plan_hash") != mb.get("plan_hash"):
        return "TRANSPORT DIFFERS", "the two manifests name different pairs files or plans: not comparable"
    A, B = read_arrays(F, pa_), read_arrays(F, pb_)
    da = {(int(p), int(c), int(s)): i for i, (p, c, s) in enumerate(zip(A["pair_id"], A["comp"], A["source_id"]))}
    db = {(int(p), int(c), int(s)): i for i, (p, c, s) in enumerate(zip(B["pair_id"], B["comp"], B["source_id"]))}
    both = sorted(set(da) & set(db))
    ia = np.array([da[k] for k in both], int); ib = np.array([db[k] for k in both], int)
    diffs = {}
    for c in F.OUT_COLS[1:]:
        va, vb = cast(A[c], c)[ia], cast(B[c], c)[ib]
        diffs[c] = int((~((va == vb) | (np.isnan(va) & np.isnan(vb)))).sum())
    oa, ob = len(set(da) - set(db)), len(set(db) - set(da))
    same = oa == 0 and ob == 0 and not any(diffs.values()) and len(da) == len(A["source_id"]) and len(db) == len(B["source_id"])
    return ("TRANSPORT IDENTICAL" if same else "TRANSPORT DIFFERS"), (f"full comparison of the neighbour files: archive {len(A['source_id']):,d} rows, bulk {len(B['source_id']):,d}; "
                                                                      f"only in the archive {oa}, only in the bulk {ob}; value differences {diffs}; pairs {ma.get('n_pairs')}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="dr4_all")
    ap.add_argument("--archive-dir", default=str(ARCH))
    ap.add_argument("--bulk-dir", default=str(BULK))
    ap.add_argument("--stage-a")
    ap.add_argument("--pairs-csv")
    ap.add_argument("--spec-json", default=None)
    ap.add_argument("--min-pairs", type=int, default=1000)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--archive-manifest", default=str(REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "release_2026_12_02" / "manifest_q1_dr4_all.json"))
    ap.add_argument("--bulk-manifest", default=str(HERE / "w3_manifest_q1_dr4_all.json"))
    ap.add_argument("--report", default=None)
    a = ap.parse_args()
    if a.report and str(Path(a.report).resolve()).startswith(str(Path(a.archive_dir).resolve())):
        raise SystemExit("refused: the report may not be written into the archive folder")
    WC.check_hashes(WC.module_hashes(), "spot-check")
    F, Q1, W1 = WC.load_fetcher()
    if a.full:
        word, detail = full_mode(a, F)
    else:
        if not (a.stage_a and a.pairs_csv):
            raise SystemExit("units mode needs --stage-a and --pairs-csv (the same inputs as the run)")
        word, detail = units_mode(a, F, Q1)
    line = f"C7 archive spot-check of the bulk cones ({'full' if a.full else 'units'}): {word}\n  {detail}\n  transport: ESA bulk-download repository (departure, owner 2026-12-02); archive spot-check {word}"
    print(line)
    if a.report:
        Path(a.report).write_text(line + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
