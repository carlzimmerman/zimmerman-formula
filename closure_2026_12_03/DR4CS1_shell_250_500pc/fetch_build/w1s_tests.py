#!/usr/bin/env python3
"""DR4CS1 W1-shell offline tests: PATCHED COPY of closure_2026_12_02/DR4BLK1_bulk_transport/w1_tests.py
(threshold 1.75 mas, the four extra columns; diff: w1s_tests.diff). Original docstring follows.

DR4BLK1 W1 offline tests (check B1 and the twins T1, T2) on Parquet files written here with pyarrow.
No network: the reader runs on a LocalSource with the same byte-range interface.

  python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w1_tests.py              > w1_tests.out
  W1_MUTATE=1 python3 -B ... (T1: last selected row group dropped)              > w1_tests_MUTATE1.out
  W1_MUTATE=2 python3 -B ... (T2: >= for > in the parallax clause)              > w1_tests_MUTATE2.out
"""
import sys
sys.dont_write_bytecode = True
import os, socket, tempfile
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq


def _no_net(*a, **k):
    raise RuntimeError("network disabled in offline tests")


socket.socket.connect = _no_net
socket.create_connection = _no_net

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[2] / "closure_2026_12_02" / "DR4BLK1_bulk_transport"))
import w1_reader as R  # noqa: E402
import w1s_extract as X  # noqa: E402

SPEC = X.load_spec()
VOSI, _ = X.vosi_columns(set(X.needed_columns(SPEC)))
TYPES = {"source_id": pa.int64(), "ra": pa.float64(), "dec": pa.float64(), "parallax": pa.float64(),
         "parallax_error": pa.float32(), "parallax_over_error": pa.float32(), "pmra": pa.float64(),
         "pmra_error": pa.float32(), "pmdec": pa.float64(), "pmdec_error": pa.float32(),
         "pmra_pmdec_corr": pa.float32(), "ipd_frac_multi_peak": pa.int32(), "ruwe": pa.float32(),
         "phot_g_mean_mag": pa.float32(), "bp_rp": pa.float32(), "radial_velocity": pa.float32(),
         "radial_velocity_error": pa.float32(), "l": pa.float64(), "b": pa.float64(), "healpix_id": pa.string(),
         "parallax_pmra_corr": pa.float32(), "parallax_pmdec_corr": pa.float32(), "rv_nb_transits": pa.int32(),
         "rv_renormalised_gof": pa.float32()}
L0 = X.LEVEL0
results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}{('  (' + detail + ')') if detail else ''}")


def make_rows(seed=1, n=4000):
    rng = np.random.default_rng(seed)
    sid = np.sort(rng.integers(10 ** 18, 12 * L0 - 1, n, dtype=np.int64))
    rows = {
        "source_id": sid.tolist(),
        "ra": rng.uniform(0, 360, n).tolist(), "dec": rng.uniform(-90, 90, n).tolist(),
        "parallax": rng.uniform(-1, 12, n).tolist(), "parallax_error": rng.uniform(0.01, 3, n).astype(np.float32).tolist(),
        "parallax_over_error": rng.uniform(0, 60, n).astype(np.float32).tolist(),
        "pmra": rng.normal(0, 50, n).tolist(), "pmra_error": rng.uniform(0.01, 1, n).astype(np.float32).tolist(),
        "pmdec": rng.normal(0, 50, n).tolist(), "pmdec_error": rng.uniform(0.01, 1, n).astype(np.float32).tolist(),
        "pmra_pmdec_corr": rng.uniform(-1, 1, n).astype(np.float32).tolist(),
        "ipd_frac_multi_peak": rng.integers(0, 100, n).tolist(), "ruwe": rng.uniform(0.7, 3, n).astype(np.float32).tolist(),
        "phot_g_mean_mag": rng.uniform(6, 21, n).astype(np.float32).tolist(),
        "bp_rp": rng.uniform(-0.5, 4, n).astype(np.float32).tolist(),
        "radial_velocity": rng.normal(0, 30, n).astype(np.float32).tolist(),
        "radial_velocity_error": rng.uniform(0.1, 5, n).astype(np.float32).tolist(),
        "l": rng.uniform(0, 360, n).tolist(), "b": rng.uniform(-90, 90, n).tolist(), "healpix_id": ["x"] * n,
        "parallax_pmra_corr": rng.uniform(-1, 1, n).astype(np.float32).tolist(),
        "parallax_pmdec_corr": rng.uniform(-1, 1, n).astype(np.float32).tolist(),
        "rv_nb_transits": rng.integers(0, 60, n).tolist(), "rv_renormalised_gof": rng.uniform(0, 9, n).astype(np.float32).tolist()}
    # random NULLs in every nullable column except source_id and ipd
    for c in rows:
        if c in ("source_id", "ipd_frac_multi_peak", "healpix_id"):
            continue
        for i in rng.choice(n, n // 40, replace=False):
            rows[c][i] = None
    return rows


def boundary_rows():
    """Rows placed on every WHERE boundary and with a NULL in each compared column. All otherwise pass W1."""
    base = dict(parallax=5.0, parallax_over_error=np.float32(20), parallax_error=np.float32(0.2),
                phot_g_mean_mag=np.float32(15), b=30.0)
    variants = [("ok", {}), ("plx=1.75", dict(parallax=1.75)), ("plx=nextafter(1.75)", dict(parallax=np.nextafter(1.75, 9))),
                ("poe=5", dict(parallax_over_error=np.float32(5))),
                ("poe=nextafter(5)", dict(parallax_over_error=np.nextafter(np.float32(5), np.float32(9)))),
                ("perr=2", dict(parallax_error=np.float32(2))),
                ("perr=prev(2)", dict(parallax_error=np.nextafter(np.float32(2), np.float32(0)))),
                ("b=10", dict(b=10.0)), ("b=-10", dict(b=-10.0)), ("b=next(10)", dict(b=np.nextafter(10.0, 99))),
                ("b=prev(-10)", dict(b=np.nextafter(-10.0, -99))), ("b=0", dict(b=0.0)),
                ("plx=1", dict(parallax=1.0)), ("G=18", dict(phot_g_mean_mag=np.float32(18))),
                ("G=prev(18)", dict(phot_g_mean_mag=np.nextafter(np.float32(18), np.float32(0)))),
                ("plx=2", dict(parallax=2.0))]
    for c in base:
        variants.append((f"{c}=NULL", {c: None}))
    out = []
    for name, ch in variants:
        r = dict(base)
        r.update(ch)
        out.append((name, r))
    return out


def sql_truth(r):
    """Row-by-row SQL three-valued logic, written independently of the numpy masks."""
    def gt(x, y):
        return None if x is None else x > y

    def lt(x, y):
        return None if x is None else x < y

    def AND(*v):
        if any(x is False for x in v):
            return False
        if any(x is None for x in v):
            return None
        return True
    w1 = AND(gt(r["parallax"], 1.75), gt(r["parallax_over_error"], 5), lt(r["parallax_error"], 2),
             r["phot_g_mean_mag"] is not None, None if r["b"] is None else abs(r["b"]) > 10)
    s18 = AND(gt(r["parallax"], 1), gt(r["parallax_over_error"], 5), lt(r["parallax_error"], 2),
              lt(r["phot_g_mean_mag"], 18))
    return w1 is True, s18 is True


def write_file(path, rows, rg=1000, types=TYPES):
    t = pa.table({c: pa.array(v, type=types[c]) for c, v in rows.items()})
    pq.write_table(t, path, row_group_size=rg, compression="zstd", write_statistics=True)
    return t


def run_pipeline(path, parts):
    ctr = R.ByteCounter(cap=10 ** 12)
    src = R.LocalSource(str(path), ctr)
    rel = f"./data/region=T/sector_001/{Path(path).name}"
    return X.process_file(rel, src.size, ctr, SPEC, VOSI, parts, src=src), ctr


def main():
    tmp = Path(tempfile.mkdtemp(prefix="w1_tests_"))
    parts = tmp / "parts"
    parts.mkdir()
    print(f"W1 offline tests (W1_MUTATE={os.environ.get('W1_MUTATE', '') or 'off'})")
    # --- file 1: random rows + boundary rows + range-boundary ids, 5 row groups
    rows = make_rows()
    br = boundary_rows()
    # range-boundary ids: lo_k and hi_k - 1 for each chunk, plus the max id; all pass W1
    edge_ids = sorted({c["lo"] for c in SPEC["chunks"]} | {c["hi"] - 1 for c in SPEC["chunks"]})
    extra = [(f"id={i}", dict(br[0][1])) for i in edge_ids]
    n0 = len(rows["source_id"])
    allb = br + extra
    ids_b = sorted(set(range(5 * 10 ** 18, 5 * 10 ** 18 + 2 * len(br), 2)))
    for j, (name, r) in enumerate(allb):
        sid = ids_b[j] if j < len(br) else edge_ids[j - len(br)]
        rows["source_id"].append(sid)
        for c in rows:
            if c == "source_id":
                continue
            if c in r:
                v = r[c]
                rows[c].append(None if v is None else float(v))
            else:
                rows[c].append(rows[c][j % n0] if c != "radial_velocity" else None)
    o = np.argsort(np.array(rows["source_id"]), kind="stable")
    rows = {c: [v[i] for i in o] for c, v in rows.items()}
    f1 = tmp / "GaiaSource_T_001_001.parquet"
    t_full = write_file(f1, rows)
    md = pq.ParquetFile(f1).metadata
    check("test file has several row groups", md.num_row_groups >= 4, f"{md.num_row_groups} row groups")

    # B1a: row-group reads (all 18 columns) equal a full scan; ids, types and NULLs kept
    ctr = R.ByteCounter(cap=10 ** 12)
    rp = R.RemoteParquet(R.LocalSource(str(f1), ctr))
    cols = X.needed_columns(SPEC)
    parts_t = [rp.read_columns(g, cols)[0] for g in rp.selected_row_groups()]
    t_rg = pa.concat_tables(parts_t)
    t_ref = pq.read_table(f1, columns=cols)
    check("B1 row-group reads equal a full scan (values, NULLs, types)", t_rg.equals(t_ref),
          f"{t_rg.num_rows} vs {t_ref.num_rows} rows")
    sid = t_rg.column("source_id").to_numpy()
    n19 = int((sid >= 10 ** 18).sum())
    check("B1 19-digit source_id survive as int64 (exact, incl. the range-edge ids)",
          t_rg.schema.field("source_id").type == pa.int64() and n19 > 3000
          and np.array_equal(sid, np.array(rows["source_id"], dtype=np.int64)), f"{n19} ids with 19 digits")
    check("B1 float32 / float64 kept", t_rg.schema.field("parallax_error").type == pa.float32()
          and t_rg.schema.field("parallax").type == pa.float64())
    check("B1 NULLs come back as NULL (never 0)",
          t_rg.column("radial_velocity").null_count == t_ref.column("radial_velocity").null_count > 0)
    check("reader fetched footer by byte ranges and no read missed the prefetched chunks",
          rp.f.misses == 0, f"{ctr.n:,d} bytes of {f1.stat().st_size:,d}, misses {rp.f.misses}")

    # B1b: WHERE with SQL semantics on the boundary rows + the random rows; chunk assignment
    rec, _ = run_pipeline(f1, parts)
    z = np.load(parts / rec["part"])
    truth_w1, truth_s18 = [], []
    for i in range(len(rows["source_id"])):
        r = {c: rows[c][i] for c in ("parallax", "parallax_over_error", "parallax_error", "phot_g_mean_mag", "b")}
        a, b = sql_truth(r)
        if a:
            truth_w1.append(rows["source_id"][i])
        if b:
            truth_s18.append(rows["source_id"][i] >> X.HPX7_SHIFT)
    got = z["source_id"]
    check("B5-offline W1 rows equal the row-by-row SQL truth", np.array_equal(np.sort(got), np.sort(truth_w1)),
          f"pipeline {len(got)}, truth {len(truth_w1)}")
    want_names = {"ok", "plx=nextafter(1.75)", "plx=2", "poe=nextafter(5)", "perr=prev(2)", "b=next(10)", "b=prev(-10)",
                  "G=18", "G=prev(18)"}
    passed = {name for j, (name, _) in enumerate(br) if ids_b[j] in set(got.tolist())}
    check("boundary rows: only the strictly-inside ones pass W1", passed == want_names,
          f"passed {sorted(passed)}")
    hp, hn = np.unique(np.array(truth_s18, dtype=np.int64), return_counts=True)
    check("Sigma_18 counts equal the SQL truth (GROUP BY hpx7)",
          np.array_equal(z["s18_hpx7"], hp) and np.array_equal(z["s18_n"], hn))
    ck = z["chunk"]
    ok = all((SPEC["chunks"][k]["lo"] <= s < SPEC["chunks"][k]["hi"]) for s, k in zip(got, ck)) and (ck >= 0).all()
    edge_ok = all(e in set(got.tolist()) for e in edge_ids)
    check("chunk assignment by the printed ranges, ids on every range edge", ok and edge_ok)
    rv = z["radial_velocity"]
    check("kept NULL floats are NaN, not 0", rec["kept_nulls"]["radial_velocity"] == int(np.isnan(rv).sum()) > 0)
    check("D1: ipd_frac_multi_peak written as int16", z["ipd_frac_multi_peak"].dtype == np.int16)
    kept = np.isin(np.array(rows["source_id"]), got)
    ex_ok = all(np.array_equal(z["x_" + c][z["xv_" + c]], np.array([v for v, k in zip(rows[c], kept) if k and v is not None], dtype=z["x_" + c].dtype))
                and int((~z["xv_" + c]).sum()) == sum(1 for v, k in zip(rows[c], kept) if k and v is None) for c in X.EXTRA_COLS)
    check("W1-shell extras: kept values and NULL masks equal the input rows", ex_ok)

    # B3-offline: pipeline rows equal an independent full read + pyarrow-expression WHERE
    X.PARTS_FOR_COMPARE = parts
    probs = X.compare_file(rec, pq.read_table(f1, columns=cols), SPEC, VOSI)
    check("B3-offline pipeline equals independent read", not probs, "; ".join(probs))

    # FITS writer round trip, read the way build_catalog stage A reads (np.array(d[c]))
    from astropy.io import fits
    vc = {c: VOSI[c] for c in SPEC["columns"]}
    fp = tmp / "chunk_00.fits"
    X.write_fits(fp, {c: z[c] for c in SPEC["columns"]}, {c: v["unit"] for c, v in vc.items() if v["unit"]},
                 {}, {}, {c: X.VO2FITS[v["datatype"]] for c, v in vc.items()})
    with fits.open(fp, memmap=True) as h:
        d = h[1].data
        names = list(d.columns.names)
        forms = [c.format for c in d.columns]
        back = {c: np.array(d[c]) for c in names}
    check("FITS columns and order as the SELECT", names == SPEC["columns"])
    check("FITS formats K D D D E D D E E E E E E I E E (as the archive's DR3 chunk minus non_single_star)",
          forms == list("KDDDEDDEEEEEEIEE"), " ".join(forms))
    same = all(np.array_equal(back[c], z[c], equal_nan=(z[c].dtype.kind == "f")) for c in names)
    check("FITS round trip exact (NaN for NULL floats)", same)

    # B4 negative: wrong datatype and missing column must be refused
    t2 = dict(TYPES); t2["parallax"] = pa.float32()
    f2 = tmp / "GaiaSource_T_001_002.parquet"
    write_file(f2, {c: rows[c][:50] for c in rows}, types=t2)
    try:
        run_pipeline(f2, parts); refused = False
    except SystemExit as e:
        refused = "B4 STOP" in str(e)
    check("B4 refuses a column with another datatype", refused)
    f3 = tmp / "GaiaSource_T_001_003.parquet"
    write_file(f3, {c: rows[c][:50] for c in rows if c != "b"})
    try:
        run_pipeline(f3, parts); refused = False
    except SystemExit as e:
        refused = "absent" in str(e)
    check("B4 refuses a missing column (no recomputed b)", refused)
    r4 = {c: rows[c][:50] for c in rows}
    r4["ipd_frac_multi_peak"][3] = 40000
    f4 = tmp / "GaiaSource_T_001_004.parquet"
    write_file(f4, r4)
    try:
        run_pipeline(f4, parts); refused = False
    except SystemExit as e:
        refused = "D1 STOP" in str(e)
    check("D1 refuses an ipd_frac_multi_peak value outside int16 (no clipping)", refused)

    n_ok = sum(results)
    print(f"{n_ok}/{len(results)} PASS")
    for p in sorted(tmp.rglob("*"), reverse=True):
        p.unlink() if p.is_file() else p.rmdir()
    tmp.rmdir()
    return 0 if n_ok == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
