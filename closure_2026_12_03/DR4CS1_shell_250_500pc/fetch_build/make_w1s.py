#!/usr/bin/env python3
"""DR4CS1 fetch-and-build lane: write the W1-shell copies from the frozen-by-use W1 files (never edited).

  python3 -B closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_build/make_w1s.py

Reads  closure_2026_12_02/DR4BLK1_bulk_transport/w1_extract.py, w1_tests.py and
       dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G3_queries.adql (read only),
writes fetch_build/w1s_extract.py, w1s_tests.py, CS1_queries.adql and unified diffs (*.diff) of each against its source.
Every replacement must match exactly once (else it refuses). The only changes: the parallax threshold 3.5 -> 1.75 mas
(GO DR4CS1 FETCH 2026-12-03), the output folders (a new folder for the shell, never the 12-02 ones), the per-product
cap 150 -> 250 GB inside the GO line's 300 GB total, four extra phase-2 columns kept in a separate file
(parallax_pmra_corr, parallax_pmdec_corr for stage G; rv_nb_transits, rv_renormalised_gof for VET1 V2), and the
memory guard 1.35 -> 3.0 GB (more kept rows per file). kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import difflib, hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
SRC = REPO / "closure_2026_12_02/DR4BLK1_bulk_transport"
G3 = REPO / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G3_queries.adql"


def rep(text, old, new, count=1):
    n = text.count(old)
    if n != count:
        raise SystemExit(f"refusing: {old[:90]!r} found {n} times, expected {count}")
    return text.replace(old, new)


def extract_patches(t):
    t = rep(t, '"""DR4BLK1 product W1: the G3 base extract from ESA\'s bulk Parquet files (criteria FROZEN_CRITERIA.md, section 2 W1).\n',
            '"""DR4CS1 W1-shell: PATCHED COPY of closure_2026_12_02/DR4BLK1_bulk_transport/w1_extract.py (diff: w1s_extract.diff),\n'
            'written by make_w1s.py. Shell base extract for 250 <= d < 500 pc: WHERE as W1 with parallax > 1.75 mas (GO DR4CS1 FETCH\n'
            '2026-12-03); new output folder; per-product cap 250 GB inside the GO line\'s 300 GB total; four extra phase-2 columns\n'
            '(parallax_pmra_corr, parallax_pmdec_corr, rv_nb_transits, rv_renormalised_gof) kept in separate files; memory guard 3 GB.\n'
            'Original docstring follows.\n\n'
            'DR4BLK1 product W1: the G3 base extract from ESA\'s bulk Parquet files (criteria FROZEN_CRITERIA.md, section 2 W1).\n')
    t = rep(t, 'HERE = Path(__file__).resolve().parent\nREPO = HERE.parents[1]\nsys.path.insert(0, str(HERE))\n',
            'HERE = Path(__file__).resolve().parent\nREPO = HERE.parents[2]\n'
            'sys.path.insert(0, str(REPO / "closure_2026_12_02" / "DR4BLK1_bulk_transport"))   # w1_reader, unedited\n')
    t = rep(t, 'ADQL = REPO / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G3_queries.adql"\n',
            'ADQL = HERE / "CS1_queries.adql"\n')
    t = rep(t, 'OUT = REPO / "real_research/data/widebinaries/dr4_extract_bulk"\nPARTS = OUT / "parts"\nLISTING = OUT / "listing"\n'
               'CAP = 150 * 10 ** 9            # 150 GB, decimal\n',
            'SHELL = REPO / "real_research/data/widebinaries/dr4cs1_shell"\n'
            'OUT = SHELL / "side/real_research/data/widebinaries/dr4_extract"\nPARTS = SHELL / "w1s_parts"\nLISTING = SHELL / "w1s_listing"\n'
            'CAP = 250 * 10 ** 9            # 250 GB per product, decimal (GO DR4CS1 FETCH: 300 GB total over all products)\n'
            'TOTAL_CAP = 300 * 10 ** 9\nLEDGER = SHELL / "transfer_ledger.json"   # bytes of the lane\'s OTHER products\n')
    t = rep(t, 'WHERE_IMPL = ("parallax > 3.5 AND', 'WHERE_IMPL = ("parallax > 1.75 AND')
    t = rep(t, 'D1_COL = "ipd_frac_multi_peak"\n',
            'D1_COL = "ipd_frac_multi_peak"\n'
            'EXTRA_COLS = ["parallax_pmra_corr", "parallax_pmdec_corr", "rv_nb_transits", "rv_renormalised_gof"]\n')
    t = rep(t, '    return spec["columns"] + [c for c in FILTER_COLS if c not in spec["columns"]]\n',
            '    return spec["columns"] + [c for c in FILTER_COLS if c not in spec["columns"]] + EXTRA_COLS\n')
    t = rep(t, '            if c == D1_COL and got == pa.int32() and want == pa.int16():\n',
            '            if (c == D1_COL or c in EXTRA_COLS) and got == pa.int32() and want == pa.int16():\n')
    t = rep(t, '        c1 = vp & ((p >= 3.5) if MUTATE == "2" else (p > 3.5))\n',
            '        c1 = vp & ((p >= 1.75) if MUTATE == "2" else (p > 1.75))\n')
    t = rep(t, '    other = [c for c in spec["columns"] if c not in FILTER_COLS]\n',
            '    other = [c for c in spec["columns"] if c not in FILTER_COLS] + EXTRA_COLS\n')
    t = rep(t, '                row[c] = v\n            del t2\n',
            '                row[c] = v\n'
            '            for c in EXTRA_COLS:                       # W1-shell extras: kept rows only, bulk type, NULL mask kept\n'
            '                v, valid = _vals(t2, c)\n'
            '                row["x_" + c], row["xv_" + c] = v[idx], valid[idx]\n'
            '            del t2\n')
    t = rep(t, '    if keep_parts:\n        allrows = {c: np.concatenate([p[c] for p in keep_parts]) for c in spec["columns"]}\n'
               '    else:\n        allrows = {c: np.zeros(0, dtype=(VO2NP[vosi[c]["datatype"]] if c != D1_COL else np.int16))\n'
               '                   for c in spec["columns"]}\n',
            '    if keep_parts:\n        allrows = {c: np.concatenate([p[c] for p in keep_parts]) for c in keep_parts[0]}\n'
            '    else:\n        allrows = {c: np.zeros(0, dtype=(VO2NP[vosi[c]["datatype"]] if c != D1_COL else np.int16))\n'
            '                   for c in spec["columns"]}\n'
            '        allrows.update({"x_" + c: np.zeros(0, VO2NP[vosi[c]["datatype"]]) for c in EXTRA_COLS})\n'
            '        allrows.update({"xv_" + c: np.zeros(0, bool) for c in EXTRA_COLS})\n')
    t = rep(t, '            if rss_now() > 1_350_000_000:      # every job under 1.5 GB: stop before reaching it (resumable)\n',
            '            if rss_now() > 3_000_000_000:      # W1-shell: guard raised to 3 GB (more kept rows per file)\n')
    t = rep(t, 'above the 1.35 GB guard', 'above the 3.0 GB guard')
    t = rep(t, '    w1 = ((f("parallax") > 3.5) &', '    w1 = ((f("parallax") > 1.75) &')
    t = rep(t, '            if not eq:\n                probs.append(f"{c}: values differ")\n',
            '            if not eq:\n                probs.append(f"{c}: values differ")\n'
            '        for c in EXTRA_COLS:                           # W1-shell extras against the independent read\n'
            '            col = a.column(c).combine_chunks()\n'
            '            valid = np.asarray(col.is_valid().to_numpy(zero_copy_only=False), bool)[o2]\n'
            '            y = (col.fill_null(float("nan")) if pa.types.is_floating(col.type) else col.fill_null(0)).to_numpy(zero_copy_only=False)[o2]\n'
            '            x, xv = part["x_" + c][o1], part["xv_" + c][o1]\n'
            '            if not (np.array_equal(xv, valid) and np.array_equal(x[xv], y[valid])):\n'
            '                probs.append(f"extra {c}: values differ")\n')
    t = rep(t, 'names = dict(c1="parallax > 3.5",', 'names = dict(c1="parallax > 1.75",')
    # assembly: the extras file, and the manifest texts
    t = rep(t, '    npix = 12 * 4 ** 7\n    acc = np.zeros(npix, np.int64)\n',
            '    ex = {k: [] for k in ["source_id"] + ["x_" + c for c in EXTRA_COLS] + ["xv_" + c for c in EXTRA_COLS]}\n'
            '    for r in recs:\n'
            '        z = np.load(PARTS / r["part"])\n'
            '        for k in ex:\n'
            '            ex[k].append(z[k])\n'
            '    ex = {k: np.concatenate(v) for k, v in ex.items()}\n'
            '    o = np.argsort(ex["source_id"], kind="stable")\n'
            '    ex = {k: v[o] for k, v in ex.items()}\n'
            '    assert len(np.unique(ex["source_id"])) == len(ex["source_id"]), "repeated source_id among the extras"\n'
            '    for c in ("parallax_pmra_corr", "parallax_pmdec_corr"):\n'
            '        assert ex["x_" + c].dtype == np.float32, (c, ex["x_" + c].dtype)\n'
            '    np.savez(OUT / "corr_extract.npz", source_id=ex["source_id"], parallax_pmra_corr=ex["x_parallax_pmra_corr"],\n'
            '             parallax_pmdec_corr=ex["x_parallax_pmdec_corr"], parallax_pmra_corr_valid=ex["xv_parallax_pmra_corr"],\n'
            '             parallax_pmdec_corr_valid=ex["xv_parallax_pmdec_corr"])\n'
            '    np.savez(OUT / "vet1_gs_extract.npz", source_id=ex["source_id"], rv_nb_transits=ex["x_rv_nb_transits"],\n'
            '             rv_nb_transits_valid=ex["xv_rv_nb_transits"], rv_renormalised_gof=ex["x_rv_renormalised_gof"],\n'
            '             rv_renormalised_gof_valid=ex["xv_rv_renormalised_gof"])\n'
            '    man["extras"] = {f: dict(sha256=_sha_file(OUT / f), rows=int(len(ex["source_id"])),\n'
            '                             nulls={c: int((~ex["xv_" + c]).sum()) for c in EXTRA_COLS},\n'
            '                             dtypes={c: str(ex["x_" + c].dtype) for c in EXTRA_COLS})\n'
            '                     for f in ("corr_extract.npz", "vet1_gs_extract.npz")}\n'
            '    del ex\n'
            '    npix = 12 * 4 ** 7\n    acc = np.zeros(npix, np.int64)\n')
    t = rep(t, "               owner_go='Yes, go ahead (owner decision 2026-12-02c, bulk transport)',\n"
               '               tool="closure_2026_12_02/DR4BLK1_bulk_transport/w1_extract.py",\n'
               '               query_text_file="dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G3_queries.adql",\n',
            "               owner_go='GO DR4CS1 FETCH 2026-12-03 (OWNER_APPROVAL_DR4.md; decision 2026-12-03)',\n"
            '               tool="closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_build/w1s_extract.py (patched copy of W1)",\n'
            '               query_text_file="closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_build/CS1_queries.adql",\n')
    t = rep(t, '    counter = R.ByteCounter(start=bytes_so_far(), cap=CAP)\n',
            '    import json as _j\n'
            '    other_products = sum(_j.loads(LEDGER.read_text()).values()) if LEDGER.exists() else 0\n'
            '    cap = min(CAP, TOTAL_CAP - other_products)\n'
            '    print(f"W1-shell cap: min(250 GB, 300 GB - {other_products:,d} bytes of other products) = {cap:,d} bytes", flush=True)\n'
            '    counter = R.ByteCounter(start=bytes_so_far(), cap=cap)\n')
    t = rep(t, 'Twin T2 (W1_MUTATE=2): `>=` in place of `>` in the parallax clause.\n',
            'Twin T2 (W1_MUTATE=2): `>=` in place of `>` in the parallax clause (1.75 in this copy).\n')
    return t


def tests_patches(t):
    t = rep(t, '"""DR4BLK1 W1 offline tests', '"""DR4CS1 W1-shell offline tests: PATCHED COPY of closure_2026_12_02/DR4BLK1_bulk_transport/w1_tests.py\n'
               '(threshold 1.75 mas, the four extra columns; diff: w1s_tests.diff). Original docstring follows.\n\nDR4BLK1 W1 offline tests')
    t = rep(t, 'sys.path.insert(0, str(HERE))\nimport w1_reader as R  # noqa: E402\nimport w1_extract as X  # noqa: E402\n',
            'sys.path.insert(0, str(HERE))\nsys.path.insert(0, str(HERE.parents[2] / "closure_2026_12_02" / "DR4BLK1_bulk_transport"))\n'
            'import w1_reader as R  # noqa: E402\nimport w1s_extract as X  # noqa: E402\n')
    t = rep(t, '"l": pa.float64(), "b": pa.float64(), "healpix_id": pa.string()}\n',
            '"l": pa.float64(), "b": pa.float64(), "healpix_id": pa.string(),\n'
            '         "parallax_pmra_corr": pa.float32(), "parallax_pmdec_corr": pa.float32(), "rv_nb_transits": pa.int32(),\n'
            '         "rv_renormalised_gof": pa.float32()}\n')
    t = rep(t, '"l": rng.uniform(0, 360, n).tolist(), "b": rng.uniform(-90, 90, n).tolist(), "healpix_id": ["x"] * n}\n',
            '"l": rng.uniform(0, 360, n).tolist(), "b": rng.uniform(-90, 90, n).tolist(), "healpix_id": ["x"] * n,\n'
            '        "parallax_pmra_corr": rng.uniform(-1, 1, n).astype(np.float32).tolist(),\n'
            '        "parallax_pmdec_corr": rng.uniform(-1, 1, n).astype(np.float32).tolist(),\n'
            '        "rv_nb_transits": rng.integers(0, 60, n).tolist(), "rv_renormalised_gof": rng.uniform(0, 9, n).astype(np.float32).tolist()}\n')
    t = rep(t, '[("ok", {}), ("plx=3.5", dict(parallax=3.5)), ("plx=nextafter(3.5)", dict(parallax=np.nextafter(3.5, 9))),',
            '[("ok", {}), ("plx=1.75", dict(parallax=1.75)), ("plx=nextafter(1.75)", dict(parallax=np.nextafter(1.75, 9))),')
    t = rep(t, '    w1 = AND(gt(r["parallax"], 3.5),', '    w1 = AND(gt(r["parallax"], 1.75),')
    t = rep(t, '    want_names = {"ok", "plx=nextafter(3.5)", "poe=nextafter(5)",',
            '    want_names = {"ok", "plx=nextafter(1.75)", "plx=2", "poe=nextafter(5)",')
    t = rep(t, '    check("D1: ipd_frac_multi_peak written as int16", z["ipd_frac_multi_peak"].dtype == np.int16)\n',
            '    check("D1: ipd_frac_multi_peak written as int16", z["ipd_frac_multi_peak"].dtype == np.int16)\n'
            '    kept = np.isin(np.array(rows["source_id"]), got)\n'
            '    ex_ok = all(np.array_equal(z["x_" + c][z["xv_" + c]], np.array([v for v, k in zip(rows[c], kept) if k and v is not None], dtype=z["x_" + c].dtype))\n'
            '                and int((~z["xv_" + c]).sum()) == sum(1 for v, k in zip(rows[c], kept) if k and v is None) for c in X.EXTRA_COLS)\n'
            '    check("W1-shell extras: kept values and NULL masks equal the input rows", ex_ok)\n')
    return t


def write_with_diff(src_path, new_text, out_path):
    old = src_path.read_text()
    out_path.write_text(new_text)
    d = difflib.unified_diff(old.splitlines(True), new_text.splitlines(True),
                             fromfile=str(src_path.relative_to(REPO)), tofile=str(out_path.relative_to(REPO)))
    out_path.with_suffix(".diff").write_text("".join(d))
    return hashlib.sha256(old.encode()).hexdigest(), hashlib.sha256(new_text.encode()).hexdigest()


def main():
    s1 = write_with_diff(SRC / "w1_extract.py", extract_patches((SRC / "w1_extract.py").read_text()), HERE / "w1s_extract.py")
    s2 = write_with_diff(SRC / "w1_tests.py", tests_patches((SRC / "w1_tests.py").read_text()), HERE / "w1s_tests.py")
    lines = [x for x in G3.read_text().splitlines() if x.startswith("SELECT ")]
    assert len(lines) == 13
    out = []
    for k, q in enumerate(lines):
        if k < 12:
            q = rep(q, " WHERE parallax > 3.5 AND ", " WHERE parallax > 1.75 AND ")
        else:
            assert "parallax > 1 AND" in q and "GROUP BY hpx7" in q
        out.append(q)
    (HERE / "CS1_queries.adql").write_text("\n".join(out) + "\n")
    print("w1_extract.py", s1[0][:16], "-> w1s_extract.py", s1[1][:16])
    print("w1_tests.py  ", s2[0][:16], "-> w1s_tests.py  ", s2[1][:16])
    print("G3_queries.adql (SELECT lines) -> CS1_queries.adql:", hashlib.sha256((HERE / "CS1_queries.adql").read_bytes()).hexdigest()[:16])


if __name__ == "__main__":
    main()
