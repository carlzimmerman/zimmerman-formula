#!/usr/bin/env python3
"""DR4BLK1 W3 checks on the REAL bulk files (ADDENDUM_W3_2026-12-02.md W3.2): C4 column audit and C2 partition map from
the footers of EVERY file of both products; C3 selection audit on a seeded sample of at least 20 files per product (rows
obtained through row-group + page selection equal the rows of a full read of the identifier column; on the first 5 files
of each sample also every value and NULL of every column read, against pyarrow's own decoder on the whole column chunks).
Twin T1: W3_MUTATE=1 (the reader drops the last selected row group) -> C3 must FAIL.
Network: anonymous range GETs under https://cdn.gea.esac.esa.int/Gaia/gdr4/All-source/ only. Transport check only:
no cut, no statistic, no verdict. kappa = 1/2 FITTED; footings never pooled.
Run: python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_audit.py [--n-files 20] [--n-values 5]   (output: w3_audit.out / w3_audit_MUTATE1.out)"""
import sys
sys.dont_write_bytecode = True
import argparse, io, json, os, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w3_cones as WC
WC.guard_network()
import w3_reader as RD
import pyarrow as pa
import pyarrow.parquet as pq

SEED = 20261202
COLS = {"astrometry": ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error"], "photometry": ["source_id", "phot_g_mean_mag"]}
LOG = []


def P(s=""):
    print(s, flush=True); LOG.append(str(s))


def test_ranges(rng, sid_by_rg, spans):
    """seeded source_id ranges for one file: level-12-pixel runs around random rows, one across the row-group boundary,
    one past the file's last identifier, one inside a gap of the identifiers."""
    allsid = np.concatenate(sid_by_rg)
    r = []
    for s in allsid[rng.integers(0, len(allsid), 10)]:
        p = int(s) >> 35; k = int(rng.integers(1, 40))
        r.append((p << 35, (p + k) << 35))
    if len(spans) > 1:
        r.append((spans[0][1] - (int(rng.integers(1, 200)) << 35), spans[1][0] + (int(rng.integers(1, 200)) << 35)))
    r.append((spans[-1][1] - (5 << 35), spans[-1][1] + (50 << 35)))
    d = np.diff(np.sort(allsid)); j = int(np.argmax(d))
    s_sorted = np.sort(allsid)
    if d[j] > 4:
        r.append((int(s_sorted[j]) + 1, int(s_sorted[j + 1])))                  # holds no row
    r.sort()
    m = []
    for lo, hi in r:
        if m and lo <= m[-1][1]:
            m[-1][1] = max(m[-1][1], hi)
        else:
            m.append([lo, hi])
    return RD.Ranges([tuple(x) for x in m])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-files", type=int, default=20)
    ap.add_argument("--n-values", type=int, default=5)
    ap.add_argument("--footer-cache", default=str(WC.DEFAULT_FOOTER_CACHE))
    ap.add_argument("--cap-gb", type=float, default=2.0)
    ap.add_argument("--connections", type=int, default=6)
    ap.add_argument("--skip-footer-checks", action="store_true")
    a = ap.parse_args()
    mut = RD.MUTATE
    out = HERE / (f"w3_audit_MUTATE{mut}.out" if mut else "w3_audit.out")
    led = RD.Ledger(cap_bytes=a.cap_gb * 1e9)
    tr = RD.HttpTransport(led, a.connections)
    t0 = time.time()
    P(f"DR4BLK1 W3 audit on the real bulk files (C4, C2, C3), {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}; seed {SEED}" + (f"   *** W3_MUTATE={mut}: twin T1, the reader drops the last selected row group (C3 must FAIL) ***" if mut else ""))
    P("Transport check only; no cut, no statistic, no verdict. kappa = 1/2 FITTED; footings never pooled.")
    ok_all = {}
    for product in ("astrometry", "photometry"):
        cols = COLS[product]
        files, lsha, md5 = RD.load_listing(tr, product, a.footer_cache)
        P(f"\n== {RD.PRODUCTS[product]} ({RD.TABLES[product]}): {len(files)} files, {sum(s for _, s in files) / 1e9:.1f} GB listed; listing sha256 sizes {lsha['sizes'][:16]}... md5 {lsha['md5'][:16]}...")
        foot, new = RD.fetch_all_footers(tr, files, a.footer_cache, workers=a.connections, log=P, keep=set(cols))
        P(f"   footers: {len(foot)} ({new} fetched now); ledger {led.bytes / 1e6:.1f} MB")
        if not a.skip_footer_checks:
            # C4
            rec, probs = WC.column_audit(foot, product, cols)
            P(f"   C4 column audit, every file: {json.dumps(rec['columns'])}")
            ok_all[f"C4 {product}"] = not probs
            P(f"   [{'PASS' if not probs else 'FAIL'}] C4 {product}: {len(probs)} problem(s)" + (f"; first {probs[:3]}" if probs else ""))
            # C2
            pm = RD.partition_map(foot)
            n_rg = len(pm["rows"]) + len(pm["no_stats"]); n_rows = sum(f.num_rows for f in foot.values())
            nulls = sum(r[4] or 0 for r in pm["rows"])
            # thrift parse vs pyarrow, every footer
            mism = 0
            fdir = Path(a.footer_cache) / "footers" / RD.PRODUCTS[product]
            for rel, f in foot.items():
                raw = (fdir / (Path(rel).name + ".footer")).read_bytes()
                md = pq.read_metadata(pa.BufferReader(b"PAR1" + raw))
                i = [md.schema.column(k).path for k in range(md.num_columns)].index("source_id")
                if md.num_rows != f.num_rows or md.num_row_groups != len(f.rgs):
                    mism += 1; continue
                for g in range(md.num_row_groups):
                    s = md.row_group(g).column(i).statistics
                    if (s.min, s.max, s.null_count, md.row_group(g).num_rows) != (*f.sid_span(g)[:3], f.rgs[g]["num_rows"]):
                        mism += 1
            files_span = {}
            for rel, g, mn, mx, nl, nr in pm["rows"]:
                lo, hi = files_span.get(rel, (mn, mx)); files_span[rel] = (min(lo, mn), max(hi, mx))
            fs = sorted(files_span.values())
            f_overl = sum(1 for i in range(len(fs) - 1) if fs[i + 1][0] <= fs[i][1])
            c2 = not pm["overlaps"] and not pm["no_stats"] and mism == 0 and f_overl == 0 and nulls == 0
            ok_all[f"C2 {product}"] = c2
            P(f"   C2 partition map from the footers: {n_rg} row groups, {n_rows:,d} rows, source_id statistics in {len(pm['rows'])} row groups (missing in {len(pm['no_stats'])}), "
              f"NULL source_id {nulls}; row-group spans overlapping {len(pm['overlaps'])}; file spans overlapping {f_overl}; thrift parse vs pyarrow metadata mismatches {mism}; "
              f"span [{pm['rows'][0][2]}, {pm['rows'][-1][3]}]")
            P(f"   [{'PASS' if c2 else 'FAIL'}] C2 {product}: every identifier lies in the span of at most one row group and one file, or in none (gaps hold no row)")
        # C3
        rng = np.random.default_rng(SEED + (0 if product == "astrometry" else 1))
        names = sorted(foot)
        pick = [names[i] for i in rng.choice(len(names), size=min(a.n_files, len(names)), replace=False)]
        P(f"   C3 sample ({a.n_files} files, seed {SEED + (0 if product == 'astrometry' else 1)}): {', '.join(Path(x).stem for x in pick)}")
        n_ok, n_rows_sel, n_rows_full, n_val_ok, n_val = 0, 0, 0, 0, 0
        for fi, rel in enumerate(pick):
            f, _ = RD.fetch_footer(tr, rel, foot[rel].size, a.footer_cache, keep=set(cols), keep_raw=True)
            full_sid, spans, fulls = [], [], []
            for g in range(len(f.rgs)):
                t, nb = RD.full_read_columns(tr, f, g, ["source_id"] + (cols[1:] if (fi < a.n_values and not mut) else []))
                full_sid.append(t["source_id"].to_numpy(zero_copy_only=False)); fulls.append(t)
                spans.append(f.sid_span(g)[:2])
            R = test_ranges(rng, full_sid, spans)
            got, rec = RD.read_file_rows(tr, f, R, cols[1:], a.footer_cache)
            want = np.concatenate([s[R.contains(s)] for s in full_sid])
            same = np.array_equal(got["source_id"], want) and got["source_id__valid"].all()
            n_ok += same; n_rows_sel += len(got["source_id"]); n_rows_full += len(want)
            line = (f"     {Path(rel).stem}: {len(f.rgs)} rg, {len(R.lo)} ranges; selected {len(got['source_id']):,d} rows from {sum(g_['pages_selected'] for g_ in rec['row_groups'])} of "
                    f"{sum(g_['pages_total'] for g_ in rec['row_groups'])} id pages ({rec['bytes'] / 1e6:.2f} MB); full read {len(want):,d} rows: ids {'EQUAL' if same else 'DIFFER'}")
            if fi < a.n_values and not mut:
                vok = True
                for c in cols[1:]:
                    fv = np.concatenate([t[c].to_numpy(zero_copy_only=False) for t in fulls]); fn = np.concatenate([t[c].is_null().to_numpy(zero_copy_only=False) for t in fulls])
                    fs_ = np.concatenate(full_sid)
                    m = R.contains(fs_)
                    gv, gok = got[c], got[c + "__valid"]
                    eq = len(gv) == m.sum() and np.array_equal(gok, ~fn[m]) and np.array_equal(gv[gok], fv[m][~fn[m]]) and gv.dtype == np.dtype(RD.NPT[f.schema[c]["ptype"]])
                    vok &= bool(eq)
                    n_val += int(m.sum())
                n_val_ok += vok
                line += f"; values and NULLs of {len(cols) - 1} columns {'EQUAL' if vok else 'DIFFER'}"
            P(line)
        c3 = n_ok == len(pick) and (mut or n_val_ok == min(a.n_values, len(pick)))
        ok_all[f"C3 {product}"] = c3
        P(f"   [{'PASS' if c3 else 'FAIL'}] C3 {product}: {n_ok}/{len(pick)} files with identical id rows ({n_rows_sel:,d} selected vs {n_rows_full:,d} by full read)"
          + ("" if mut else f"; values and NULLs identical in {n_val_ok}/{min(a.n_values, len(pick))} files ({n_val:,d} row-values per column)"))
    P(f"\ntransferred {led.bytes / 1e6:.1f} MB in {led.gets:,d} GETs; {time.time() - t0:.0f} s")
    P("SUMMARY " + " ".join(f"{k.replace(' ', ':')}={'PASS' if v else 'FAIL'}" for k, v in ok_all.items()))
    if mut:
        bit = not ok_all.get("C3 astrometry", True) and not ok_all.get("C3 photometry", True)
        P(f"TWIN T1 {'BITES (C3 fails for both products, as it must)' if bit else 'DOES NOT BITE'}")
    out.write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
