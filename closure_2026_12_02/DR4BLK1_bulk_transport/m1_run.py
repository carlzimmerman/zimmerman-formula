#!/usr/bin/env python3
"""DR4BLK1 M1 run: SPM1's three row sets read from ESA's bulk files, then SPM1's own unmodified code.

  python3 -B m1_run.py --catalog OU.fits --out-dir OUTDIR [--estimate-only]

Needs OUTDIR/m1_map_*.json (m1_map.py). Steps:
 1. the catalogue's distinct DR3 ids, read exactly as SPM1 reads them;
 2. Dr3Neighbourhood: every row whose dr3_source_id is one of them (row groups chosen by the footers' dr3_source_id
    min / max; a row group without statistics is always read), columns dr3_source_id, source_id, angular_distance,
    magnitude_difference;
 3. GaiaSource: every row whose source_id is a candidate of step 2 (all candidates: a superset of the chosen ones SPM1
    asks for), columns source_id, the five, ra, dec, phot_g_mean_mag;
 4. AllSourceAstrometry: every row whose source_id is a candidate that step 3 leaves without a finite five, columns
    source_id, the five, ra, dec;
 5. a stand-in `astroquery.gaia` answers SPM1's own ADQL from these rows (every row whose key is in the query's IN list,
    the archive's semantics); sockets are disabled; spm1_fetch_pm.py (imported by path, never edited) runs its main()
    with --release dr4 and writes sb1_pm_dr4.csv, sb1_pm_dr4_single.csv, spm1_dr4_report.out / .json into OUTDIR;
 6. OUTDIR/m1_transport_manifest.json.
Transport only. No velocity, curve or score. kappa = 1/2 FITTED; footings never pooled; not theory closed.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json, os, time, importlib.util, contextlib, io
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import m1_reader as R
import m1_query as Q
from m1_map import READ, PM5

SPM1 = REPO / "closure_2026_12_01" / "SPM1_sb1_dr4_pm_fetch" / "spm1_fetch_pm.py"
SPM1_BLOB_SHA256 = "eb15b4f6f9bba6c960de6fdf120a364ac3d33b27df82e6bbe2bea7a49117ee2b"   # committed blob 7639937c
CAP = float(os.environ.get("M1_CAP_BYTES", "70e9"))   # this run's share of the 70 GB lane cap
WORKERS = {"Cross_match/Dr3Neighbourhood": 8, "GaiaSource": 6, "All-source/AllSourceAstrometry": 6}


def utc(): return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def col_bytes(F, product, rec, rgs, cols):
    md, _, _ = F.get(product, rec["file"], rec["size"])
    names = [md.schema.column(i).path for i in range(md.num_columns)]
    return sum(md.row_group(g).column(names.index(c)).total_compressed_size for g in rgs for c in cols)


def plan(mp, key, ids_sorted):
    """For each file: the row groups whose [min, max] of `key` holds a wanted id (no statistics -> always).
    Also, per wanted id, how many files' ranges hold it (B2)."""
    out, nfile = [], np.zeros(len(ids_sorted), np.int32)
    for rec in mp["files"]:
        st = rec["rg_" + key]
        rgs = R.select_row_groups([tuple(x) for x in st], ids_sorted)
        los = [lo for _, lo, _ in st if lo is not None]; his = [hi for _, _, hi in st if hi is not None]
        if len(los) == len(st) and los:
            a, b = np.searchsorted(ids_sorted, min(los), "left"), np.searchsorted(ids_sorted, max(his), "right")
            nfile[a:b] += 1
        else:
            nfile += 1
        if rgs: out.append((rec, rgs))
    return out, nfile


def fetch_product(net, F, out, product, mp, key, ids_sorted, cols, P, manifest):
    todo, nfile = plan(mp, key, ids_sorted)
    hist = {int(k): int(v) for k, v in zip(*np.unique(nfile, return_counts=True))}
    est = sum(col_bytes(F, product, rec, rgs, cols) for rec, rgs in todo)
    P(f"{product}: {len(ids_sorted):,} wanted ids; files whose {key} range holds them: {len(todo)} of {len(mp['files'])}; "
      f"row groups {sum(len(r) for _, r in todo)}; ids by number of files whose range holds them {hist}; "
      f"column bytes to read {est / 1e9:.2f} GB")
    rows_dir = out / "cache" / "rows" / product.replace("/", "__"); rows_dir.mkdir(parents=True, exist_ok=True)
    jobs = []
    for rec, rgs in todo:
        st = [tuple(x) for x in rec["rg_" + key]]
        lo = min(x[1] for x in st) if all(x[1] is not None for x in st) else None
        hi = max(x[2] for x in st) if lo is not None else None
        sub = ids_sorted if lo is None else ids_sorted[np.searchsorted(ids_sorted, lo, "left"):np.searchsorted(ids_sorted, hi, "right")]
        jobs.append((str(out), product, rec, rgs, cols, key, sub))
    # worker processes, each single-threaded (one connection each, at most 8), recycled every few files so that the
    # allocator's retained buffers are returned to the system: every process stays far under 1.5 GB
    import multiprocessing as mp_
    parts, infos, done, base = [], [], 0, net.bytes
    t0 = time.time()
    with mp_.get_context("spawn").Pool(WORKERS[product], maxtasksperchild=6) as pool:
        for cp, info, nbytes in pool.imap_unordered(_work, jobs, chunksize=1):
            net.bytes += nbytes; net.ngets += info.get("gets", 0)
            if net.bytes > CAP:
                pool.terminate(); raise RuntimeError(f"TRANSFER CAP reached: {net.bytes} bytes > {CAP}")
            t = pq.read_table(cp)
            if t.num_rows: parts.append(t.drop_columns(["__rg", "__row"]))
            infos.append(info); done += 1
            if done % 100 == 0 or done == len(todo):
                P(f"  {done}/{len(todo)} files; run bytes {net.bytes / 1e9:.2f} GB; {time.time() - t0:.0f} s; "
                  f"main RSS now {_rss_now():.0f} MB")
    tab = pa.concat_tables(parts) if parts else None
    found = pc.count_distinct(tab[key]).as_py() if tab is not None and tab.num_rows else 0
    P(f"  rows kept {tab.num_rows if tab is not None else 0:,}; distinct {key} found {found:,} of {len(ids_sorted):,}; "
      f"bytes of this product's data reads {sum(i['bytes'] for i in infos) / 1e9:.3f} GB (cached reads count their first fetch)")
    manifest["products"][product]["data_files"] = infos
    manifest["products"][product]["ids_by_files_holding_range"] = hist
    manifest["products"][product]["ids_in_no_file_range"] = int(hist.get(0, 0))
    return tab


def F_bytes(F, product, rec):
    return F.path(product, rec["file"]).read_bytes()


def _rss_now():
    import subprocess
    return int(subprocess.run(["ps", "-o", "rss=", "-p", str(os.getpid())], capture_output=True, text=True).stdout.strip()) / 1024


def _work(job):
    """One data file, in a worker process: the reader's two-stage read; the kept rows cached as Parquet."""
    outs, product, rec, rgs, cols, key, sub = job
    out = Path(outs)
    rows_dir = out / "cache" / "rows" / product.replace("/", "__")
    tag = hashlib.sha256(sub.tobytes() + ",".join(cols).encode() + str(rgs).encode()).hexdigest()[:16]
    cp = rows_dir / (rec["file"].replace("/", "__") + f".{tag}.parquet")
    cm = cp.with_suffix(".json")
    if cp.exists() and cm.exists():
        return str(cp), json.load(open(cm)), 0
    net = R.Net(log=lambda s: print(s, flush=True)); F = R.Footers(net, out / "cache")
    md, fsha, _ = F.get(product, rec["file"], rec["size"])
    url, fb = R.ROOT + product + "/" + rec["file"], F_bytes(F, product, rec)
    mode = "two-stage, whole column chunks"
    if product == "Cross_match/Dr3Neighbourhood":
        t, ranges, hit = R.read_two_stage(net, url, rec["size"], md, fb, rgs, cols, key, sub)
    else:
        # stage 1: the identifier column of the chosen row groups; stage 2: only the data pages (offset index) holding
        # the found rows, for the other columns; any page the decoder does not handle -> the whole chunk (recorded)
        import m1_pages as PG
        k, ranges = R.read_selected(net, url, rec["size"], md, fb, rgs, [key], key, sub)
        hit, parts, pb = [], [], 0
        mode = "two-stage, stage 2 by data pages (offset index)"
        if k is not None and k.num_rows:
            rg_arr = np.asarray(k["__rg"].to_numpy()); row_arr = np.asarray(k["__row"].to_numpy())
            rest = [c for c in cols if c != key]
            for g in sorted(set(rg_arr.tolist())):
                sel = rg_arr == g; kk = k.filter(pa.array(sel)); order = np.argsort(row_arr[sel], kind="stable")
                kk = kk.take(pa.array(order)); rows = row_arr[sel][order]
                try:
                    vals, nb = PG.read_rows_by_pages(net, url, rec["size"], md, fb, g, rest, rows); pb += nb
                except ValueError as e:
                    mode = f"two-stage; whole chunk for row group {g} ({str(e)[:80]})"
                    rf = R.RangeFile(net, url, rec["size"], fb)
                    tt = pq.ParquetFile(rf, metadata=md, pre_buffer=False, buffer_size=0).read_row_group(g, columns=rest).take(pa.array(rows))
                    vals = {c: tt[c].combine_chunks() for c in rest}; ranges = ranges + rf.ranges
                parts.append(pa.table({**{c: (kk[c] if c == key else vals[c]) for c in cols}, "__rg": kk["__rg"], "__row": kk["__row"]}))
                hit.append(g)
            t = pa.concat_tables(parts)
        else:
            t = k
        ranges = ranges + [[0, pb]]
    if t is None or t.num_rows == 0:
        sch = md.schema.to_arrow_schema()
        t = pa.table({**{c: pa.array([], sch.field(c).type) for c in cols},
                      "__rg": pa.array([], pa.int32()), "__row": pa.array([], pa.int64())})
    info = dict(file=rec["file"], listed_size=rec["size"], footer_sha256=fsha, read="byte ranges", mode=mode,
                row_groups_key_column_read=rgs, key_column=key, row_groups_all_columns_read=hit, columns_read=cols,
                ranges=len(ranges), bytes=int(sum(b - a for a, b in ranges)), gets=net.ngets, rows_kept=t.num_rows)
    tmp = cp.with_suffix(".part"); pq.write_table(t, tmp); os.replace(tmp, cp)
    json.dump(info, open(cm, "w"))
    return str(cp), info, net.bytes


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog", required=True); ap.add_argument("--out-dir", required=True)
    ap.add_argument("--estimate-only", action="store_true")
    a = ap.parse_args(argv)
    out = Path(a.out_dir)
    L = []
    def P(s=""): print(s, flush=True); L.append(str(s))
    start = utc(); t0 = time.time()
    P(f"DR4BLK1 M1 run, start {start}. Transport: ESA bulk-download repository (departure, owner 2026-12-02). "
      "kappa = 1/2 FITTED; not theory closed.")
    h_spm1 = R.sha256(SPM1.read_bytes())
    P(f"spm1_fetch_pm.py sha256 {h_spm1} ({'= committed blob' if h_spm1 == SPM1_BLOB_SHA256 else 'DIFFERS from the committed blob: STOP'})")
    if h_spm1 != SPM1_BLOB_SHA256: return 9
    csha = hashlib.sha256(open(a.catalog, "rb").read()).hexdigest()
    P(f"catalogue sha256 {csha[:16]}"); assert csha.startswith("02c932028149e5d4")
    from astropy.io import fits
    d = fits.open(a.catalog, memmap=True)[1].data
    ids_all = np.asarray(d["GAIAEDR3_SOURCE_ID_x"]).astype(np.int64)            # exactly as SPM1 reads them
    ids = np.array(sorted(set(int(s) for s in ids_all)), dtype=np.int64)
    P(f"catalogue rows {len(ids_all):,}; distinct DR3 ids {len(ids):,}")

    maps = {p: json.load(open(out / f"m1_map_{p.replace('/', '__')}.json")) for p in R.PRODUCTS}
    net = R.Net(cap_bytes=CAP, log=P); F = R.Footers(net, out / "cache")
    manifest = dict(lane="DR4BLK1 M1", start_utc=start, source=R.ROOT, client=R.UA, max_connections=R.MAX_CONN,
                    cap_bytes=CAP, spm1_sha256=h_spm1, catalogue_sha256=csha, products={})
    for p, mp in maps.items():
        manifest["products"][p] = dict(table=mp["table"], listing_sha256=mp["listing_sha256"], files_in_listing=len(mp["files"]),
                                       footers_read_by_m1_map=len(mp["files"]),
                                       footer_bytes_total=sum(r["footer_bytes"] for r in mp["files"]))
    xp, gp, ap_ = "Cross_match/Dr3Neighbourhood", "GaiaSource", "All-source/AllSourceAstrometry"
    if a.estimate_only:
        for p, key, want in ((xp, "dr3_source_id", ids),):
            todo, nfile = plan(maps[p], key, want)
            P(f"{p}: files {len(todo)}, bytes {sum(col_bytes(F, p, r, g, READ[p]) for r, g in todo) / 1e9:.2f} GB")
        # GaiaSource estimate with the DR3 ids as a stand-in for the DR4 candidates (same sky)
        todo, _ = plan(maps[gp], "source_id", ids)
        P(f"{gp} (estimate on DR3 ids): files {len(todo)}, bytes {sum(col_bytes(F, gp, r, g, READ[gp]) for r, g in todo) / 1e9:.2f} GB")
        return 0

    xt = fetch_product(net, F, out, xp, maps[xp], "dr3_source_id", ids, READ[xp], P, manifest)
    cand = np.array(sorted(set(xt["source_id"].to_pylist())), dtype=np.int64)
    P(f"candidates (DR4 source_id of every cross-match row): {len(cand):,}")
    gt = fetch_product(net, F, out, gp, maps[gp], "source_id", cand, READ[gp], P, manifest)
    ok = np.ones(gt.num_rows, bool)
    for c in PM5:
        v = gt[c].to_numpy(zero_copy_only=False)
        ok &= np.isfinite(np.asarray([np.nan if x is None else x for x in v], dtype=float)) if gt[c].null_count else np.isfinite(v)
    good = set(np.asarray(gt["source_id"].to_numpy())[ok].tolist())
    miss = np.array(sorted(set(cand.tolist()) - good), dtype=np.int64)
    P(f"candidates without a finite five in gaia_source (absent or a NULL / non-finite value): {len(miss):,}")
    at = fetch_product(net, F, out, ap_, maps[ap_], "source_id", miss, READ[ap_], P, manifest) if len(miss) else \
        pa.table({c: pa.array([], t) for c, t in zip(READ[ap_], [pa.int64()] + [pa.float64()] * 2 + [pa.float32()] * 3 + [pa.float64()] * 2)})
    for name, t, key in (("dr3_neighbourhood", xt, "dr3_source_id"), ("gaia_source", gt, "source_id"), ("all_source_astrometry", at, "source_id")):
        P(f"bulk rows {name}: {t.num_rows:,}; types {[(f.name, str(f.type)) for f in t.schema]}; "
          f"NULLs {dict((c, t[c].null_count) for c in t.column_names if t[c].null_count)}")
    for name, t in (("gaia_source", gt), ("all_source_astrometry", at)):
        dup = t.num_rows - (pc.count_distinct(t["source_id"]).as_py() if t.num_rows else 0)
        P(f"duplicate source_id rows in bulk {name}: {dup}")
    for name, t in (("m1_bulk_dr3_neighbourhood", xt), ("m1_bulk_gaia_source", gt), ("m1_bulk_all_source_astrometry", at)):
        pq.write_table(t, out / f"{name}.parquet")
    P(f"bulk phase done: {net.bytes:,} bytes transferred this run ({net.ngets} GETs); {time.time() - t0:.0f} s; peak RSS {R.rss_mb():.0f} MB")

    # ---- SPM1, unmodified, on the bulk rows; no socket may open from here on
    import socket
    def _no_net(*x, **k): raise RuntimeError("network disabled while SPM1 runs on bulk rows")
    class _S(socket.socket):
        def connect(self, *x, **k): _no_net()
        def connect_ex(self, *x, **k): _no_net()
    socket.socket = _S; socket.create_connection = _no_net
    arch = Q.BulkArchive({"gaiadr4.dr3_neighbourhood": (xt, "dr3_source_id"), "gaiadr4.gaia_source": (gt, "source_id"),
                          "gaiadr4.all_source_astrometry": (at, "source_id")})
    Q.install(arch)
    spec = importlib.util.spec_from_file_location("spm1_fetch_pm_m1", SPM1)
    spm1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(spm1)
    buf = io.StringIO()
    rc = spm1.main(["--catalog", a.catalog, "--release", "dr4", "--out-dir", str(out), "--owner-go-recorded",
                    "GO SPM1 2026-12-01 and GO BULK 2026-12-02: transport ESA bulk-download repository (DR4BLK1 M1)"])
    P(f"SPM1 exit {rc}; stand-in archive answered {arch.nq} queries "
      f"(by table: {dict((t, sum(1 for x in arch.log if x[0] == t)) for t in sorted(set(x[0] for x in arch.log)))})")
    h_after = R.sha256(SPM1.read_bytes())
    P(f"spm1_fetch_pm.py sha256 after the run {h_after} ({'unchanged' if h_after == h_spm1 else 'CHANGED'})")
    manifest.update(end_utc=utc(), wall_s=round(time.time() - t0), bytes_transferred_this_run=net.bytes, gets_this_run=net.ngets,
                    spm1_exit=rc, spm1_sha256_after=h_after, stand_in_queries=arch.nq,
                    bulk_rows={"dr3_neighbourhood": xt.num_rows, "gaia_source": gt.num_rows, "all_source_astrometry": at.num_rows},
                    candidates=len(cand), allsource_asked=len(miss),
                    outputs={f: hashlib.sha256((out / f).read_bytes()).hexdigest() for f in
                             ("sb1_pm_dr4.csv", "sb1_pm_dr4_single.csv", "spm1_dr4_report.out", "spm1_dr4_report.json")})
    json.dump(manifest, open(out / "m1_run_part.json", "w"), indent=1)
    open(out / "m1_run.out", "w").write("\n".join(L) + "\n")
    return rc


if __name__ == "__main__":
    sys.exit(main())
