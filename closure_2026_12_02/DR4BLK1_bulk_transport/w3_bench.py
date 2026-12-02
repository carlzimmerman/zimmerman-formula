#!/usr/bin/env python3
"""DR4BLK1 W3: throughput benchmark for tuning (owner 2026-12-02: "results ... as hard and fast as possible"; memory limit
lifted). Not a check of the criteria and not a result: it times REAL byte-range GETs of the spans the reader would read for
the 49,000-pair stand-in plan (DR3 stage-F positions; footers and page indexes from the cache), at several coalescing gaps,
with 8 concurrent connections (threads, and separately 8 processes), and the CPU cost of decoding pages. Bytes are
discarded. Network: anonymous range GETs under https://cdn.gea.esac.esa.int/Gaia/gdr4/All-source/ only.
Run: python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_bench.py --scratch <folder with standin_49000.csv>   (appends to w3_pilot.out)"""
import sys
sys.dont_write_bytecode = True
import argparse, json, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w3_cones as WC
WC.guard_network()
import w3_reader as RD

DR3 = WC.REPO / "real_research" / "data" / "widebinaries" / "dr3_extract"
LOG = []


def P(s=""):
    print(s, flush=True); LOG.append(str(s))


def spans_for(gap, foot, pis, ranges, cols_by):
    out = []
    for (prod, rel, g), pi in pis:
        f = foot[prod][rel]; nrows = f.rgs[g]["num_rows"]
        sp = RD.selected_pages(pi, ranges)
        if not sp:
            continue
        spans = [RD.page_row_spans(pi["oi"]["source_id"], nrows)[j] for j in sp]
        for c in cols_by[prod]:
            oi = pi["oi"][c]
            need = RD.pages_for_rows(oi, nrows, spans) if c != "source_id" else sp
            for s, e, js in RD.coalesce(oi, need, gap):
                out.append((rel, s, e))
    return out


def _proc_get(args):
    rel, s, e = args
    import w3_cones as WC_
    WC_.guard_network()
    import w3_reader as RD_
    global _TR
    try:
        _TR
    except NameError:
        _TR = RD_.HttpTransport(RD_.Ledger(), 1)
    return len(_TR.get(rel, s, e))


def timed(tr, sample, conn, procs=False):
    from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
    t0 = time.time()
    if procs:
        with ProcessPoolExecutor(conn) as ex:
            nb = sum(ex.map(_proc_get, sample, chunksize=1))
    else:
        with ThreadPoolExecutor(conn) as ex:
            nb = sum(ex.map(lambda x: len(tr.get(*x)), sample))
    dt = time.time() - t0
    return nb, dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scratch", required=True)
    ap.add_argument("--budget-mb", type=float, default=1200)
    a = ap.parse_args()
    F, Q1, W1 = WC.load_fetcher()
    spec = F.load_spec(WC.SPEC_NAME)[0]
    Pl = F.plan_pairs(DR3 / "stage_A.npz", Path(a.scratch) / "standin_49000.csv", spec)
    ranges = RD.Ranges(Pl["rng"])
    ast_cols, phot_cols = WC.bulk_columns(spec)
    cols_by = {"astrometry": ["source_id"] + list(ast_cols.values()), "photometry": ["source_id"] + list(phot_cols.values())}
    led = RD.Ledger(cap_bytes=a.budget_mb * 1e6 * 1.2); tr = RD.HttpTransport(led, 8)
    fc = str(WC.DEFAULT_FOOTER_CACHE)
    foot, pis = {}, []
    for prod in ("astrometry", "photometry"):
        files, _, _ = RD.load_listing(tr, prod, fc)
        foot[prod], _ = RD.fetch_all_footers(tr, files, fc, workers=8, log=lambda s: None, keep=set(cols_by[prod]))
        pm = RD.partition_map(foot[prod])
        touched, _ = WC.plan_files(foot[prod], pm, ranges)
        for rel in touched:
            for g in RD.select_row_groups(foot[prod][rel], ranges):
                pis.append(((prod, rel, g), RD.fetch_page_index(tr, foot[prod][rel], g, cols_by[prod], fc)[0]))
    P(f"\n== W3 throughput benchmark (tuning, not a check, not a result), {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}: 49,000-pair stand-in plan, 8 connections")
    rng = np.random.default_rng(5)
    res = {}
    classes = [("gap 0", 0), ("gap 256 KB", 256 << 10), ("gap 1 MB", 1 << 20), ("gap 4 MB", 4 << 20), ("gap 16 MB", 16 << 20)]
    per = a.budget_mb * 1e6 / (len(classes) + 1)
    for name, gap in classes:
        sp = spans_for(gap, foot, pis, ranges, cols_by)
        tot = sum(e - s for _, s, e in sp)
        sizes = np.array([e - s for _, s, e in sp]); mean = sizes.mean()
        k = int(min(len(sp), max(64, per / mean)))
        idx = rng.choice(len(sp), k, replace=False)
        sample = [sp[i] for i in idx]
        nb, dt = timed(tr, sample, 8)
        mbps, gps = nb / dt / 1e6, k / dt
        est_h = max(tot / 1e6 / mbps, len(sp) / gps) / 3600
        res[name] = dict(gap=gap, total_gb=tot / 1e9, gets=len(sp), mean_kb=mean / 1e3, sample_gets=k, sample_mb=nb / 1e6, seconds=dt, mb_s=mbps, get_s=gps, est_hours=tot / 1e6 / mbps / 3600)
        P(f"  {name:11s}: full plan {tot / 1e9:5.1f} GB in {len(sp):7,d} GETs (mean {mean / 1e3:7.0f} KB); timed {k} GETs, {nb / 1e6:6.0f} MB in {dt:5.1f} s: {mbps:5.1f} MB/s, {gps:5.1f} GET/s "
          f"-> about {tot / 1e6 / mbps / 3600:.2f} h for the data pages at this rate")
    # 8 processes instead of 8 threads, at the 1 MB gap
    sp = spans_for(1 << 20, foot, pis, ranges, cols_by)
    idx = rng.choice(len(sp), min(len(sp), int(per / np.mean([e - s for _, s, e in sp]))), replace=False)
    nb, dt = timed(None, [sp[i] for i in idx], 8, procs=True)
    P(f"  8 processes (gap 1 MB): {len(idx)} GETs, {nb / 1e6:.0f} MB in {dt:.1f} s: {nb / dt / 1e6:.1f} MB/s, {len(idx) / dt:.1f} GET/s")
    # CPU cost of decoding: decode the pages of a sample of row groups in one thread
    t0 = time.time(); nbd = 0; nrow = 0
    for (prod, rel, g), pi in pis[:40]:
        f = foot[prod][rel]
        r = RD.Ranges([(0, 1 << 62)])
        sp_ = RD.selected_pages(pi, ranges)[:3]
        for c in cols_by[prod]:
            oi = pi["oi"][c]
            for s, e, js in RD.coalesce(oi, sp_, 0):
                b = tr.get(rel, s, e); nbd += len(b)
                for j, raw in RD.page_list(b, s, oi, js).items():
                    v, ok = RD.decode_page(raw, f.rgs[g]["cols"][c], 1 if f.schema[c]["rep"] == 1 else 0); nrow += len(v)
    dt = time.time() - t0
    P(f"  decode check (fetch + decode, 1 thread): {nbd / 1e6:.0f} MB, {nrow:,d} values in {dt:.1f} s")
    t0 = time.time(); nbd2 = 0
    pages = []
    for (prod, rel, g), pi in pis[40:60]:
        f = foot[prod][rel]; sp_ = RD.selected_pages(pi, ranges)[:3]
        for c in cols_by[prod]:
            oi = pi["oi"][c]
            for s, e, js in RD.coalesce(oi, sp_, 0):
                b = tr.get(rel, s, e)
                pages += [(raw, f.rgs[g]["cols"][c], 1 if f.schema[c]["rep"] == 1 else 0) for raw in RD.page_list(b, s, oi, js).values()]
    t1 = time.time()
    for raw, cm, md in pages:
        RD.decode_page(raw, cm, md); nbd2 += len(raw)
    dd = time.time() - t1
    P(f"  decode only (1 thread): {nbd2 / 1e6:.0f} MB of compressed pages in {dd:.2f} s = {nbd2 / dd / 1e6:.0f} MB/s per core")
    P(f"  transferred by this benchmark: {led.bytes / 1e6:.0f} MB in {led.gets:,d} GETs")
    (Path(a.scratch) / "bench.json").write_text(json.dumps(res))
    with open(HERE / "w3_pilot.out", "a") as fo:
        fo.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
