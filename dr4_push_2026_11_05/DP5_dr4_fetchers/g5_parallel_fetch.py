#!/usr/bin/env python3
"""DP5 departure D3 (2026-12-02, DR4 release day): run fetch_nss_dr4's per-table fetch for several tables at once, with
retries on transient network errors. Scheduling only: every query is fetch_nss_dr4.inlist_query on the same tables,
columns (select_cols, with D1's untyped tables) and id batches; every file is written by fetch_nss_dr4.write_table (D2);
the report has fetch_nss_dr4's layout (nss_fetch_report.json). A table whose file and report entry already exist from a
completed run is kept, not refetched.

  python3 -B g5_parallel_fetch.py --manifest M --ids IDS.npz --out-dir DIR --jobs 6 --owner-go-recorded "<GO G5 line>"
"""
import sys, os, json, hashlib, time, argparse
sys.dont_write_bytecode = True
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fetch_nss_dr4 as F


def _sync_with_retry(q, tries=8):
    from astroquery.gaia import Gaia
    for i in range(tries):
        try:
            t = Gaia.launch_job(q).get_results()
            return {c.lower(): np.asarray(t[c]) for c in t.colnames}
        except Exception as exc:
            if i == tries - 1:
                raise
            time.sleep(min(10 * 2 ** i, 300))


def one_table(t, two, extra, untyped, ids, out_dir, prefix):
    cols = F.select_cols(t in two, extra.get(t, ()), t not in untyped)
    rows, cnt = F.fetch_inlist(prefix + t, cols, t in two, ids, _sync_with_retry)
    p = Path(out_dir) / f"{t}_ids.fits"
    F.write_table(rows, p)
    return t, dict(file=str(p), rows=int(len(rows["source_id"])), sha256=hashlib.sha256(p.read_bytes()).hexdigest(), **cnt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True); ap.add_argument("--ids", required=True); ap.add_argument("--out-dir", required=True)
    ap.add_argument("--jobs", type=int, default=6); ap.add_argument("--table-prefix", default="gaiadr4.")
    ap.add_argument("--owner-go-recorded", required=True)
    a = ap.parse_args()
    man = json.loads(Path(a.manifest).read_text()); c12 = man["cut12_nss"]
    tabs, two, extra = F.tables_to_fetch(c12); untyped = F.untyped_tables(c12)
    ids = np.unique(F.U.load_ids(a.ids))
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    rp = out / "nss_fetch_report.json"
    report = json.loads(rp.read_text())["tables"] if rp.exists() else {}
    todo = [t for t in tabs if not (t in report and Path(report[t]["file"]).exists())]
    print(f"{len(tabs)} tables; {len(tabs) - len(todo)} kept from a completed run; {len(todo)} to fetch with {a.jobs} jobs; {len(ids):,d} ids", flush=True)
    with ProcessPoolExecutor(a.jobs) as ex:
        futs = {ex.submit(one_table, t, two, extra, untyped, ids, out, a.table_prefix): t for t in todo}
        for f in as_completed(futs):
            t, r = f.result()
            report[t] = r
            print(f"{t}: {r['rows']:,d} rows, {r['queries']} queries, {r['truncated']} truncated and split", flush=True)
            rp.write_text(json.dumps(dict(transport="inlist (parallel, D3)", owner_go=a.owner_go_recorded, n_ids=int(len(ids)),
                                          tables=report, id_files={k: v["file"] for k, v in report.items()}), indent=1) + "\n")
    missing = [t for t in tabs if t not in report]
    print("missing:", missing if missing else "none"); print(f"id_files for manifest cut12_nss.id_files: {rp}")
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
