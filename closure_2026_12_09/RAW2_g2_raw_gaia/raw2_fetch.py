#!/usr/bin/env python3
"""R1 + R2 fetch (FROZEN_CRITERIA 1, DEPARTURES D3): parallax-pm correlations (gaia_source) and ESA's non_single_star
flag (all_source_flags) for every star of an exact candidate edge (work/edge_ids.npy), from ESA's Gaia TAP
(anonymous, sync, one connection, <= 1000 ids per query), saved under raw/esa_tap_cov/ with each query and its UTC.
Then the transport check against R0 (parallax, pmra, pmdec to 1e-9 relative).

python3 -I -B raw2_fetch.py <path to stage_A_nss0.npz> nss|cov
"""
import csv
import io
import json
import os
import sys
import time
import urllib.parse
import urllib.request

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
URL = "https://gea.esac.esa.int/tap-server/tap/sync"
JOBS = {"cov": ("esa_tap_cov_pairs", "gaiadr4.gaia_source",
                "source_id, parallax, pmra, pmdec, parallax_pmra_corr, parallax_pmdec_corr"),
        "nss": ("esa_tap_nss", "gaiadr4.all_source_flags", "source_id, non_single_star")}


def fetch(ids, k, job):
    sub, TABLE, COLS = JOBS[job]
    OUT = os.path.join(HERE, "raw", sub)
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"chunk_{k:04d}.csv")
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    q = f"SELECT {COLS} FROM {TABLE} WHERE source_id IN ({', '.join(str(int(x)) for x in ids)})"
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode()
    for attempt in range(5):
        try:
            req = urllib.request.Request(URL, data=data, headers={"User-Agent": "python-tap-client"})
            with urllib.request.urlopen(req, timeout=300) as r:
                body = r.read()
            if not body.startswith(b"source_id"):
                raise RuntimeError("not a csv: " + body[:200].decode("latin-1"))
            open(path + ".tmp", "wb").write(body)
            os.replace(path + ".tmp", path)
            json.dump({"query": q, "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "url": URL,
                       "bytes": len(body)}, open(path + ".json", "w"))
            return path
        except Exception as e:  # noqa: BLE001
            print(f"chunk {k} attempt {attempt}: {type(e).__name__}", flush=True)
            time.sleep(10 * (attempt + 1))
    raise SystemExit(f"chunk {k} failed")


def read_job(job, nchunks):
    sub = JOBS[job][0]
    rows = []
    for k in range(nchunks):
        with open(os.path.join(HERE, "raw", sub, f"chunk_{k:04d}.csv")) as f:
            rows += list(csv.DictReader(f))
    return rows


def main():
    phase = sys.argv[2]          # "nss": edge stars (work/edge_ids.npy); "cov": pair stars (work/r1_ids.npy)
    ids = np.load(os.path.join(HERE, "work", "edge_ids.npy" if phase == "nss" else "r1_ids.npy"))
    chunks = np.array_split(ids, int(np.ceil(len(ids) / 1000)))
    total = 0
    for k, ch in enumerate(chunks):
        p = fetch(ch, k, phase)
        total += os.path.getsize(p)
        if total > 5e9:
            raise SystemExit("budget stop")
        if k % 10 == 0:
            print(f"{phase}: {k+1}/{len(chunks)} chunks, {total/1e6:.1f} MB", flush=True)
    if phase == "nss":
        rn = read_job("nss", len(chunks))
        np.savez(os.path.join(HERE, "work", "nss_flags.npz"), source_id=np.array([int(r["source_id"]) for r in rn]),
                 non_single_star=np.array([int(r["non_single_star"]) if r["non_single_star"] not in ("", "null")
                                           else 0 for r in rn]))
        rep = {"edge_ids": int(len(ids)), "nss_rows": len(rn), "bytes": int(total),
               "nss_flagged": int(sum(1 for r in rn if r["non_single_star"] not in ("", "null", "0")))}
        json.dump(rep, open(os.path.join(HERE, "raw2_fetch_nss.json"), "w"), indent=1)
        print(rep, flush=True)
        return
    rows = read_job("cov", len(chunks))
    sid = np.array([int(r["source_id"]) for r in rows])
    num = lambda c: np.array([float(r[c]) if r[c] not in ("", "null") else np.nan for r in rows])
    Z = np.load(sys.argv[1])
    order = np.argsort(Z["source_id"])
    pos = order[np.searchsorted(Z["source_id"], sid, sorter=order)]
    assert np.all(Z["source_id"][pos] == sid)
    worst = 0.0
    for c in ("parallax", "pmra", "pmdec"):
        a, b = num(c), Z[c][pos]
        worst = max(worst, float(np.nanmax(np.abs(a - b) / np.maximum(np.abs(b), 1e-12))))
    rep = {"ids_requested": int(len(ids)), "rows_returned": int(len(rows)), "bytes": int(total),
           "transport_worst_rel": worst, "TRANSPORT": "IDENTICAL" if worst <= 1e-9 else "MISMATCH"}
    np.savez(os.path.join(HERE, "work", "r1_corr.npz"), source_id=sid, parallax_pmra_corr=num("parallax_pmra_corr"),
             parallax_pmdec_corr=num("parallax_pmdec_corr"))
    json.dump(rep, open(os.path.join(HERE, "raw2_fetch.json"), "w"), indent=1)
    print(rep, flush=True)
    if rep["TRANSPORT"] != "IDENTICAL":
        raise SystemExit("transport mismatch: lane stops before any fit")


if __name__ == "__main__":
    main()
