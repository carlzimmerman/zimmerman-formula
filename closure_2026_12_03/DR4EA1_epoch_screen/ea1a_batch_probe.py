"""DR4EA1 phase A, step 1: DataLink batch measurement (no velocity column is read).

Requests EPOCH_ASTROMETRY (DATAMODEL_GAIA) for 10, 100 and 1,000 catalogue component ids, one connection, anonymous,
generic client name. Records HTTP status, bytes on the wire, bytes after decoding, wall time, rows and distinct
source_ids per request in probe_log.json beside this script; the payloads go to the lane's gitignored data directory.

The ids are the first N (sorted) source_id1 / source_id2 values of the 250 pc catalogue, read with usecols: no other
column of that file is read.

    python3 -B ea1a_batch_probe.py 10 100 1000 [--method get|post] [--compressed]
"""
import argparse, csv, gzip, hashlib, io, json, sys, time
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DATA = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1" / "probe"
CAT = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "release_2026_12_02" / "wide_binaries_dr4.csv"
URL = "https://gea.esac.esa.int/data-server/data"
UA = "datalink-epoch-client/1.0"


def catalogue_ids():
    """The two id columns only (usecols by name, as ea1_power.py reads the file); no other column is converted."""
    import pandas as pd
    t = pd.read_csv(CAT, usecols=["source_id1", "source_id2"], dtype="int64")
    return sorted(set(t["source_id1"].tolist()) | set(t["source_id2"].tolist()))


def count_rows(text):
    n, src = 0, set()
    hdr = None
    for line in io.StringIO(text):
        if line.startswith("#") or not line.strip():
            continue
        if hdr is None:
            hdr = line.rstrip("\n").split(" ") if " " in line and "," not in line else line.rstrip("\n").split(",")
            continue
        n += 1
        src.add(line.split(",")[0].split(" ")[0])
    return n, len(src), hdr[:6] if hdr else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sizes", type=int, nargs="+")
    ap.add_argument("--method", default="post", choices=("get", "post"))
    ap.add_argument("--compressed", action="store_true")
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--fmt", default="ecsv")
    a = ap.parse_args()
    DATA.mkdir(parents=True, exist_ok=True)
    ids = catalogue_ids()
    log_path = HERE / "probe_log.json"
    log = json.loads(log_path.read_text()) if log_path.exists() else []
    off = a.offset
    for n in a.sizes:
        chunk = ids[off:off + n]
        off += n
        params = {"RETRIEVAL_TYPE": "EPOCH_ASTROMETRY", "ID": ",".join(map(str, chunk)),
                  "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": a.fmt, "RELEASE": "Gaia DR4"}
        hdrs = {"User-Agent": UA, "Accept-Encoding": "gzip" if a.compressed else "identity"}
        t0 = time.time()
        rec = {"n_ids": n, "method": a.method, "compressed_request": a.compressed, "fmt": a.fmt,
               "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
        try:
            if a.method == "get":
                r = requests.get(URL, params=params, headers=hdrs, timeout=3600, stream=True)
            else:
                r = requests.post(URL, data=params, headers=hdrs, timeout=3600, stream=True)
            raw = r.raw.read(decode_content=False)
            rec["status"] = r.status_code
            rec["content_type"] = r.headers.get("Content-Type")
            rec["content_encoding"] = r.headers.get("Content-Encoding")
            rec["content_disposition"] = r.headers.get("Content-Disposition")
        except Exception as e:  # noqa: BLE001
            rec["error"] = repr(e)[:300]
            rec["wall_s"] = round(time.time() - t0, 1)
            log.append(rec); log_path.write_text(json.dumps(log, indent=1))
            print(rec); continue
        rec["wall_s"] = round(time.time() - t0, 1)
        rec["bytes_wire"] = len(raw)
        body = gzip.decompress(raw) if rec["content_encoding"] == "gzip" else raw
        rec["bytes_body"] = len(body)
        rec["sha256_body"] = hashlib.sha256(body).hexdigest()
        out = DATA / f"probe_{n}_{a.method}{'_gz' if a.compressed else ''}_{a.fmt}_{rec['utc'].replace(':', '')}"
        if body[:2] == b"PK":
            out = out.with_suffix(".zip"); out.write_bytes(body)
            rec["payload"] = "zip"
        else:
            with gzip.open(str(out) + ".gz", "wb", compresslevel=6) as g:
                g.write(body)
            try:
                txt = body.decode("utf-8", "replace")
                rec["rows"], rec["distinct_ids"], rec["head"] = count_rows(txt) if rec["status"] == 200 else (0, 0, txt[:300])
            except Exception as e:  # noqa: BLE001
                rec["parse_error"] = repr(e)[:200]
        log.append(rec)
        log_path.write_text(json.dumps(log, indent=1))
        print(json.dumps(rec))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
