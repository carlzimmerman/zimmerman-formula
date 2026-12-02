#!/usr/bin/env python3
"""DR4BLK1 check B6 for M1: archive rows against bulk rows, field by field. READ-ONLY on the archive fetch's folder.

  python3 -B m1_spotcheck.py ARCHIVE_DIR BULK_DIR

ARCHIVE_DIR = the live archive fetch's output folder (SPM1's own cache/ of query results, and its sb1_pm_dr4.csv when
complete); BULK_DIR = the M1 bulk run's folder (SPM1's cache/ written by the same code on bulk rows). SPM1 names each
cached batch by the sha256 of its query text, so a batch of the same query has the same file name in both folders.
For every archive batch: the bulk batch of the same name must hold the same rows (as multisets): integers exact; a float
column equal after casting both to the archive column's datatype (float -> float32, double -> float64); NULL = NULL.
An archive batch with no bulk batch of the same name is a query the bulk run did not send: counted as a difference.
If ARCHIVE_DIR/sb1_pm_dr4.csv exists, the two CSV files are compared in full (same rule, by source_id).
Words: TRANSPORT IDENTICAL (at least two cross-match batches and their curated-table batches compared, no difference),
TRANSPORT DIFFERS (with counts), SPOT-CHECK PENDING (too few archive batches). Never writes into ARCHIVE_DIR.
kappa = 1/2 FITTED; footings never pooled; not theory closed.
"""
import sys
sys.dont_write_bytecode = True
import csv, json
from pathlib import Path
import numpy as np

TYPES = {"source_id": "long", "dr3_source_id": "long", "angular_distance": "float", "magnitude_difference": "float",
         "pmra": "double", "pmdec": "double", "pmra_error": "float", "pmdec_error": "float", "pmra_pmdec_corr": "float",
         "ra": "double", "dec": "double", "phot_g_mean_mag": "float"}   # vosi_tables.xml, gaiadr4 tables


def norm(c, v):
    if v is None: return None
    t = TYPES.get(c)
    if t == "long": return int(v)
    if t == "float": return float(np.float32(v)) if np.isfinite(np.float32(v)) else ("nan" if np.isnan(v) else float(v))
    if t == "double": return float(np.float64(v)) if np.isfinite(v) else ("nan" if np.isnan(v) else float(v))
    return v


def key_rows(rows):
    out = {}
    for r in rows:
        k = tuple(sorted((c, norm(c, v)) for c, v in r.items()))
        out[k] = out.get(k, 0) + 1
    return out


def kind(rows):
    if not rows: return "empty"
    c = set(rows[0])
    return "xmatch" if "dr3_source_id" in c else ("curated" if "phot_g_mean_mag" in c else "allsource")


def main(adir, bdir):
    adir, bdir = Path(adir), Path(bdir)
    L = []
    def P(s=""): print(s, flush=True); L.append(str(s))
    P("DR4BLK1 B6 archive spot-check (M1). Archive folder read only.")
    afiles = sorted((adir / "cache").glob("*.json")) if (adir / "cache").exists() else []
    n = dict(compared=0, unreadable=0, no_bulk_batch=0, differ=0, rows_archive=0, rows_bulk=0, rows_unmatched=0)
    by = {}
    for f in afiles:
        try: arows = json.load(open(f))
        except Exception: n["unreadable"] += 1; continue
        b = bdir / "cache" / f.name
        k = kind(arows)
        if not b.exists():
            n["no_bulk_batch"] += 1; P(f"  archive batch {f.name} ({k}, {len(arows)} rows): no bulk batch of the same query"); continue
        brows = json.load(open(b))
        A, B = key_rows(arows), key_rows(brows)
        n["compared"] += 1; n["rows_archive"] += len(arows); n["rows_bulk"] += len(brows)
        by[k if k != "empty" else kind(brows)] = by.get(k if k != "empty" else kind(brows), 0) + 1
        if A != B:
            n["differ"] += 1
            diff = sum(abs(A.get(x, 0) - B.get(x, 0)) for x in set(A) | set(B))
            n["rows_unmatched"] += diff
            P(f"  DIFFERS {f.name} ({k}): archive {len(arows)} rows, bulk {len(brows)} rows, unmatched row count {diff}")
    P(f"batches: archive {len(afiles)}, compared {n['compared']} (by kind {by}), unreadable {n['unreadable']} (a file being "
      f"written), no bulk batch {n['no_bulk_batch']}, differing {n['differ']}; rows archive {n['rows_archive']:,} bulk {n['rows_bulk']:,}; "
      f"unmatched rows {n['rows_unmatched']}")
    csvres = None
    ac, bc = adir / "sb1_pm_dr4.csv", bdir / "sb1_pm_dr4.csv"
    if ac.exists():
        ra = {r["source_id"]: r for r in csv.DictReader(open(ac))}; rb = {r["source_id"]: r for r in csv.DictReader(open(bc))}
        same = ra.keys() == rb.keys() and all(ra[s] == rb[s] for s in ra)
        csvres = dict(archive_rows=len(ra), bulk_rows=len(rb), only_archive=len(ra.keys() - rb.keys()),
                      only_bulk=len(rb.keys() - ra.keys()), differing=sum(1 for s in ra.keys() & rb.keys() if ra[s] != rb[s]),
                      identical_text=open(ac, "rb").read() == open(bc, "rb").read())
        P(f"full CSV comparison: {json.dumps(csvres)}")
        if not same: n["differ"] += 1
    else:
        P("full CSV comparison: the archive sb1_pm_dr4.csv does not exist yet")
    enough = by.get("xmatch", 0) >= 2 and by.get("curated", 0) >= 2
    if n["differ"] or n["no_bulk_batch"]:
        word = f"TRANSPORT DIFFERS ({n['differ']} differing batches, {n['no_bulk_batch']} archive batches with no bulk batch, {n['rows_unmatched']} unmatched rows)"
    elif enough or (csvres and csvres["identical_text"]):
        word = "TRANSPORT IDENTICAL"
    else:
        word = "SPOT-CHECK PENDING"
    P(f"word: {word}" + ("" if enough else " (fewer than two cross-match and two curated-table archive batches compared so far)"
                         if word != "TRANSPORT IDENTICAL" else ""))
    return word, n, L


if __name__ == "__main__":
    w, n, L = main(sys.argv[1], sys.argv[2])
    sys.exit(0 if w.startswith("TRANSPORT IDENTICAL") else (2 if w.startswith("SPOT") else 1))
