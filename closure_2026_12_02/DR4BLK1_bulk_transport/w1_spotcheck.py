#!/usr/bin/env python3
"""DR4BLK1 W1 check B6: the archive spot-check. Compares every archive-fetched G3 chunk that exists and is complete
(real_research/data/widebinaries/dr4_extract/chunk_NN.fits, READ ONLY) with the bulk chunk of the same source_id range
(real_research/data/widebinaries/dr4_extract_bulk/chunk_NN.fits), in full.

Equality (criteria section 3, B6): same identifier set; integers exact; floats equal after casting both to the archive
column's datatype (NaN equals NaN: both transports encode a NULL float as NaN). Row order is not compared (the archive
query has no ORDER BY); rows are matched by source_id (by all columns if a source_id repeats). Column names, order
and FITS formats are reported and must agree. Sends no query; reads two local folders only; writes nothing in either.

  python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w1_spotcheck.py [--archive-manifest PATH] [--min-age 120]

Words: TRANSPORT IDENTICAL (every range compared agrees), TRANSPORT DIFFERS (with counts), SPOT-CHECK PENDING (no
complete archive chunk yet). Exit 0 / 2 / 1 respectively.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json, os, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ARCH = REPO / "real_research/data/widebinaries/dr4_extract"
BULK = REPO / "real_research/data/widebinaries/dr4_extract_bulk"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load(p):
    from astropy.io import fits
    with fits.open(p, memmap=False) as h:
        hdr = h[1].header
        d = h[1].data
        names = list(d.columns.names)
        forms = [c.format for c in d.columns]
        tnull = {names[i - 1]: hdr[f"TNULL{i}"] for i in range(1, len(names) + 1) if f"TNULL{i}" in hdr}
        cols = {c: np.array(d[c]) for c in names}
        nrows = hdr["NAXIS2"]
        width = hdr["NAXIS1"]
    return names, forms, tnull, cols, nrows, width


def complete(p, man, min_age):
    """An archive chunk counts as complete when its sha256 matches the archive manifest entry (if a manifest is
    given), or else when it opens, its data size agrees with NAXIS1 x NAXIS2, it is older than min_age seconds and no
    '.error' / partial marker sits beside it."""
    k = str(int(p.stem.split("_")[1]))
    if man is not None:
        e = man.get("chunks", {}).get(k)
        return (e is not None and e.get("sha256") == sha(p)), "manifest sha256"
    if time.time() - p.stat().st_mtime < min_age:
        return False, "too recent"
    if (p.parent / (p.name + ".error")).exists() and (p.parent / (p.name + ".error")).stat().st_mtime > p.stat().st_mtime:
        return False, "newer .error file beside it"
    try:
        from astropy.io import fits
        with fits.open(p, memmap=True) as h:
            nr, w = h[1].header["NAXIS2"], h[1].header["NAXIS1"]
            off = h[1].fileinfo()["datLoc"]
        ok = p.stat().st_size >= off + nr * w
        return ok, "size consistent with header" if ok else "truncated"
    except Exception as exc:
        return False, f"does not open ({type(exc).__name__})"


def compare(ka, kb):
    na, fa, ta, A, nra, _ = load(ka)
    nb, fb, tb, B, nrb, _ = load(kb)
    res = dict(archive_rows=int(nra), bulk_rows=int(nrb), columns_equal=(na == nb), formats_archive=fa,
               formats_bulk=fb, formats_equal=(fa == fb), tnull_archive=tnull_s(ta), tnull_bulk=tnull_s(tb))
    sa, sb = A["source_id"].astype(np.int64), B["source_id"].astype(np.int64)
    ua, ub = set(sa.tolist()), set(sb.tolist())
    res.update(ids_only_archive=len(ua - ub), ids_only_bulk=len(ub - ua), ids_both=len(ua & ub),
               repeated_ids_archive=int(len(sa) - len(ua)), repeated_ids_bulk=int(len(sb) - len(ub)))
    common = [c for c in na if c in nb]
    ia = np.isin(sa, list(ua & ub)); ib = np.isin(sb, list(ua & ub))
    A2 = {c: A[c][ia] for c in common}; B2 = {c: B[c][ib] for c in common}

    def order(D):
        keys = [D[c] for c in reversed(common) if D[c].dtype.kind in "iuf"]
        keys = [np.nan_to_num(k.astype(np.float64), nan=np.inf) if k.dtype.kind == "f" else k for k in keys[:-1]] + [D["source_id"]]
        return np.lexsort(keys)
    oa, ob = order(A2), order(B2)
    diff = {}
    if len(oa) == len(ob):
        for c in common:
            dt = A2[c].dtype.newbyteorder("=")
            x = A2[c][oa].astype(dt)
            y = B2[c][ob].astype(dt)
            if dt.kind == "f":
                bad = ~((x == y) | (np.isnan(x) & np.isnan(y)))
            else:
                bad = x != y
            diff[c] = int(bad.sum())
    else:
        diff["row_multiset"] = abs(len(oa) - len(ob))
    res["value_differences_per_column"] = diff
    res["identical"] = (res["columns_equal"] and res["formats_equal"] and res["ids_only_archive"] == 0
                        and res["ids_only_bulk"] == 0 and nra == nrb and not any(diff.values())
                        and res["repeated_ids_archive"] == res["repeated_ids_bulk"])
    return res


def tnull_s(t):
    return {k: int(v) for k, v in t.items()}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive-manifest", default=None, help="the archive fetch's manifest (read only), if available")
    ap.add_argument("--min-age", type=float, default=120.0)
    ap.add_argument("--out", default=str(HERE / "w1_spotcheck.json"))
    a = ap.parse_args(argv)
    man = json.loads(Path(a.archive_manifest).read_text()) if a.archive_manifest else None
    print(f"B6 archive spot-check, {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}")
    listing = sorted(os.listdir(ARCH)) if ARCH.exists() else []
    print(f"archive folder (read only): {len(listing)} entries: {listing}")
    out = dict(utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), ranges={})
    for k in range(12):
        pa_, pb = ARCH / f"chunk_{k:02d}.fits", BULK / f"chunk_{k:02d}.fits"
        if not pa_.exists():
            continue
        ok, why = complete(pa_, man, a.min_age)
        if not ok:
            print(f"chunk {k:02d}: archive file present but not counted complete ({why})")
            continue
        if not pb.exists():
            print(f"chunk {k:02d}: archive complete, bulk chunk missing")
            continue
        r = compare(pa_, pb)
        r.update(archive_sha256=sha(pa_), bulk_sha256=sha(pb), completeness=why)
        out["ranges"][str(k)] = r
        print(f"chunk {k:02d}: archive {r['archive_rows']:,d} rows, bulk {r['bulk_rows']:,d}; ids only archive "
              f"{r['ids_only_archive']}, only bulk {r['ids_only_bulk']}, both {r['ids_both']:,d}; repeated ids "
              f"{r['repeated_ids_archive']}/{r['repeated_ids_bulk']}; columns equal {r['columns_equal']}, formats "
              f"equal {r['formats_equal']}; value differences {r['value_differences_per_column']}; "
              f"{'IDENTICAL' if r['identical'] else 'DIFFERS'}")
    if not out["ranges"]:
        word, code = "SPOT-CHECK PENDING", 1
    elif all(r["identical"] for r in out["ranges"].values()):
        word, code = "TRANSPORT IDENTICAL", 0
    else:
        word, code = "TRANSPORT DIFFERS", 2
    out["word"] = word
    out["ranges_compared"] = sorted(out["ranges"], key=int)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    print(f"W1 spot-check: {word} (ranges compared: {out['ranges_compared'] or 'none'})")
    return code


if __name__ == "__main__":
    sys.exit(main())
