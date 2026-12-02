#!/usr/bin/env python3
"""DR4BLK1 M1: page reads (m1_pages.py) against whole-column-chunk reads by pyarrow, on real bulk files.

  python3 -B m1_pages_audit.py OUTDIR [N_FILES]       (twin: M1_PAGES_MUTATE=1 shifts the page lookup by one -> must FAIL)

For a seeded random sample of GaiaSource and AllSourceAstrometry files (seed 20261203): in one row group, 60 random rows
plus the first and last row; every column M1 reads besides source_id: values (bitwise) and NULLs from page reads must
equal pyarrow's decoding of the whole chunk. Pass = all equal. kappa = 1/2 FITTED; not theory closed.
"""
import sys, os
sys.dont_write_bytecode = True
import json, time
from pathlib import Path
import numpy as np
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import m1_reader as R
import m1_pages as PG
from m1_map import READ

MUT = int(os.environ.get("M1_PAGES_MUTATE", "0"))


def main(outdir, nfiles=12):
    out = Path(outdir); rng = np.random.default_rng(20261203)
    net = R.Net(cap_bytes=3e9, log=print); F = R.Footers(net, out / "cache")
    print(f"DR4BLK1 page-read audit; seed 20261203; {nfiles} files per product; M1_PAGES_MUTATE={MUT}", flush=True)
    allok = True
    for product in ("GaiaSource", "All-source/AllSourceAstrometry"):
        mp = json.load(open(out / f"m1_map_{product.replace('/', '__')}.json"))
        cols = [c for c in READ[product] if c != "source_id"]
        nok = 0
        for i in sorted(rng.choice(len(mp["files"]), nfiles, replace=False).tolist()):
            rec = mp["files"][i]; url = R.ROOT + product + "/" + rec["file"]
            md, _, _ = F.get(product, rec["file"], rec["size"]); fb = F.path(product, rec["file"]).read_bytes()
            g = int(rng.integers(md.num_row_groups)); n = md.row_group(g).num_rows
            rows = np.unique(np.concatenate([rng.choice(n, 60, replace=False), [0, n - 1]]))
            prow = rows + 1 if MUT else rows
            prow = np.minimum(prow, n - 1)
            got, nb = PG.read_rows_by_pages(net, url, rec["size"], md, fb, g, cols, prow)
            f = pq.ParquetFile(R.RangeFile(net, url, rec["size"], fb), metadata=md, pre_buffer=False, buffer_size=0)
            ref = f.read_row_group(g, columns=cols).take(rows)
            ok = all(got[c].type == ref[c].type and got[c].is_null().to_pylist() == ref[c].is_null().to_pylist() and
                     np.array_equal(np.asarray(got[c].fill_null(0).to_numpy()).view(np.uint8),
                                    np.asarray(ref[c].combine_chunks().fill_null(0).to_numpy()).view(np.uint8)) for c in cols)
            nulls = sum(ref[c].null_count for c in cols)
            nok += ok
            print(f"  {'PASS' if ok else 'FAIL'} {product}/{rec['file']} rg {g} ({n:,} rows): {len(rows)} rows x {len(cols)} columns, "
                  f"NULLs in reference {nulls}; page bytes {nb:,} vs chunk bytes "
                  f"{sum(md.row_group(g).column([md.schema.column(k).path for k in range(md.num_columns)].index(c)).total_compressed_size for c in cols):,}", flush=True)
        allok &= nok == nfiles
        print(f"page audit {product}: {nok} of {nfiles} files equal -> {'PASS' if nok == nfiles else 'FAIL'}", flush=True)
    print(f"bytes transferred {net.bytes:,}; peak RSS {R.rss_mb():.0f} MB")
    print(f"PAGE AUDIT: {'PASS' if allok else 'FAIL'}")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 12))
