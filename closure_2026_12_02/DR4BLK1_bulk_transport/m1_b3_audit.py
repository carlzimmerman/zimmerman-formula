#!/usr/bin/env python3
"""DR4BLK1 check B3 on real bulk files (and twin T1 with M1_MUTATE=1, which must FAIL).

  python3 -B m1_b3_audit.py OUTDIR [N_PER_PRODUCT]

For a seeded random sample of data files of each product (seed 20261202, default 20 files each), two target id sets:
 (A) ids drawn from the file's own identifier column across all its row groups, plus the catalogue's DR3 ids that fall in
     the file's range, plus 10 ids absent from the file;
 (B) ids drawn from one random row group only, plus the 10 absent ids.
For each, the rows (id, row group, row index) found through row-group selection on the footer statistics (the reader's
stage 1, exactly as the run uses it) must equal the rows found by scanning the whole identifier column of the file.
The identifier column is the product's selection key (dr3_source_id for the cross-match, source_id otherwise).
Transport only. kappa = 1/2 FITTED; footings never pooled; not theory closed.
"""
import sys
sys.dont_write_bytecode = True
import json, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import m1_reader as R

SEED = 20261202
CAT = Path(__file__).resolve().parents[3] / "_external_data" / "ou24_supplement" / "spec_plx_dr17_kin_output_new_solar6d_all_AP.fits"


def main(outdir, nper=20):
    out = Path(outdir)
    L = []
    def P(s=""): print(s, flush=True); L.append(str(s))
    P(f"DR4BLK1 B3 selection audit on real files; seed {SEED}; {nper} files per product; M1_MUTATE={R.MUTATE}")
    from astropy.io import fits
    cat = np.unique(np.asarray(fits.open(CAT, memmap=True)[1].data["GAIAEDR3_SOURCE_ID_x"]).astype(np.int64))
    net = R.Net(cap_bytes=5e9, log=P); F = R.Footers(net, out / "cache")
    rng = np.random.default_rng(SEED)
    allok = True; t0 = time.time()
    for product, (table, key) in R.PRODUCTS.items():
        mp = json.load(open(out / f"m1_map_{product.replace('/', '__')}.json"))
        pick = sorted(rng.choice(len(mp["files"]), nper, replace=False).tolist())
        nok = 0; nrg = []
        for i in pick:
            rec = mp["files"][i]
            md, fsha, _ = F.get(product, rec["file"], rec["size"]); fb = F.path(product, rec["file"]).read_bytes()
            url = R.ROOT + product + "/" + rec["file"]
            st = R.stats_of(md, key)
            lo = min(s[1] for s in st); hi = max(s[2] for s in st)
            # the reference: the whole identifier column
            _, allids, _ = R.full_scan(net, url, rec["size"], md, fb, key, np.array([], np.int64))
            flat = np.concatenate(allids); present = set(flat.tolist())
            absent = []
            while len(absent) < 10:
                x = int(rng.integers(lo, hi + 1)) if hi > lo else lo + 1 + len(absent)
                if x not in present: absent.append(x)
            incat = cat[(cat >= lo) & (cat <= hi)]
            g1 = int(rng.integers(len(allids)))
            sets = {"A": np.unique(np.concatenate([rng.choice(flat, min(30, len(flat)), replace=False), incat[:200], absent])),
                    "B": np.unique(np.concatenate([rng.choice(allids[g1], min(30, len(allids[g1])), replace=False), absent]))}
            okf = True; msg = []
            for name, want in sets.items():
                want = np.sort(want.astype(np.int64))
                full, _, _ = R.full_scan(net, url, rec["size"], md, fb, key, want)
                rgs = R.select_row_groups(st, want)
                sel, _ = R.read_selected(net, url, rec["size"], md, fb, rgs, [key], key, want)
                a = sorted(zip(*[sel[c].to_pylist() for c in (key, "__rg", "__row")])) if sel is not None else []
                b = sorted(zip(*[full[c].to_pylist() for c in (key, "__rg", "__row")]))
                ok = a == b and len(b) > 0
                okf &= ok; msg.append(f"{name}: {len(want)} ids, {len(rgs)}/{md.num_row_groups} rg selected, rows {len(a)} vs scan {len(b)}")
            nok += okf; nrg.append(md.num_row_groups)
            P(f"  {'PASS' if okf else 'FAIL'} {product}/{rec['file']} (footer sha256 {fsha[:16]}; rows {md.num_rows:,}): " + "; ".join(msg))
        ok = nok == len(pick)
        allok &= ok
        P(f"B3 {product}: {nok} of {len(pick)} files equal (row groups per sampled file {min(nrg)}-{max(nrg)}) -> {'PASS' if ok else 'FAIL'}")
    P(f"bytes transferred {net.bytes:,}; {time.time() - t0:.0f} s; peak RSS {R.rss_mb():.0f} MB")
    P(f"B3: {'PASS' if allok else 'FAIL'}")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 20))
