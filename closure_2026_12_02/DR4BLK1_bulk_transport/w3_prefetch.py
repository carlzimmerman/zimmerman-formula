#!/usr/bin/env python3
"""DR4BLK1 W3: prefetch the page indexes (column index of source_id, offset indexes of the columns W3 reads) of EVERY row
group of both all-source products into the footer cache, so that the real run reads only data pages. Metadata only (no row
is read). Resumable (cached per row group). Network: anonymous range GETs under https://cdn.gea.esac.esa.int/Gaia/gdr4/All-source/.
Run: python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_prefetch.py [--connections 8]"""
import sys
sys.dont_write_bytecode = True
import argparse, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w3_cones as WC
WC.guard_network()
import w3_reader as RD

COLS = {"astrometry": ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error"], "photometry": ["source_id", "phot_g_mean_mag"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--connections", type=int, default=8)
    ap.add_argument("--footer-cache", default=str(WC.DEFAULT_FOOTER_CACHE))
    ap.add_argument("--cap-gb", type=float, default=0.5)
    a = ap.parse_args()
    led = RD.Ledger(cap_bytes=a.cap_gb * 1e9); tr = RD.HttpTransport(led, a.connections)
    from concurrent.futures import ThreadPoolExecutor
    t0 = time.time()
    for prod, cols in COLS.items():
        files, _, _ = RD.load_listing(tr, prod, a.footer_cache)
        foot, _ = RD.fetch_all_footers(tr, files, a.footer_cache, workers=a.connections, log=lambda s: None, keep=set(cols))
        jobs = [(rel, g) for rel in foot for g in range(len(foot[rel].rgs))]
        n_new = 0
        with ThreadPoolExecutor(a.connections) as ex:
            for i, (_, fresh) in enumerate(ex.map(lambda x: RD.fetch_page_index(tr, foot[x[0]], x[1], cols, a.footer_cache), jobs)):
                n_new += fresh
                if (i + 1) % 2000 == 0:
                    print(f"  {RD.PRODUCTS[prod]}: {i + 1}/{len(jobs)} row groups, {n_new} fetched now, {led.bytes / 1e6:.1f} MB, {time.time() - t0:.0f} s", flush=True)
        print(f"{RD.PRODUCTS[prod]}: page indexes of {len(jobs)} row groups cached ({n_new} fetched now)", flush=True)
    print(f"prefetch done: {led.bytes / 1e6:.1f} MB in {led.gets:,d} GETs, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
