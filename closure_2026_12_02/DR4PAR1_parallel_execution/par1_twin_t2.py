#!/usr/bin/env python3
"""DR4PAR1 twin T2 (criteria FROZEN_CRITERIA.md section 2): one cached fit replaced by the fit of a different catalogue. NEW CODE.

Copies a prefilled DP7 fit cache (fit_cache.json) to --dst, with the entry of build k's BASE catalogue (key = DP7's own key for the
bytes of <work>/kNN_cones-literal_pipeline/base.csv) replaced by the cached fit of build k+1's base catalogue. The unmodified G11S
command run with --out-dir on the folder holding --dst then serves that wrong fit for k, and the E2 comparison must FAIL.
  python3 -B par1_twin_t2.py --src SRC/work/fit_cache.json --work SRC/work --k 7 --dst DST/work/fit_cache.json
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json
from pathlib import Path

PIPE16 = "7c884e0e0a4cb9cb"


def key(p):
    return f"{hashlib.sha256(Path(p).read_bytes()).hexdigest()}|20261216|{PIPE16}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True); ap.add_argument("--work", required=True); ap.add_argument("--k", type=int, default=7); ap.add_argument("--dst", required=True)
    a = ap.parse_args()
    d = json.loads(Path(a.src).read_text())
    kk = key(Path(a.work) / f"k{a.k:02d}_cones-literal_pipeline" / "base.csv")
    kn = key(Path(a.work) / f"k{a.k + 1:02d}_cones-literal_pipeline" / "base.csv")
    if kk not in d or kn not in d:
        raise SystemExit("keys not in the cache")
    old = d[kk]
    d[kk] = d[kn]
    Path(a.dst).parent.mkdir(parents=True, exist_ok=True)
    Path(a.dst).write_text(json.dumps(d, indent=0))
    print(f"T2: cache entry of k = {a.k} base ({kk[:16]}) replaced by the fit of k = {a.k + 1} base: canonical {old['canonical']['g']} -> {d[kk]['canonical']['g']}, "
          f"alt {old['alt']['g']} -> {d[kk]['alt']['g']}; {len(d)} entries written to the twin cache")


if __name__ == "__main__":
    sys.exit(main())
