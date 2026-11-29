#!/usr/bin/env python3
"""FJD1 fetch (copied from EUC5-A3 a3_fetch_v3.py; v4.0 base, three extra columns): FastSpecFit Iron v4.0 per-healpix catalogues -> one compact table of chosen columns (every row kept).

  python3 -I a3_fetch.py --list <csv with survey,program,healpix columns> --out <npy> --raw <dir> [--keep]
"""
import argparse, csv, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits

BASE = "https://data.desi.lbl.gov/public/dr1/vac/dr1/fastspecfit/iron/v4.0/healpix"
META = ["TARGETID", "SURVEY", "PROGRAM", "HEALPIX", "RA", "DEC", "Z", "ZWARN", "DELTACHI2", "SPECTYPE", "DESI_TARGET",
        "BGS_TARGET", "LS_ID", "COADD_FIBERSTATUS", "FIBERFLUX_R", "FIBERTOTFLUX_R", "FLUX_G", "FLUX_R", "FLUX_Z", "FLUX_W1"]
SPEC = ["VDISP", "VDISP_IVAR", "LOGMSTAR", "LOGMSTAR_IVAR", "AGE", "ZZSUN", "TAUV", "SFR", "SFR_IVAR", "DN4000", "DN4000_IVAR",
        "DN4000_MODEL", "RCHI2", "RCHI2_CONT", "RCHI2_PHOT"]
FAST = ["SNR_B", "SNR_R", "SNR_Z", "APERCORR"]

def url(s, p, h): return "%s/%s/%s/%d/%d/fastspec-%s-%s-%d.fits.gz" % (BASE, s, p, h // 100, h, s, p, h)

def get(job):
    s, p, h, raw = job
    dst = os.path.join(raw, "fastspec-%s-%s-%d.fits.gz" % (s, p, h))
    if os.path.exists(dst) and os.path.getsize(dst) > 0: return dst, 200
    for k in range(4):
        r = subprocess.run(["curl", "-sL", "-A", "generic-client", "--max-time", "600", "-o", dst + ".part", "-w", "%{http_code}", url(s, p, h)],
                           capture_output=True, text=True)
        code = r.stdout.strip()
        if code == "200":
            os.replace(dst + ".part", dst); return dst, 200
        if code == "404":
            if os.path.exists(dst + ".part"): os.remove(dst + ".part")
            return dst, 404
        time.sleep(5 * (k + 1))
    return dst, int(code or 0)

def table(path):
    with fits.open(path, memmap=False) as h:
        m, s, f = h["METADATA"].data, h["SPECPHOT"].data, h["FASTSPEC"].data
        assert np.array_equal(m["TARGETID"], s["TARGETID"]) and np.array_equal(m["TARGETID"], f["TARGETID"])
        cols = [(c, np.asarray(m[c])) for c in META] + [(c, np.asarray(s[c])) for c in SPEC] + [(c, np.asarray(f[c])) for c in FAST]
    dt = [(c, (v.dtype.str.replace(">", "<") if v.dtype.kind != "U" else v.dtype.str)) for c, v in cols]
    out = np.zeros(len(cols[0][1]), dtype=dt)
    for c, v in cols: out[c] = v
    return out

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--list", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--raw", required=True); ap.add_argument("--keep", action="store_true"); a = ap.parse_args()
    os.makedirs(a.raw, exist_ok=True)
    jobs = sorted({(r["survey"], r["program"], int(r["healpix"]), a.raw) for r in csv.DictReader(open(a.list))})
    print("files to fetch: %d" % len(jobs), flush=True); t0 = time.time(); parts = []; miss = []
    with ThreadPoolExecutor(4) as ex:
        for i, (dst, code) in enumerate(ex.map(get, jobs)):
            if code != 200: miss.append((os.path.basename(dst), code)); continue
            t = table(dst); parts.append(t)
            if not a.keep: os.remove(dst)
            if i % 10 == 0: print("  %d / %d  rows so far %d  (%.0f s)" % (i + 1, len(jobs), sum(len(p) for p in parts), time.time() - t0), flush=True)
    allr = np.concatenate(parts) if parts else np.zeros(0)
    np.save(a.out, allr)
    print("done: %d files read, %d missing %s, %d rows -> %s (%.0f s)" % (len(parts), len(miss), miss[:8], len(allr), a.out, time.time() - t0), flush=True)

if __name__ == "__main__":
    main()
