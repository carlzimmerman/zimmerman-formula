#!/usr/bin/env python3
"""SWI2: public g, r, z cutouts of the DESI Legacy Imaging Surveys (DR9) for the galaxies in swi2_targets.csv, 256 x 256 pixels, about 0.8 MB each.
python3 -I -B swi2_fetch.py --go      stops above 240 MB in all; four at a time; what is there already is kept
Only sky positions are sent. Information only."""
import sys, os, csv, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "..", "_external_data", "swi2"); CAP = 240e6
T = list(csv.DictReader(open(os.path.join(HERE, "swi2_targets.csv"))))
def get(k):
    q = T[k]; p = os.path.join(OUT, "%03d.fits" % k); u = "https://www.legacysurvey.org/viewer/fits-cutout?ra=%.5f&dec=%.5f&layer=ls-dr9&pixscale=%s&size=256&bands=grz" % (float(q["ra"]), float(q["dec"]), q["pixscale"])
    if os.path.exists(p) and os.path.getsize(p) > 7e5: return "kept"
    for a in range(5):
        try:
            b = urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "python-urllib"}), timeout=60).read(2000000)
            if b[:6] == b"SIMPLE" and len(b) > 7e5: open(p, "wb").write(b); return "new"
        except Exception as e: err = type(e).__name__ + " " + str(e)[:60]
        time.sleep(3 * 2 ** a)
    return "FAILED %s %s" % (q["name"], err if "err" in dir() else "short answer")
if __name__ == "__main__":
    if "--go" not in sys.argv: sys.exit("stops here unless told to go: %d cutouts, about %.0f MB" % (len(T), len(T) * 0.792))
    assert len(T) * 0.8e6 < CAP; t = time.time()
    with ThreadPoolExecutor(4) as x: R = list(x.map(get, range(len(T))))
    print("%d cutouts: %d new, %d kept, %d failed; %.0f MB; %.0f s" % (len(T), R.count("new"), R.count("kept"), sum(r[:4] == "FAIL" for r in R), sum(os.path.getsize(os.path.join(OUT, f)) for f in os.listdir(OUT)) / 1e6, time.time() - t)); [print(r) for r in R if r[:4] == "FAIL"]
