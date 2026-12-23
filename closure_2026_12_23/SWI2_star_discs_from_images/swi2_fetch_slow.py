#!/usr/bin/env python3
"""SWI2: the cutouts the server refused as too many requests, one at a time with pauses.   python3 -I -B swi2_fetch_slow.py --go"""
import sys, os, time, urllib.request, urllib.error
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import swi2_fetch as F
if __name__ == "__main__":
    if "--go" not in sys.argv: sys.exit("stops here unless told to go")
    todo = [k for k in range(len(F.T)) if not os.path.exists(os.path.join(F.OUT, "%03d.fits" % k))]; bad = []
    time.sleep(60)
    for k in todo:
        q = F.T[k]; u = "https://www.legacysurvey.org/viewer/fits-cutout?ra=%.5f&dec=%.5f&layer=ls-dr9&pixscale=%s&size=256&bands=grz" % (float(q["ra"]), float(q["dec"]), q["pixscale"]); done = False
        for a in range(3):
            try:
                b = urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "python-urllib"}), timeout=60).read(2000000)
                if b[:6] == b"SIMPLE" and len(b) > 7e5: open(os.path.join(F.OUT, "%03d.fits" % k), "wb").write(b); done = True; break
            except urllib.error.HTTPError as e: time.sleep(max(60, int(e.headers.get("Retry-After") or 0)) if e.code == 429 else 10)
            except Exception: time.sleep(10)
        bad += [] if done else [q["name"]]; time.sleep(8)
    print("asked again for %d, one at a time: %d came, missing %s" % (len(todo), len(todo) - len(bad), bad or "none"))
