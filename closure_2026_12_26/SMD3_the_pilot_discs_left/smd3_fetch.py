"""SMD3 fetch, asked for by Carl on 26 December 2026: g, r, z cutouts of the DESI Legacy Imaging Surveys DR10 for smd3_targets.csv, 256 x 256 pixels, about 0.8 MB each. Only sky positions are sent.
python3 -I -B smd3_fetch.py --go"""
import sys, os, csv, time, hashlib, urllib.request
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(H, "..", "..", "_external_data", "smd3", "img"); T = list(csv.DictReader(open(os.path.join(H, "smd3_targets.csv"))))
def img(k):
    q = T[k]; p = os.path.join(X, "%03d.fits" % k); e = "short answer"
    if os.path.exists(p) and os.path.getsize(p) > 5e5: return "kept"
    for a in range(4):
        try:
            b = urllib.request.urlopen(urllib.request.Request("https://www.legacysurvey.org/viewer/fits-cutout?ra=%.5f&dec=%.5f&layer=ls-dr10&pixscale=%s&size=256&bands=grz" % (float(q["ra"]), float(q["dec"]), q["pixscale"]), headers={"User-Agent": "python-urllib"}), timeout=60).read(3000000)
            if b[:6] == b"SIMPLE" and len(b) > 5e5: open(p, "wb").write(b); return "new"
            e = "short answer, %d bytes" % len(b)
        except Exception as x: e = type(x).__name__ + " " + str(x)[:60]
        time.sleep(2 * 2 ** a)
    return "FAILED %s %s" % (q["name"], e)
if __name__ == "__main__":
    if "--go" not in sys.argv: sys.exit("stops here unless told to go")
    os.makedirs(X, exist_ok=True); t = time.time()
    with ThreadPoolExecutor(4) as x: R = list(x.map(img, range(len(T))))
    h = hashlib.sha256(b"".join(open(os.path.join(X, f), "rb").read() for f in sorted(os.listdir(X)))).hexdigest(); print("%d cutouts: %d new, %d kept, %d failed; %.0f MB; %.0f s; sha256 of all in order %s" % (len(T), R.count("new"), R.count("kept"), sum(r[:4] == "FAIL" for r in R), sum(os.path.getsize(os.path.join(X, f)) for f in os.listdir(X)) / 1e6, time.time() - t, h)); [print(r) for r in R if r[:4] == "FAIL"]
