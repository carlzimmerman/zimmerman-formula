"""SMD1 fetch, asked for by Carl on 26 December 2026: PROBES II (two files, 15.7 MB, its compiler's own site) and g, r, z cutouts of the DESI Legacy Imaging Surveys DR10 for smd1_targets.csv, 256 x 256 pixels, about 0.8 MB each. Only sky positions are sent.
python3 -I -B smd1_fetch.py --go"""
import sys, os, csv, time, hashlib, urllib.request
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(H, "..", "..", "_external_data", "smd1"); T = list(csv.DictReader(open(os.path.join(H, "smd1_targets.csv"))))
P = "https://mattfrosst.github.io/assets/probes/"
def grab(u, cap): return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "python-urllib"}), timeout=60).read(cap)
def img(k):
    q = T[k]; p = os.path.join(X, "img", "%03d.fits" % k); e = "short answer"
    if os.path.exists(p) and os.path.getsize(p) > 5e5: return "kept"
    for a in range(4):
        try:
            b = grab("https://www.legacysurvey.org/viewer/fits-cutout?ra=%.5f&dec=%.5f&layer=ls-dr10&pixscale=%s&size=256&bands=grz" % (float(q["ra"]), float(q["dec"]), q["pixscale"]), 3000000)
            if b[:6] == b"SIMPLE" and len(b) > 5e5: open(p, "wb").write(b); return "new"
            e = "short answer, %d bytes" % len(b)
        except Exception as x: e = type(x).__name__ + " " + str(x)[:60]
        time.sleep(2 * 2 ** a)
    return "FAILED %s %s" % (q["name"], e)
if __name__ == "__main__":
    if "--go" not in sys.argv: sys.exit("stops here unless told to go")
    for f, cap in (("probes2_main_table.csv", 2000000), ("probes2_files.zip", 30000000)):
        p = os.path.join(X, "probes2", f)
        if not os.path.exists(p): open(p, "wb").write(grab(P + f, cap))
        b = open(p, "rb").read(); print("%s  %d bytes  sha256 %s" % (f, len(b), hashlib.sha256(b).hexdigest()))
    t = time.time()
    with ThreadPoolExecutor(4) as x: R = list(x.map(img, range(len(T))))
    print("%d cutouts: %d new, %d kept, %d failed; %.0f MB; %.0f s" % (len(T), R.count("new"), R.count("kept"), sum(r[:4] == "FAIL" for r in R), sum(os.path.getsize(os.path.join(X, "img", f)) for f in os.listdir(os.path.join(X, "img"))) / 1e6, time.time() - t)); [print(r) for r in R if r[:4] == "FAIL"]
