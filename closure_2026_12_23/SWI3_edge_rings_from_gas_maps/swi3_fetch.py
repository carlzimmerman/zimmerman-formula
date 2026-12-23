#!/usr/bin/env python3
"""SWI3: gas maps of the galaxies of SWI2 that have public ones.   python3 -I -B swi3_fetch.py --go things|halogas|wallaby
Lists: _external_data/swi3/wal.json (CADC, WALLABY pilot releases 1 and 2), halogas.json (Zenodo 3715549). Files go to _external_data/swi3/. Cap 520 MB."""
import sys, os, json, time, hashlib, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "..", "_external_data", "swi3")
TH = "NGC_2403 NGC_2841 NGC_2903 NGC_2976 NGC_3198 NGC_3521 NGC_5055 NGC_6946 NGC_7331 NGC_7793".split()
HA = "NGC0891 NGC1003 NGC2403 NGC3198 NGC4559 NGC5055 NGC5585 UGC4278".split()
def wanted(w):
    if w == "things": return [("things/%s_NA_%s.fits" % (g, m), "https://things.www3.mpia.de/Data_files/%s_NA_%s_THINGS.FITS" % (g, m), None, None) for g in TH for m in ("MOM0", "MOM1", "MOM2")]
    if w == "halogas": return [("halogas/" + f["key"], "https://zenodo.org/records/3715549/files/%s?download=1" % f["key"], f["size"], f["checksum"].split(":")[-1]) for f in json.load(open(os.path.join(OUT, "halogas.json")))["files"] if f["key"].split("-")[0] in HA and ("mom0m" in f["key"] or "mom1m" in f["key"])]
    end = ("_cube.fits", "_mask.fits", "_mom0.fits", "_mom1.fits", "_mom2.fits", "_AvgMod.txt")
    return [("wallaby/" + x["uri"].split("/")[-1], "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/" + x["uri"], int(x["contentLength"]), None) for x in json.load(open(os.path.join(OUT, "wal.json"))) if x["uri"].endswith(end)]
if __name__ == "__main__":
    if "--go" not in sys.argv: sys.exit("stops here unless told to go")
    for w in [a for a in sys.argv[1:] if a in ("things", "halogas", "wallaby")]:
        n = t = 0; bad = []; os.makedirs(os.path.join(OUT, w), exist_ok=True); W = wanted(w); assert sum(x[2] or 0 for x in W) < 2.6e8
        for f, u, size, md in W:
            p = os.path.join(OUT, f)
            if not os.path.exists(p):
                for a in range(3):
                    try:
                        b = urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "python-urllib"}), timeout=120).read(60000000)
                        if (f.endswith(".txt") or b[:6] == b"SIMPLE") and (md is None or hashlib.md5(b).hexdigest() == md) and (size is None or len(b) == size): open(p, "wb").write(b); break
                    except Exception: pass
                    time.sleep(15 * (a + 1))
                time.sleep(0.5)
            if os.path.exists(p): n += 1; t += os.path.getsize(p)
            else: bad.append(f)
        print("%s: %d of %d files, %.0f MB, missing %s" % (w, n, len(W), t / 1e6, bad or "none"), flush=True)
