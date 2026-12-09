#!/usr/bin/env python3
"""RAW13 fetch (FROZEN_CRITERIA.md section 1). Official eRASS1 DR1 archive only; data files only.
    python3 -I raw13_fetch.py tiles      # skytile API -> raw/erass1_dr1/tiles.json
    python3 -I raw13_fetch.py files      # band 022 image (with EVENTS) + exposure map per tile
    python3 -I raw13_fetch.py mask       # DR1 Main cone searches (point-source mask)
    python3 -I raw13_fetch.py arf        # one source-products tar (ARF shape)
Budget guard: stops before any file > 5 GB or total > 20 GB. Generic User-Agent; no personal details."""
import glob, json, os, sys, time, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); RAW = os.path.join(HERE, "raw"); E1 = os.path.join(RAW, "erass1_dr1")
REPO = os.path.dirname(os.path.dirname(HERE))
UA = {"User-Agent": "python-urllib/3"}; BASE = "https://erosita.mpe.mpg.de/erodat"
FIVE, TWENTY = 5e9, 20e9
def get(url, timeout=120):
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r: return r.read()
        except Exception as e:
            if k == 3: raise
            time.sleep(5 * (k + 1))
def head_size(url):
    req = urllib.request.Request(url, headers=UA, method="HEAD")
    with urllib.request.urlopen(req, timeout=60) as r: return int(r.headers.get("Content-Length", "0"))
def total_raw():
    return sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(RAW) for f in fs)
def targets():
    import numpy as np
    d = np.load(os.path.join(REPO, "rebuild_2026_10_22", "X7_cluster_core_significance", "x7_measure_percluster.npz"))
    T = [dict(name=str(n), ra=float(a), dec=float(b)) for n, a, b in zip(d["name"], d["ra"], d["dec"])]
    X = os.path.join(REPO, "real_research", "data", "xcop")
    from astropy.io import fits
    for c in sorted(os.listdir(X)):
        f = os.path.join(X, c, f"{c}_fgas_profile.fits")
        if os.path.exists(f):
            h = fits.getheader(f, 1); T.append(dict(name="XCOP_" + c, ra=float(h["RA"]), dec=float(h["DEC"])))
    return T
def tiles():
    os.makedirs(E1, exist_ok=True); out = {}
    for t in targets():
        r = json.loads(get(f"{BASE}/skyview/skytile_search_api/?RA={t['ra']}&DEC={t['dec']}&RAD=0.7"))
        out[t["name"]] = dict(ra=t["ra"], dec=t["dec"], tiles=[dict(srvmap=x["srvmap"], de_sky=x["de_sky"], ra_cen=x["ra_cen"], de_cen=x["de_cen"]) for x in r["tiles"]])
    json.dump(out, open(os.path.join(E1, "tiles.json"), "w"), indent=0)
    allt = {x["srvmap"] for v in out.values() for x in v["tiles"] if x["de_sky"]}
    print(f"targets {len(out)}, DE tiles {len(allt)}, targets with no DE tile {sum(1 for v in out.values() if not any(x['de_sky'] for x in v['tiles']))}")
def nearest_tiles():
    """the single tile per target whose centre is nearest (criteria section 2 step 1)"""
    import math
    T = json.load(open(os.path.join(E1, "tiles.json"))); need = {}
    for n, v in T.items():
        de = [x for x in v["tiles"] if x["de_sky"]]
        if not de: continue
        cd = math.cos(math.radians(v["dec"]))
        best = min(de, key=lambda x: ((x["ra_cen"] - v["ra"] + 180) % 360 - 180) ** 2 * cd ** 2 + (x["de_cen"] - v["dec"]) ** 2)
        need[n] = best["srvmap"]
    return need
def files():
    need = nearest_tiles(); tl = sorted(set(need.values()), reverse="--reverse" in sys.argv); print(f"{len(need)} targets in DE sky, {len(tl)} tiles"); log = open(os.path.join(E1, "fetch_log.txt"), "a")
    for t in tl:
        s = f"{t:06d}"; d = os.path.join(E1, s); os.makedirs(d, exist_ok=True)
        for kind, sub in (("022_Image", "EXP_010"), ("022_ExposureMap", "DET_010")):
            if glob.glob(os.path.join(d, f"e?01_{s}_{kind}_c010.fits.gz")): continue
            import re  # prefix em01 (MPE) or eb01 (MPE+IKI), per the archive's file-naming scheme
            lst = get(f"{BASE}/data/download/{s[3:]}/{s[:3]}/{sub}/").decode(); fn = re.findall(rf'href="(e[a-z]01_{s}_{kind}_c010\.fits\.gz)"', lst)[0]; dst = os.path.join(d, fn)
            url = f"{BASE}/data/download/{s[3:]}/{s[:3]}/{sub}/{fn}"
            sz = head_size(url)
            if sz > FIVE: print(f"STOP: {fn} is {sz/1e9:.2f} GB (> 5 GB)"); sys.exit(9)
            if total_raw() + sz > TWENTY: print(f"STOP: total would pass 20 GB at {fn}"); sys.exit(9)
            b = get(url, 600); open(dst + ".part", "wb").write(b); os.replace(dst + ".part", dst)
            log.write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} {url} {len(b)}\n"); log.flush()
        print(t, f"{total_raw()/1e9:.2f} GB", flush=True)
def mask():
    d = os.path.join(RAW, "erass1_dr1_main_cones"); os.makedirs(d, exist_ok=True)
    for t in targets():
        dst = os.path.join(d, t["name"].replace(" ", "_") + ".json")
        if os.path.exists(dst): continue
        b = get(f"{BASE}/catalogue/json_cone_search?CAT=DR1_Main&RA={t['ra']}&DEC={t['dec']}&SR=0.7")
        open(dst, "wb").write(b)
    print("cones", len(os.listdir(d)))
def arf():
    import re
    need = nearest_tiles(); s = f"{sorted(set(need.values()))[0]:06d}"; d = os.path.join(RAW, "erass1_dr1_sourceproducts"); os.makedirs(d, exist_ok=True)
    lst = get(f"{BASE}/data/download/{s[3:]}/{s[:3]}/SOU_010/01/").decode()
    fn = re.findall(r'href="(em01_\d+_000_SourceProducts_\d+_c010\.tar\.xz)"', lst)[0]
    url = f"{BASE}/data/download/{s[3:]}/{s[:3]}/SOU_010/01/{fn}"; b = get(url, 600); open(os.path.join(d, fn), "wb").write(b)
    open(os.path.join(d, "fetch_log.txt"), "a").write(f"{url} {len(b)}\n"); print(fn, len(b))
if __name__ == "__main__":
    {"tiles": tiles, "files": files, "mask": mask, "arf": arf}[sys.argv[1]]()
