#!/usr/bin/env python3
"""CGL2 fetch: eRASS1 DR1 sky tiles (band 022 image and vignetted exposure map) over the KiDS red galaxies, from NASA's official copy (HEASARC); the MPE archive did not answer on 2026-12-22, and NASA's files are the same bytes as tiles fetched from MPE before. Tiles already on disk from RAW13 are used where they are. Data files only, generic User-Agent. -> _external_data/cgl2/tiles/ (outside git)"""
import json, os, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "_external_data", "cgl2"); N = json.load(open(os.path.join(W, "need.json"))); UA = {"User-Agent": "python-urllib/3"}
def one(a):
    q, (u, n) = a; d = os.path.join(W, "tiles", q); os.makedirs(d, exist_ok=True); p = os.path.join(d, u.rsplit("/", 1)[1])
    if os.path.exists(p) and os.path.getsize(p) == n: return 0
    for k in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=120) as r: b = r.read()
            if len(b) == n: open(p + ".part", "wb").write(b); os.replace(p + ".part", p); open(os.path.join(W, "fetch_log.txt"), "a").write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} {u} {n}\n"); return n
        except Exception as e: time.sleep(5 * (k + 1))
    print("FAILED", u, flush=True); return -1
if __name__ == "__main__":
    J = [(q, tuple(y)) for q, x in N["files"].items() if q not in N["have"] for y in x]; t = time.time()
    with ThreadPoolExecutor(4) as ex: R = list(ex.map(one, J))
    print(f"files {len(J)}, fetched {sum(r > 0 for r in R)}, failed {sum(r < 0 for r in R)}, {sum(r for r in R if r > 0) / 1e9:.2f} GB in {time.time() - t:.0f} s")
