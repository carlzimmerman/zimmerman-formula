#!/usr/bin/env python3
"""GSP2 fetch: ages from spectra (MPA-JHU line indices) of SDSS DR17, as FROZEN_CRITERIA.md section 3 names them. Public table, no log-in.
  python3 -B gsp2_fetch.py        says what it would fetch and stops
  python3 -B gsp2_fetch.py --go   24 slices in right ascension, about 30 MB in all, into _external_data/gsp2/
Information only. Adopts nothing; no gate word moves."""
import sys, os, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "..", "_external_data", "gsp2")
URL = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"; ROWS = 323838
SQL = ("select i.ra,i.dec,i.z,i.sn_median,x.d4000_n,x.d4000_n_err,x.lick_hd_a,x.lick_hd_a_err from galSpecInfo i join galSpecIndx x on x.specObjID=i.specObjID "
       "where i.z between 0.003 and 0.09 and i.z_warning=0 and i.reliable=1 and x.d4000_n_err>0 and x.d4000_n_err<0.1 and i.ra>=%d and i.ra<%d")

def get(a):
    dst = os.path.join(OUT, "sdss_ra%03d.csv" % a)
    if os.path.exists(dst): return dst
    u = URL + "?" + urllib.parse.urlencode(dict(cmd=SQL % (a, a + 15), format="csv"))
    for k in range(4):
        try:
            b = urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "generic-client"}), timeout=120).read().decode()
            if b.startswith("#Table1\nra,dec,z"):
                open(dst + ".part", "w").write(b); os.replace(dst + ".part", dst); return dst
        except OSError: pass
        time.sleep(5 * (k + 1))
    return None

if __name__ == "__main__":
    print(f"SDSS DR17, galSpecInfo and galSpecIndx: {ROWS} rows, about 30 MB, from skyserver.sdss.org")
    if "--go" not in sys.argv: print("nothing fetched; add --go"); sys.exit(0)
    os.makedirs(OUT, exist_ok=True)
    with ThreadPoolExecutor(3) as ex: f = list(ex.map(get, range(0, 360, 15)))
    bad = [i * 15 for i, p in enumerate(f) if p is None]; n = sum(sum(1 for _ in open(p)) - 2 for p in f if p); print(f"slices {24 - len(bad)} of 24, missing {bad}; rows {n}, expected {ROWS}")
    sys.exit(0 if not bad and n == ROWS else 1)
