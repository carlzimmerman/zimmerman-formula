#!/usr/bin/env python3
"""LDR3 fetch of the redshifts for sample E: DESI DR1 (NOIRLab Astro Data Lab, table desi_dr1.zpix), kept as 180 slices of 2 degrees in right ascension; slices on disk are kept; one request asks for up to five missing neighbours and is cut into slices here; then rows and sums are checked. python3 -I ldr3_fetch.py <data folder>"""
import sys, os, time, glob, hashlib, urllib.parse, urllib.request, concurrent.futures as cf
OUT = os.path.join(sys.argv[1], "raw"); STEP, WANT = 2.0, 2377661; URL = "https://datalab.noirlab.edu/tap/sync"; HEAD = "targetid,mean_fiber_ra,mean_fiber_dec,z,program"; W = "zwarn = 0 AND spectype = 'GALAXY' AND zcat_primary = 't' AND z BETWEEN 0.012 AND 0.175"
name = lambda i: os.path.join(OUT, f"zpix_ra{i * STEP:05.1f}_{(i + 1) * STEP:05.1f}.csv")
def block(I):
    a, b = I[0] * STEP, (I[-1] + 1) * STEP
    for k in range(400):
        try:
            d = urllib.request.urlopen(URL + "?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC="1000000", QUERY=f"SELECT {HEAD.replace(',', ', ')} FROM desi_dr1.zpix WHERE {W} AND mean_fiber_ra >= {a} AND mean_fiber_ra < {b}")), timeout=600).read()
            if d[:len(HEAD)].decode("latin1").lower() == HEAD:
                L = [l for l in d.decode().splitlines()[1:] if l.strip()]; S = {i: [] for i in I}; [S[int(float(l.split(",")[1]) // STEP)].append(l) for l in L]
                for i in I: open(name(i) + ".part", "w").write("\n".join([HEAD] + S[i]) + "\n"); os.replace(name(i) + ".part", name(i))
                print(time.strftime("%H:%M:%S"), a, b, "rows", len(L), "bytes", len(d), flush=True); time.sleep(1); return 0
            m = str(d[230:420])
        except Exception as e: m = repr(e)[:200]
        print(time.strftime("%H:%M:%S"), "retry", a, k, m, flush=True); time.sleep(20)
    print("FAILED", a, flush=True); return 1
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); M = [i for i in range(int(360 / STEP)) if not os.path.exists(name(i))]; B = []
    for i in M: B[-1].append(i) if B and B[-1][-1] == i - 1 and len(B[-1]) < 5 else B.append([i])
    with cf.ThreadPoolExecutor(2) as ex: bad = sum(ex.map(block, B))
    F = sorted(glob.glob(os.path.join(OUT, "*.csv"))); n = 0; s = []
    for f in F: d = open(f, "rb").read(); n += sum(1 for l in d.splitlines()[1:] if l.strip()); s.append(f"{hashlib.sha256(d).hexdigest()}  {os.path.basename(f)}")
    print(f"slices {len(F)} of 180, failed {bad}, rows {n:,} of {WANT:,}", flush=True)
    if not bad and len(F) == 180 and n == WANT:
        open(os.path.join(sys.argv[1], "SHA256SUMS.txt"), "w").write("\n".join(s) + "\n"); open(os.path.join(sys.argv[1], "FETCH_LOG.md"), "w").write(f"# DESI DR1 galaxy redshifts, whole sky, z 0.012 to 0.175 (lane LDR3; download approved by Carl, 2026-12-22)\n\nEndpoint {URL} (ADQL, csv), table desi_dr1.zpix, kept as 180 slices of 2 degrees.\nQuery: SELECT {HEAD} WHERE {W} AND mean_fiber_ra >= a AND mean_fiber_ra < b\nRows {n:,}, equal to the count asked before the fetch. Sums in SHA256SUMS.txt. Nothing from this folder was run.\n"); open(os.path.join(sys.argv[1], "COMPLETE.txt"), "w").write(time.strftime("%Y-%m-%d %H:%M\n")); print("COMPLETE", flush=True)
