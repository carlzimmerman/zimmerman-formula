"""WCP2: 30 pilot galaxies WCP1 did not use, drawn at random (seed 2712) before any of their cubes is fetched; then the fetch. python3 -B wcp2_list.py list | fetch"""
import os, sys, csv, glob, json, hashlib, urllib.parse, urllib.request, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(H, "..", "..", "_external_data"); W = os.path.join(X, "..", "..", "_external_data", "wallaby_dr2"); U = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/"
if sys.argv[1] == "list":
    q = "SELECT a.uri, a.contentLength FROM caom2.Observation o JOIN caom2.Plane p ON o.obsID=p.obsID JOIN caom2.Artifact a ON p.planeID=a.planeID WHERE o.collection='WALLABY' AND a.uri LIKE '%_cube.fits'"
    t = urllib.request.urlopen(urllib.request.Request(U + "argus/sync", data=urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode(), headers={"User-Agent": "python-urllib"}), timeout=120).read().decode(); A = {}
    for r in csv.DictReader(t.splitlines()): A[r["uri"].split("/")[-1]] = (r["uri"], int(float(r["contentLength"] or 0)))
    used = {os.path.basename(p)[8:22] for p in glob.glob(os.path.join(X, "swi3", "wallaby", "*_cube.fits"))}; P = {}
    for r in csv.DictReader(open(os.path.join(W, "wallaby_dr2_kinematic_catalogue.csv"))):
        n = r["name"].split()[1]; f = "WALLABY_%s_%s_cube.fits" % (n, r["team_release"].replace(" ", "_"))
        if n not in used and "High" not in f and r["QFlag_model"][:1] in "01" and 30 <= float(r["Inc_model"]) <= 85 and len(r["Rad"].split(",")) >= 5 and f in A and A[f][1] < 5e6: P[n] = A[f]
    k = sorted(P); s = sorted(np.random.default_rng(2712).choice(k, 30, replace=False)); csv.writer(open(os.path.join(H, "wcp2_list.csv"), "w")).writerows([["name", "uri", "bytes"]] + [[n, *P[n]] for n in s]); print("open to the draw %d, drawn %d, %.1f MB" % (len(k), len(s), sum(P[n][1] for n in s) / 1e6))
else:
    D = os.path.join(X, "wcp2"); os.makedirs(D, exist_ok=True); tot = 0
    for r in csv.DictReader(open(os.path.join(H, "wcp2_list.csv"))):
        p = os.path.join(D, r["uri"].split("/")[-1])
        if not os.path.exists(p):
            b = urllib.request.urlopen(urllib.request.Request(U + "raven/files/" + r["uri"], headers={"User-Agent": "python-urllib"}), timeout=120).read(); assert len(b) == int(r["bytes"]) and b[:6] == b"SIMPLE", (r["name"], len(b)); open(p, "wb").write(b)
        tot += os.path.getsize(p)
    print("on disk %d files, %.1f MB" % (len(glob.glob(D + "/*.fits")), tot / 1e6))
