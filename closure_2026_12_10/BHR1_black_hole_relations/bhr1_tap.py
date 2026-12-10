"""BHR1 addendum A1: one restricted query to the ESA Gaia TAP (anonymous, one connection), saved OUTSIDE the repository.

  python3 -I bhr1_tap.py <name> <query_file> <out_dir> [async]

Writes <out_dir>/<name>.csv and appends a manifest record (endpoint, query, sha256, bytes, rows, UTC time) to
<out_dir>/manifest.jsonl. Aborts past 200 MB. Generic client name; no personal identifier is sent.
"""
import sys, json, hashlib, time, urllib.request, urllib.parse, urllib.error
from pathlib import Path

EP = "https://gea.esac.esa.int/tap-server/tap/sync"
CAP = 200 * 1024 * 1024
name, qf, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
q = qf.read_text()
body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode()
UA = {"User-Agent": "research-client/1.0"}
t0 = time.time()
buf = bytearray()
if len(sys.argv) > 4 and sys.argv[4] == "async":
    # async job (a sync query returned 408): create with PHASE=RUN, poll every 10 s up to 1 h, then read the result
    AEP = EP.replace("/sync", "/async")
    body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": q}).encode()
    class NoRedir(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, *a, **k): return None
    op = urllib.request.build_opener(NoRedir)
    try:
        r = op.open(urllib.request.Request(AEP, data=body, headers=UA), timeout=120); job = r.geturl()
    except urllib.error.HTTPError as e:
        if e.code not in (301, 302, 303): raise
        job = e.headers["Location"]
    EP = job
    for _ in range(360):
        ph = urllib.request.urlopen(urllib.request.Request(job + "/phase", headers=UA), timeout=60).read().decode().strip()
        if ph in ("COMPLETED", "ERROR", "ABORTED"): break
        time.sleep(10)
    if ph != "COMPLETED": sys.exit(f"ABORT: job phase {ph}")
    req = urllib.request.Request(job + "/results/result", headers=UA)
else:
    req = urllib.request.Request(EP, data=body, headers=UA)
with urllib.request.urlopen(req, timeout=600) as r:
    while True:
        b = r.read(1 << 20)
        if not b: break
        buf += b
        if len(buf) > CAP: sys.exit("ABORT: over 200 MB")
out.mkdir(parents=True, exist_ok=True)
(out / f"{name}.csv").write_bytes(bytes(buf))
rows = max(0, bytes(buf).count(b"\n") - 1)
rec = {"name": name, "endpoint": EP, "query": q, "sha256": hashlib.sha256(bytes(buf)).hexdigest(), "bytes": len(buf),
       "rows": rows, "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "seconds": round(time.time() - t0, 1)}
with open(out / "manifest.jsonl", "a") as f: f.write(json.dumps(rec) + "\n")
print(json.dumps({k: rec[k] for k in ("name", "bytes", "rows", "seconds")}))
