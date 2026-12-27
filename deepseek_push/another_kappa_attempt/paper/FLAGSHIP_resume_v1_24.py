#!/usr/bin/env python3
"""Flagship v1.24: finish the deposit that FLAGSHIP_publish_v1_24.py began on 27 December 2026.

The kit made draft 25688914 (new version of 25673329) and loaded the PDF; the archive did not arrive, the kit's own comparison of
checksums stopped it, and nothing was published. This program goes on with the SAME draft and makes no second one.

  python3 -B FLAGSHIP_resume_v1_24.py --decision <committed decision file> --look       (reads the draft, changes nothing)
  python3 -B FLAGSHIP_resume_v1_24.py --decision <committed decision file> --publish

Every gate of the kit is run first, unchanged. It publishes only if the draft is unsubmitted, belongs to concept 25331605, and holds
exactly the two files of the decision file with equal checksums. Information only; adopts nothing."""
import datetime, importlib.util, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); DRAFT, CONCEPT = 25688914, "25331605"
def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
K = load("kit", os.path.join(HERE, "FLAGSHIP_publish_v1_24.py"))
modes = [m for m in ("--look", "--publish") if m in sys.argv]
if len(modes) != 1: sys.exit("say exactly one of --look / --publish")
meta, perm, n, _, pages = K.gates([a for a in sys.argv[1:] if a not in modes] + ["--publish"])   # the kit's gates; this call contacts nobody
text = open(os.path.join(K.ROOT, perm), encoding="utf-8").read()
files = [K.PDF, K.ZIP]; local = {os.path.basename(p): (K.md5(p), os.path.getsize(p)) for p in files}
if not all(v[0] in text for v in local.values()): sys.exit("the decision file names other checksums; nothing done")
H = load("zhelp", K.HELP); req, BASE = H.req, H.BASE; tok = H.token()
def look():
    s, d = req("GET", f"{BASE}/deposit/depositions/{DRAFT}", tok, tries=6)
    if s != 200: sys.exit(f"cannot read the draft [{s}]")
    return d, {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])}
d, got = look()
print("draft", d["id"], "state", d.get("state"), "submitted", d.get("submitted"), "concept", d.get("conceptrecid"), "files", got)
if d.get("submitted") or str(d.get("conceptrecid")) != CONCEPT: sys.exit("not the unsubmitted draft of this record; nothing done")
if not set(got) <= set(local): sys.exit("the draft holds a file that is not ours; nothing done")
if modes[0] == "--look": sys.exit(0)
for p in files:
    name = os.path.basename(p)
    for attempt in range(4):
        if got.get(name) == local[name]: break
        st, x = req("PUT", f"{d['links']['bucket']}/{name}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
        print(f"upload {name}: status {st}", "" if st in (200, 201) else str(x)[:200]); d, got = look()
if got != local: sys.exit(f"draft files {got} != local {local}; draft {DRAFT} left unpublished")
meta = dict(meta); meta["publication_date"] = datetime.date.today().isoformat()
st, x = req("PUT", f"{BASE}/deposit/depositions/{DRAFT}", tok, data={"metadata": meta}, tries=6)
if st not in (200, 201): sys.exit(f"metadata failed [{st}] {x}; draft {DRAFT} left unpublished")
st, pub = req("POST", f"{BASE}/deposit/depositions/{DRAFT}/actions/publish", tok, tries=1)
if st not in (200, 202): sys.exit(f"NOT published [{st}] {pub}; draft {DRAFT}")
_, after = look(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
print(f"PUBLISHED v1.24  DOI = {doi}  deposition {DRAFT}  read-back equal: {after == local}")
json.dump(dict(record="kappa-half flagship paper v1.24 (new version of 25673329)", deposition_id=DRAFT, doi=doi, previous=K.OLD_ID,
               conceptdoi=pub.get("conceptdoi"), decision=perm,
               files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
               how="draft made by FLAGSHIP_publish_v1_24.py, whose upload of the archive did not arrive; finished by FLAGSHIP_resume_v1_24.py",
               line="TVP completion kappa = 1/2 given TVP-1, TVP-T, TVP-3; frozen v3s kappa = 1/2 FITTED; footings never pooled."),
          open(K.RECEIPT, "w"), indent=1)
