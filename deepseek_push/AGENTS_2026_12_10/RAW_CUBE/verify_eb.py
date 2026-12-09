#!/usr/bin/env python3
"""Verify one downloaded EB against the NRAO stage's SHA1SUMS and add SHA-256 lines for any
file not yet in checksums.sha256. Usage: python3 verify_eb.py <eb> <stage_url>"""
import hashlib, os, sys, requests
HERE = os.path.dirname(os.path.abspath(__file__))
eb, stage = sys.argv[1], sys.argv[2].rstrip("/") + "/"
txt = requests.get(stage + "SHA1SUMS", timeout=300).text
root = os.path.join(HERE, "raw", eb)
msdir = [d for d in os.listdir(root) if d.endswith(".ms")][0]
have = set(l.split()[1] for l in open(os.path.join(HERE, "checksums.sha256")) if l.strip())
ok = bad = miss = 0
new = []
for line in txt.splitlines():
    p = line.split()
    if len(p) < 2 or ".ms/" not in p[-1]:
        continue
    rel = p[-1].split(".ms/", 1)[1]
    fp = os.path.join(root, msdir, rel)
    if not os.path.exists(fp):
        miss += 1; print("MISSING", fp); continue
    h1, h2 = hashlib.sha1(), hashlib.sha256()
    with open(fp, "rb") as f:
        for c in iter(lambda: f.read(1 << 22), b""):
            h1.update(c); h2.update(c)
    if h1.hexdigest() == p[0]:
        ok += 1
    else:
        bad += 1; print("SHA1 MISMATCH", fp)
    relp = os.path.relpath(fp, HERE)
    if relp not in have:
        new.append(f"{h2.hexdigest()}  {relp}\n")
with open(os.path.join(HERE, "checksums.sha256"), "a") as f:
    f.writelines(new)
print(f"[{eb}] SHA1SUMS ok={ok} bad={bad} missing={miss}; sha256 lines added {len(new)}")
