#!/usr/bin/env python3
"""The one small archive that goes with every corrected note: plan, rerun programs, their outputs, the maker and the audit. Same bytes each time it is built.
python3 -B wcn1_archive.py -> WCN1_reruns_2026.zip (built from the committed files; stops if one differs from its commit)"""
import glob, os, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
files = ["PLAN.md", "README_ARCHIVE.md", "wcn1_make.py", "wcn1_audit.py", "wcn1_rebuild.py", "rebuild.out"] + sorted(os.path.relpath(p, HERE) for e in ("py", "json", "out") for p in glob.glob(os.path.join(HERE, "reruns", "*." + e)))
with zipfile.ZipFile(os.path.join(HERE, "WCN1_reruns_2026.zip"), "w", zipfile.ZIP_DEFLATED) as z:
    for f in files:
        b = open(os.path.join(HERE, f), "rb").read(); c = subprocess.run(["git", "-C", ROOT, "show", "HEAD:" + os.path.relpath(os.path.join(HERE, f), ROOT)], capture_output=True).stdout
        if b != c: sys.exit(f"STOP: {f} is not committed as on disk")
        i = zipfile.ZipInfo("WCN1_reruns_2026/" + f, (2026, 12, 24, 0, 0, 0)); i.external_attr = 0o644 << 16; i.compress_type = zipfile.ZIP_DEFLATED; z.writestr(i, b)
print(len(files), "files", os.path.getsize(os.path.join(HERE, "WCN1_reruns_2026.zip")), "bytes")
