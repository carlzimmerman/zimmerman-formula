#!/usr/bin/env python3
"""Build LTP1's supplement zip from the LOCAL commit that froze the prediction (not the working tree, not origin).
Every file is read with `git show <commit>:<path>`, so the zip holds exactly the committed bytes. Writes the zip and a
manifest (per-file sha256, count, zip sha256, commit)."""
import hashlib, io, json, os, subprocess, sys, zipfile
COMMIT = "be013ea459"
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(H, "..", "..", ".."))
LANE = "closure_2026_11_19/LTP1_late_type_lensing_prediction"
ZIP = os.path.join(H, "LTP1_late_type_lensing_supplement_2026.zip"); MAN = os.path.join(H, "LTP1_supplement_manifest.json")
full = subprocess.run(["git", "-C", ROOT, "rev-parse", COMMIT], capture_output=True, text=True, check=True).stdout.strip()
paths = subprocess.run(["git", "-C", ROOT, "ls-tree", "-r", "--name-only", COMMIT, "--", LANE], capture_output=True, text=True, check=True).stdout.split()
rows = []; buf = io.BytesIO()
with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
    for p in sorted(paths):
        blob = subprocess.run(["git", "-C", ROOT, "show", f"{COMMIT}:{p}"], capture_output=True, check=True).stdout
        arc = "LTP1/" + p[len(LANE) + 1:]
        zi = zipfile.ZipInfo(arc, date_time=(2026, 11, 19, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, blob); rows.append({"path": p, "archive": arc, "sha256": hashlib.sha256(blob).hexdigest(), "bytes": len(blob)})
data = buf.getvalue(); open(ZIP, "wb").write(data)
json.dump({"commit": full, "lane": LANE, "count": len(rows), "zip_bytes": len(data), "sha256": hashlib.sha256(data).hexdigest(),
           "files": rows}, open(MAN, "w"), indent=1)
print(f"supplement: {len(rows)} files, {len(data)/1e3:.1f} kB, from commit {full[:10]}")
