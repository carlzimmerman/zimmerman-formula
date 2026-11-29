#!/usr/bin/env python3
"""Build the NED note's supplement zip from the WORKING TREE (these lanes are untracked: the owner's commit freeze holds
until Gaia DR4, and the repository is not pushed). Adapted from closure_2026_11_20/deposit/cn_build_supplement.py.
Every file's sha256 goes into the manifest; the publish script checks the zip and each working-tree file against it.
Left out, and listed in the manifest: regenerable caches (__pycache__, .pyc, .DS_Store), any file over 20 MB (none at
the time of writing), the note's TeX (it carries the author line; the PDF is the deposit's first file), and the
lean_work scratch copies of the compile outputs (each is byte-identical to a lane's compile.txt / compile_MUTATE.txt).
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import hashlib, io, json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
DIRS = ["closure_2026_11_20/NED2_second_law_mutation_search", "closure_2026_11_20/NED3_native_layout_audit",
        "closure_2026_11_20/NED4_overdensity_reaudit", "closure_2026_11_20/NED5_formation_test"]
EXTRA = ["closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md",
         "closure_2026_11_20/SLR1_second_law_requirements/SEAL.md",
         "closure_2026_11_20/NED_deposit/ned_build_supplement.py", "closure_2026_11_20/NED_deposit/ned_audit.py",
         "closure_2026_11_20/NED_deposit/ned_zenodo_publish.py",
         "closure_2026_11_20/NED_deposit/lean_work/compile_one.sh", "closure_2026_11_20/NED_deposit/lean_work/make_twins.py",
         "closure_2026_11_20/NED_deposit/lean_work/twin_check.py"]
LIMIT = 20_000_000
ZIP = os.path.join(H, "ned_mutation_search_supplement_2026.zip")
MAN = os.path.join(H, "ned_mutation_search_supplement_manifest.json")

paths, left = [], []
for d in DIRS:
    for dp, dn, fs in os.walk(os.path.join(REPO, d)):
        for x in dn:
            if x == "__pycache__":
                left.append({"path": os.path.relpath(os.path.join(dp, x), REPO), "why": "regenerable cache"})
        dn[:] = sorted(x for x in dn if x != "__pycache__")
        for f in sorted(fs):
            p = os.path.relpath(os.path.join(dp, f), REPO)
            if f == ".DS_Store" or f.endswith(".pyc"):
                left.append({"path": p, "why": "regenerable cache"})
                continue
            if os.path.getsize(os.path.join(REPO, p)) > LIMIT:
                left.append({"path": p, "why": "over 20 MB", "bytes": os.path.getsize(os.path.join(REPO, p))})
                continue
            paths.append(p)
paths += EXTRA
left.append({"path": "closure_2026_11_20/NED_deposit/ned_mutation_search_note_2026.tex", "why": "carries the author line; the PDF is deposited"})
for f in sorted(os.listdir(os.path.join(H, "lean_work"))):
    if f.startswith("try_"):
        left.append({"path": f"closure_2026_11_20/NED_deposit/lean_work/{f}", "why": "scratch copy, byte-identical to a lane's compile output"})
rows, buf = [], io.BytesIO()
with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
    for p in paths:
        blob = open(os.path.join(REPO, p), "rb").read()
        zi = zipfile.ZipInfo("ned_mutation_search_supplement/" + p, date_time=(2026, 11, 20, 0, 0, 0))
        zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, blob)
        rows.append({"path": p, "sha256": hashlib.sha256(blob).hexdigest(), "bytes": len(blob)})
data = buf.getvalue()
open(ZIP, "wb").write(data)
json.dump({"source": "working tree (untracked lanes; repository not pushed)", "count": len(rows), "zip_bytes": len(data),
           "sha256": hashlib.sha256(data).hexdigest(), "left_out": left, "files": rows}, open(MAN, "w"), indent=1)
print(f"supplement: {len(rows)} files, {len(data)/1e6:.2f} MB, sha256 {hashlib.sha256(data).hexdigest()[:12]}; left out {len(left)}")
