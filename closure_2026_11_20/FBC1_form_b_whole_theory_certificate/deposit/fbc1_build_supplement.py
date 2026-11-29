#!/usr/bin/env python3
"""Build the FBC1 supplement zip from the WORKING TREE (the folder is untracked: the owner's commit freeze holds until
Gaia DR4, and the repository is not pushed). Every file's sha256 goes into the manifest; the publish script checks the
zip and each working-tree file against it, so the deposit is exactly what the manifest names.
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import hashlib, io, json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", "..", ".."))
D = "closure_2026_11_20/FBC1_form_b_whole_theory_certificate"
FILES = [D + "/" + n for n in (
    "RESULT.md", "FBC1.lean", "FBC1_MUTATE.lean", "FBC1_AXIOMS.lean", "compile.txt", "compile_MUTATE.txt",
    "compile_AXIOMS.txt", "fbc1_build.py", "fbc1_audit.py", "fbc1_mutants.json", "run_compile.sh",
    "recompile_existing.sh", "existing_certificates.txt", "existing_certificates_recompile.txt",
    "deposit/REPRODUCE.md", "deposit/FBC1_form_b_lean_certificate_2026.tex", "deposit/fbc1_note_audit.py",
    "deposit/fbc1_build_supplement.py", "deposit/fbc1_zenodo_publish.py", "deposit/fbc1_zenodo_readback.py")]
ZIP = os.path.join(H, "FBC1_form_b_lean_certificate_supplement_2026.zip")
MAN = os.path.join(H, "FBC1_form_b_lean_certificate_supplement_manifest.json")

rows, buf = [], io.BytesIO()
with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
    for p in FILES:
        blob = open(os.path.join(REPO, p), "rb").read()
        zi = zipfile.ZipInfo("FBC1_form_b_lean_certificate_supplement/" + p, date_time=(2026, 11, 20, 0, 0, 0))
        zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, blob)
        rows.append({"path": p, "sha256": hashlib.sha256(blob).hexdigest(), "bytes": len(blob)})
data = buf.getvalue()
open(ZIP, "wb").write(data)
json.dump({"source": "working tree (untracked folder; repository not pushed)", "count": len(rows), "zip_bytes": len(data),
           "sha256": hashlib.sha256(data).hexdigest(), "files": rows}, open(MAN, "w"), indent=1)
print(f"supplement: {len(rows)} files, {len(data)/1e6:.2f} MB, sha256 {hashlib.sha256(data).hexdigest()[:12]}")
