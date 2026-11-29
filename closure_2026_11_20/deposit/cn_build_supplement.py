#!/usr/bin/env python3
"""Build the closure-note supplement zip from the WORKING TREE (these lanes are untracked: the owner's commit freeze holds
until Gaia DR4, and the repository is not pushed). Every file's sha256 goes into the manifest; the publish script checks
the zip and each working-tree file against it, so the deposit is exactly what the manifest names.
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import hashlib, io, json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
DIRS = ["closure_2026_11_19/QSG1_qso1_raw_data_stronghold", "closure_2026_11_19/QSG2_form_b_seed_timing",
        "closure_2026_11_19/QSG3_clock_fold_seed", "closure_2026_11_19/QSG3R_blind_fold_seed",
        "closure_2026_11_19/QSG4_fold_seed_escape_routes", "closure_2026_11_20/SLR1_second_law_requirements",
        "closure_2026_11_20/SLR2a_action_level_keys", "closure_2026_11_20/SLR2b_key_level_keys",
        "closure_2026_11_20/AMW1_amount_wall_same_rules", "closure_2026_11_20/GCR1_gated_collapse_run",
        "closure_2026_11_20/IMF1_kids_mass_anchor_pin", "closure_2026_11_20/HSD1_law_floor_heavy_seeds",
        "closure_2026_11_20/HSD2_settling_heat_h2_suppression"]
EXTRA = ["closure_2026_11_20/CLOSURE_NOTE_2026-11-20.md", "closure_2026_11_20/deposit/QSO1_second_law_closure_note_2026.tex",
         "closure_2026_11_20/deposit/cn_audit.py", "closure_2026_11_20/deposit/cn_build_supplement.py",
         "closure_2026_11_20/deposit/cn_zenodo_publish.py"]
ZIP = os.path.join(H, "QSO1_second_law_supplement_2026.zip")
MAN = os.path.join(H, "QSO1_second_law_supplement_manifest.json")

paths = []
for d in DIRS:
    for dp, dn, fs in os.walk(os.path.join(REPO, d)):
        dn[:] = sorted(x for x in dn if x != "__pycache__")
        for f in sorted(fs):
            if f == ".DS_Store" or f.endswith(".pyc"):
                continue
            paths.append(os.path.relpath(os.path.join(dp, f), REPO))
paths += EXTRA
rows, buf = [], io.BytesIO()
with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
    for p in paths:
        blob = open(os.path.join(REPO, p), "rb").read()
        zi = zipfile.ZipInfo("closure_2026_11_20_supplement/" + p, date_time=(2026, 11, 20, 0, 0, 0))
        zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, blob)
        rows.append({"path": p, "sha256": hashlib.sha256(blob).hexdigest(), "bytes": len(blob)})
data = buf.getvalue()
open(ZIP, "wb").write(data)
json.dump({"source": "working tree (untracked lanes; repository not pushed)", "count": len(rows), "zip_bytes": len(data),
           "sha256": hashlib.sha256(data).hexdigest(), "files": rows}, open(MAN, "w"), indent=1)
print(f"supplement: {len(rows)} files, {len(data)/1e6:.2f} MB, sha256 {hashlib.sha256(data).hexdigest()[:12]}")
