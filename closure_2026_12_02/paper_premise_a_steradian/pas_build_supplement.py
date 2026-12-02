#!/usr/bin/env python3
"""Build the supplement zip of PAS v1.0 ("Premise A Is a Unit", 2026-12-02; kit closure_2026_12_02/paper_premise_a_steradian)
from the working tree. Copied from the kappa-branch closure kit's build script (closure_2026_11_30/deposit_kappa_branch_closure/
kbc_build_supplement.py) with the lane and file names changed. Contents: the six lane folders in full (PEV1, CUB1, ISO1, STR1,
ANU1, LSR1) and this kit's TeX, Lean re-run log, audit and its outputs, build and publish scripts. Any lane file whose bytes
carry a home path is LEFT OUT and listed in the manifest's "excluded" block.
kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing."""
import hashlib, json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
LANES = ["closure_2026_12_01/PEV1_pi_even_coupling_reason", "closure_2026_12_01/CUB1_cube_selection_principle",
         "closure_2026_12_01/ISO1_isotropic_c2_over_2l", "closure_2026_12_01/STR1_per_steradian_reason",
         "closure_2026_12_01/ANU1_physical_angle_unit", "closure_2026_12_02/LSR1_local_steradian_law"]
K = "closure_2026_12_02/paper_premise_a_steradian/"
DEPOSIT = [K + "PAS_premise_a_is_a_unit_2026_v1_0.tex", K + "lean_rerun.txt", K + "pas_note_audit.py",
           K + "pas_note_audit.out", K + "pas_note_audit_MUTATE.out", K + "pas_note_audit_MUTATE_TEX.out",
           K + "pas_build_supplement.py", K + "pas_zenodo_publish.py"]
RECORD = []
HOME_MARKS = (b"/" + b"Users/", b"/" + b"home/", b"C:" + b"\\Users")
ZIP = os.path.join(H, "PAS_premise_a_is_a_unit_supplement_2026_v1_0.zip")
MAN = os.path.join(H, "PAS_premise_a_is_a_unit_supplement_manifest_v1_0.json")

files = []
for lane in LANES:
    for root, dirs, fs in os.walk(os.path.join(REPO, lane)):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__")
        for f in sorted(fs):
            if f == ".DS_Store" or f.endswith(".pyc"):
                continue
            files.append(os.path.relpath(os.path.join(root, f), REPO))
files = sorted(set(files + DEPOSIT + RECORD))
rows, excl = [], []
with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
    for p in files:
        blob = open(os.path.join(REPO, p), "rb").read()
        if any(mk in blob for mk in HOME_MARKS):
            if p in DEPOSIT:
                raise SystemExit(f"home path inside the kit file {p} -- fix it, do not leave it out")
            excl.append({"path": p, "bytes": len(blob), "reason": "carries a home path"})
            continue
        zi = zipfile.ZipInfo(p, date_time=(2026, 12, 2, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, blob)
        rows.append({"path": p, "bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest()})
blob = open(ZIP, "rb").read()
json.dump({"count": len(rows), "zip_bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest(), "files": rows,
           "excluded": excl, "excluded_note": "files of the lane folder whose bytes carry a home path are left out, not edited"},
          open(MAN, "w"), indent=1)
for e in excl:
    print(f"excluded: {e['path']} ({e['bytes']} bytes; {e['reason']})")
print(f"excluded: {len(excl)} files")
print(f"{len(rows)} files, {len(blob)/1e6:.3f} MB, sha256 {hashlib.sha256(blob).hexdigest()[:16]}")
