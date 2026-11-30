#!/usr/bin/env python3
"""Build the supplement zip of the horizon-routes roundup note (Horizon, Entropic and Nonlocal Routes to a0, Checked, 2026-11-30, version 1.0; kit closure_2026_11_30/deposit_horizon_roundup) from the working tree. Copied from the
NEON07 kit's build script (closure_2026_11_29/deposit_neon07) with the lane and file names changed.
Contents: the four lane folders in full and this kit's TeX, audit, build and publish scripts. Any lane file whose bytes
carry a home path is LEFT OUT and listed in the manifest's "excluded" block. Every file's sha256 goes into the manifest;
the publish script checks the zip and each working-tree file against it.
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import hashlib, json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
LANES = ["closure_2026_11_30/HZN1_horizon_mechanisms_triage", "closure_2026_11_30/HZN2_covariant_eg_perturbations",
         "closure_2026_11_30/NLX1_nonlocal_metric_candidate", "closure_2026_11_30/KAP32_derive_the_four"]
DEPOSIT = ["closure_2026_11_30/deposit_horizon_roundup/HZR_horizon_routes_2026.tex",
           "closure_2026_11_30/deposit_horizon_roundup/hzr_note_audit.py", "closure_2026_11_30/deposit_horizon_roundup/hzr_build_supplement.py",
           "closure_2026_11_30/deposit_horizon_roundup/hzr_zenodo_publish.py"]
HOME_MARKS = (b"/" + b"Users/", b"/" + b"home/", b"C:" + b"\\Users")
ZIP = os.path.join(H, "HZR_horizon_routes_supplement_2026.zip")
MAN = os.path.join(H, "HZR_horizon_routes_supplement_manifest.json")

files = []
for lane in LANES:
    for root, dirs, fs in os.walk(os.path.join(REPO, lane)):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__")
        for f in sorted(fs):
            if f == ".DS_Store" or f.endswith(".pyc"):
                continue
            files.append(os.path.relpath(os.path.join(root, f), REPO))
files = sorted(set(files + DEPOSIT))
rows, excl = [], []
with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
    for p in files:
        blob = open(os.path.join(REPO, p), "rb").read()
        if any(mk in blob for mk in HOME_MARKS):
            if p in DEPOSIT:
                raise SystemExit(f"home path inside the kit file {p} -- fix it, do not leave it out")
            excl.append({"path": p, "bytes": len(blob), "reason": "carries a home path"})
            continue
        zi = zipfile.ZipInfo(p, date_time=(2026, 11, 30, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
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
