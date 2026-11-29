#!/usr/bin/env python3
"""Build the supplement zip of the NOGO1 note (A No-Go for the Counted-Once Halo of a Conserved Cold Field, 2026-11-24,
version 1.1, a new version of 10.5281/zenodo.24504173; kit closure_2026_11_24/deposit_nogo1_v1_1, PREPARED, NOT PUBLISHED)
from the WORKING TREE (untracked: commit
freeze until Gaia DR4; the repository is not pushed). Modelled on elm_build_supplement.py (closure_2026_11_23/deposit_v1_3).
Contents: the NOGO1 lane folder in full (THEOREM.md, CRITERIA.md and CRITERIA_SHA256.txt, NOGO1.lean and NOGO1_MUTATE.lean,
compile logs, nogo1_check.py / .out / .json and its MUTATE outputs, run_commands.txt, the lane's NOTE_DRAFT.tex / .pdf and
tectonic.log, and its AMENDMENTS.md), the three lane folders added in version 1.1 (TDK1_tidal_keyed_stiffness,
MSE1_multistream_held_edge, KRR1_kids_large_radius_reread: criteria and hash, amendments, scripts, outputs, Lean files and
compile logs) and this kit's TeX, audit, build and publish scripts. Bulky regenerable arrays (.npz, .npy) are LEFT OUT and
listed in the manifest's "excluded" block (none in these folders at build time). Any file whose bytes carry a home path is LEFT OUT
and listed in the manifest's "excluded" block with its reason (none at build time of 2026-11-24). Every file's sha256 goes
into the manifest; the publish script checks the zip and each working-tree file against it. Lane details of the source
lanes are in the elimination note v1.3, DOI 10.5281/zenodo.24465082, and its supplement.
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import hashlib, json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
LANES = ["closure_2026_11_24/NOGO1_counted_once_halo_no_go", "closure_2026_11_24/TDK1_tidal_keyed_stiffness",
         "closure_2026_11_24/MSE1_multistream_held_edge", "closure_2026_11_24/KRR1_kids_large_radius_reread"]
KIT = "closure_2026_11_24/deposit_nogo1_v1_1"
DEPOSIT = [f"{KIT}/NOGO1_counted_once_halo_no_go_2026.tex", f"{KIT}/nogo1_note_audit.py", f"{KIT}/nogo1_build_supplement.py",
           f"{KIT}/nogo1_zenodo_publish.py"]
BULKY = (".npz", ".npy")
HOME_MARKS = (b"/" + b"Users/", b"/" + b"home/", b"C:" + b"\\Users")
ZIP = os.path.join(H, "NOGO1_counted_once_halo_no_go_supplement_2026.zip")
MAN = os.path.join(H, "NOGO1_counted_once_halo_no_go_supplement_manifest.json")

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
        if p.endswith(BULKY):
            excl.append({"path": p, "bytes": len(blob), "reason": "bulky regenerable array"})
            continue
        if any(mk in blob for mk in HOME_MARKS):
            if p in DEPOSIT:
                raise SystemExit(f"home path inside the kit file {p} -- fix it, do not leave it out")
            excl.append({"path": p, "bytes": len(blob), "reason": "carries a home path"})
            continue
        zi = zipfile.ZipInfo(p, date_time=(2026, 11, 24, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, blob)
        rows.append({"path": p, "bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest()})
blob = open(ZIP, "rb").read()
json.dump({"count": len(rows), "zip_bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest(), "files": rows,
           "excluded": excl, "excluded_note": "files of the lane folders whose bytes carry a home path, and bulky regenerable arrays (.npz, .npy), are left out, not edited"},
          open(MAN, "w"), indent=1)
for e in excl:
    print(f"excluded: {e['path']} ({e['bytes']} bytes; {e['reason']})")
print(f"excluded: {len(excl)} files")
print(f"{len(rows)} files, {len(blob)/1e6:.3f} MB, sha256 {hashlib.sha256(blob).hexdigest()[:16]}")
