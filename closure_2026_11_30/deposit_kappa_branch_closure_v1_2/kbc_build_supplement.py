#!/usr/bin/env python3
"""Build the supplement zip of the kappa-branch closure note (The kappa = 1/2 Branch, Closed as a Boundary, 2026-12-01,
version 1.2; kit closure_2026_11_30/deposit_kappa_branch_closure_v1_2) from the working tree. Copied from the version 1.1
kit's build script (closure_2026_11_30/deposit_kappa_branch_closure_v1_1/kbc_build_supplement.py) with the lane and file names changed.
Contents: the ten lane folders in full (KPE1, D4F1, SGL1, PID1, QLR1, ELM1, KAP32, HZN1, HZN2, NLX1;
HZN2's git-ignored run logs included from the working tree), the record's k05 files and this kit's TeX,
Lean re-run log, audit, build and publish scripts. Any lane file whose bytes carry a home path is LEFT OUT and listed in
the manifest's "excluded" block. Every file's sha256 goes into the manifest; the publish script checks the zip and each
working-tree file against it.
kappa = 1/2 and 5.41 FITTED; the theory is not closed (this closes the kappa branch only). Adopts nothing."""
import hashlib, json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
LANES = ["closure_2026_11_30/KPE1_kappa_premise_engine", "closure_2026_11_30/D4F1_why_four_dimensions",
         "closure_2026_11_30/SGL1_surface_gravity_at_L", "closure_2026_12_01/PID1_premise_A_pi_degree",
         "closure_2026_12_01/QLR1_quantum_loop_route", "closure_2026_12_01/ELM1_elimination_to_kappa",
         "closure_2026_11_30/KAP32_derive_the_four", "closure_2026_11_30/HZN1_horizon_mechanisms_triage",
         "closure_2026_11_30/HZN2_covariant_eg_perturbations", "closure_2026_11_30/NLX1_nonlocal_metric_candidate"]
K = "closure_2026_11_30/deposit_kappa_branch_closure_v1_2/"
DEPOSIT = [K + "KBC_kappa_branch_closure_2026_v1_2.tex", K + "lean_rerun.txt", K + "kbc_note_audit.py",
           K + "kbc_build_supplement.py", K + "kbc_zenodo_publish.py"]
RECORD = ["kappa_closure/k05_is_32pi_special.py", "kappa_closure/k05_is_32pi_special.out",
          "kappa_closure/k05_is_32pi_special_results.json", "kappa_closure/k05_is_32pi_special_MUTATE.out",
          "kappa_closure/k05_is_32pi_special_MUTATE_results.json"]
HOME_MARKS = (b"/" + b"Users/", b"/" + b"home/", b"C:" + b"\\Users")
ZIP = os.path.join(H, "KBC_kappa_branch_closure_supplement_2026_v1_2.zip")
MAN = os.path.join(H, "KBC_kappa_branch_closure_supplement_manifest_v1_2.json")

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
        zi = zipfile.ZipInfo(p, date_time=(2026, 12, 1, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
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
