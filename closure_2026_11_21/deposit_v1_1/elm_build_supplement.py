#!/usr/bin/env python3
"""Build the supplement zip of the 2026-11-21 elimination note, version 1.1 (2026-11-22; adds GLR1 and its Lean certificate, and CLA2 without its runs/ folder) from the WORKING TREE (untracked: commit freeze until Gaia
DR4; the repository is not pushed). Every file's sha256 goes into the manifest; the publish script checks the zip and each
working-tree file against it. kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import hashlib, json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
LANES = ["closure_2026_11_21/SCR1_black_hole_bookkeeping_dwarf_checks", "closure_2026_11_21/RRG1_rearrangement_budget",
         "closure_2026_11_21/CSK1_caustic_count_key", "closure_2026_11_21/JNC1_which_junction",
         "closure_2026_11_21/CPF1_clock_past_the_fold", "closure_2026_11_21/HYF1_hybrid_junction_forest",
         "closure_2026_11_21/GLR1_held_charge_gas_loss_response", "closure_2026_11_21/CLA2_clumpy_assembly_clean",
         "closure_2026_11_21/deposit_v1_1/lean"]
DEPOSIT = ["closure_2026_11_21/deposit_v1_1/ELM_halo_mechanism_elimination_2026.tex",
           "closure_2026_11_21/deposit_v1_1/elm_note_audit.py", "closure_2026_11_21/deposit_v1_1/elm_build_supplement.py",
           "closure_2026_11_21/deposit_v1_1/elm_zenodo_publish.py"]
# GLR1's two grader stdout logs equal glr1_grade.out / glr1_grade_MUTATE.out plus numpy RuntimeWarning lines that carry
# the home path; they are left out (the .out files are in) rather than edited.
EXCLUDE = {"closure_2026_11_21/GLR1_held_charge_gas_loss_response/run_grade_main.txt",
           "closure_2026_11_21/GLR1_held_charge_gas_loss_response/run_grade_MUTATE.txt"}
# CLA2's runs/ folder (N-body snapshots, 101 MB) is left out: cla2_nbody.py (driven by cla2_drive.py) regenerates it.
SKIP_DIRS = {"closure_2026_11_21/CLA2_clumpy_assembly_clean/runs"}
ZIP = os.path.join(H, "ELM_halo_mechanism_elimination_supplement_2026.zip")
MAN = os.path.join(H, "ELM_halo_mechanism_elimination_supplement_manifest.json")

files = []
for lane in LANES:
    for root, dirs, fs in os.walk(os.path.join(REPO, lane)):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__"
                         and os.path.relpath(os.path.join(root, d), REPO) not in SKIP_DIRS)
        for f in sorted(fs):
            if f == ".DS_Store" or f.endswith(".pyc"):
                continue
            files.append(os.path.relpath(os.path.join(root, f), REPO))
files += DEPOSIT
files = sorted(set(files) - EXCLUDE)
rows = []
with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
    for p in files:
        blob = open(os.path.join(REPO, p), "rb").read()
        if (b"/" + b"Users/") in blob:
            raise SystemExit(f"home path inside {p}")
        zi = zipfile.ZipInfo(p, date_time=(2026, 11, 22, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, blob)
        rows.append({"path": p, "bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest()})
blob = open(ZIP, "rb").read()
json.dump({"count": len(rows), "zip_bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest(), "files": rows},
          open(MAN, "w"), indent=1)
print(f"{len(rows)} files, {len(blob)/1e6:.2f} MB, sha256 {hashlib.sha256(blob).hexdigest()[:16]}")
