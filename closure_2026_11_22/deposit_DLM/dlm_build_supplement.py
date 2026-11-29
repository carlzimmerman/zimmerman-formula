#!/usr/bin/env python3
"""Build the supplement zip of the 2026-11-23 delivery-mechanism note (DLM) from the WORKING TREE (untracked: commit freeze until Gaia
DR4; the repository is not pushed). Every file's sha256 goes into the manifest; the publish script checks the zip and each
working-tree file against it. kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import hashlib, json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
LANES = ["closure_2026_11_22/" + d for d in ("SKE1_sink_switch_mutation_engine", "SKA1_action_term_mutation_engine",
         "SKV1_velocity_coupling_engine", "SKA2_stabiliser_scan", "FRW1_front_conversion_with_wall", "FTL1_front_tilt",
         "ICF1_inelastic_conversion_front", "PRF1_pay_or_reflect_front", "EEK1_energy_edge_key", "MLE1_mechanism_lensing",
         "MLE2_supply_envelope_lensing", "DLM1_delivery_mechanism_lean")]
DEPOSIT = ["closure_2026_11_22/" + f for f in ("SYN_mutation_engines_2026_11_22.md", "FORMAL_MECHANISM_2026_11_23.md",
           "MECHANISM_CANDIDATE_2026_11_23.md", "deposit_DLM/DLM_delivery_mechanism_2026.tex", "deposit_DLM/dlm_audit.py",
           "deposit_DLM/dlm_build_supplement.py", "deposit_DLM/dlm_zenodo_publish.py")]
EXCLUDE = set()
SKIP_DIRS = set()
ZIP = os.path.join(H, "DLM_delivery_mechanism_supplement_2026.zip")
MAN = os.path.join(H, "DLM_delivery_mechanism_supplement_manifest.json")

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
rows = []; HOMEPATH = []
with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
    for p in files:
        blob = open(os.path.join(REPO, p), "rb").read()
        if (b"/" + b"Users/") in blob:
            HOMEPATH.append(p); continue
        zi = zipfile.ZipInfo(p, date_time=(2026, 11, 23, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, blob)
        rows.append({"path": p, "bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest()})
blob = open(ZIP, "rb").read()
json.dump({"count": len(rows), "zip_bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest(), "files": rows},
          open(MAN, "w"), indent=1)
print(f"left out (home path inside, regenerable logs): {HOMEPATH}")
print(f"{len(rows)} files, {len(blob)/1e6:.2f} MB, sha256 {hashlib.sha256(blob).hexdigest()[:16]}")
