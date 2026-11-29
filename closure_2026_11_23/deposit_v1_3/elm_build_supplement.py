#!/usr/bin/env python3
"""Build the supplement zip of the 2026-11-21 elimination note, version 1.3 (2026-11-23, folder
closure_2026_11_23/deposit_v1_3; v1.3 adds HRE1, HRE2, NDT1, MDF1, PMX1, SHK4 and DEC1 (closure_2026_11_23), each folder in full: no file of them
carries a home path and none is bulky, PMX1's and SHK4's saved run states being 0.2-0.6 MB a folder. Earlier history: v1.2 (2026-11-22; v1.1 added GLR1 and its Lean
certificate, and CLA2 without its runs/ folder; v1.2 adds RAD1, STP1, DSW1, SHK1, SHK2 and DTR1, without SHK2's
runs/*.npz state files and DTR1's home-path first-attempt log; SHK3, the heat-free held phase, was added to the v1.2
kit with its saved run states, 3.4 MB, none left out) from the WORKING TREE (untracked: commit freeze until Gaia
DR4; the repository is not pushed). Every file's sha256 goes into the manifest; the publish script checks the zip and each
working-tree file against it. kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import hashlib, json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
LANES = ["closure_2026_11_21/SCR1_black_hole_bookkeeping_dwarf_checks", "closure_2026_11_21/RRG1_rearrangement_budget",
         "closure_2026_11_21/CSK1_caustic_count_key", "closure_2026_11_21/JNC1_which_junction",
         "closure_2026_11_21/CPF1_clock_past_the_fold", "closure_2026_11_21/HYF1_hybrid_junction_forest",
         "closure_2026_11_21/GLR1_held_charge_gas_loss_response", "closure_2026_11_21/CLA2_clumpy_assembly_clean",
         "closure_2026_11_22/RAD1_slow_sink_window", "closure_2026_11_22/STP1_stopping_term",
         "closure_2026_11_22/DSW1_dynamical_switch", "closure_2026_11_22/SHK1_shock_heat_pays_switch",
         "closure_2026_11_22/SHK2_shock_plus_cooling", "closure_2026_11_22/SHK3_heat_free_held_phase",
         "closure_2026_11_22/DTR1_dwarf_truncation_sparc",
         "closure_2026_11_22/HRE1_held_region_edge", "closure_2026_11_22/HRE2_falling_edge_dynamics",
         "closure_2026_11_22/NDT1_negative_dust_tail", "closure_2026_11_22/MDF1_mass_defect_payment",
         "closure_2026_11_22/PMX1_phase_mixed_held_halo", "closure_2026_11_22/SHK4_interpenetrating_phases",
         "closure_2026_11_23/DEC1_decouple_phantom_from_charge",
         "closure_2026_11_23/deposit_v1_3/lean"]
DEPOSIT = ["closure_2026_11_23/deposit_v1_3/ELM_halo_mechanism_elimination_2026.tex",
           "closure_2026_11_23/deposit_v1_3/elm_note_audit.py", "closure_2026_11_23/deposit_v1_3/elm_build_supplement.py",
           "closure_2026_11_23/deposit_v1_3/elm_zenodo_publish.py"]
# GLR1's two grader stdout logs equal glr1_grade.out / glr1_grade_MUTATE.out plus numpy RuntimeWarning lines that carry
# the home path; they are left out (the .out files are in) rather than edited.
EXCLUDE = {"closure_2026_11_21/GLR1_held_charge_gas_loss_response/run_grade_main.txt",
           "closure_2026_11_21/GLR1_held_charge_gas_loss_response/run_grade_MUTATE.txt",
           # DTR1's crashed first attempt: its traceback carries the home path (its KA numbers are quoted in AMENDMENTS.md).
           "closure_2026_11_22/DTR1_dwarf_truncation_sparc/run_dtr1_first_attempt.txt"}
# SHK2's runs/*.npz (saved fluid states, 18 MB) are left out; the run summaries runs/*.json are kept, and shk2_runall.py
# regenerates the states (cells stopped by the 240 s cap depend on machine load).
SKIP_GLOBS = [("closure_2026_11_22/SHK2_shock_plus_cooling/runs", ".npz")]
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
            if any(os.path.relpath(root, REPO) == d and f.endswith(ext) for d, ext in SKIP_GLOBS):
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
        zi = zipfile.ZipInfo(p, date_time=(2026, 11, 23, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, blob)
        rows.append({"path": p, "bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest()})
blob = open(ZIP, "rb").read()
# every lane file left out (SKIP_DIRS, SKIP_GLOBS, EXCLUDE), listed in the manifest
allf = set()
for lane in LANES:
    for root, dirs, fs in os.walk(os.path.join(REPO, lane)):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        allf |= {os.path.relpath(os.path.join(root, f), REPO) for f in fs if f != ".DS_Store" and not f.endswith(".pyc")}
left = sorted(allf - set(files))
excl = {}
for p in left:
    key = next((d + "/" for d in SKIP_DIRS if p.startswith(d + "/")), None) or next(
        (d + "/*" + e for d, e in SKIP_GLOBS if os.path.dirname(p) == d and p.endswith(e)), None) or p
    n, b = excl.get(key, (0, 0)); excl[key] = (n + 1, b + os.path.getsize(os.path.join(REPO, p)))
json.dump({"count": len(rows), "zip_bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest(), "files": rows,
           "excluded": [{"path": k, "files": n, "bytes": b} for k, (n, b) in sorted(excl.items())]},
          open(MAN, "w"), indent=1)
for k, (n, b) in sorted(excl.items()):
    print(f"excluded: {k} ({n} files, {b/1e6:.2f} MB)")
print(f"{len(rows)} files, {len(blob)/1e6:.2f} MB, sha256 {hashlib.sha256(blob).hexdigest()[:16]}")
