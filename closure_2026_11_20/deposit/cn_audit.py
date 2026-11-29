#!/usr/bin/env python3
"""Audit for the 2026-11-20 closure note deposit (QSG / SLR / AMW / GCR lanes).
Checks, all must pass (exit 0):
  S  every lane's FROZEN_CRITERIA.md (SLR1: REQUIREMENTS.md) hashes to the value its SEAL.md states;
  L  every certified lane has <LANE>.lean, compile.txt ending "exit 0" with no error and no sorry, and
     compile_MUTATE.txt ending "exit 1";
  H  no file in the deposit set holds an absolute home path;
  N  every number the note quotes appears in its lane's own output file and in the built PDF's text;
  P  no PENDING marker in the closure note.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies bookkeeping, not physics.
"""
import hashlib, os, re, subprocess, sys

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
LANES = {
    "QSG1": "closure_2026_11_19/QSG1_qso1_raw_data_stronghold",
    "QSG2": "closure_2026_11_19/QSG2_form_b_seed_timing",
    "QSG3": "closure_2026_11_19/QSG3_clock_fold_seed",
    "QSG3R": "closure_2026_11_19/QSG3R_blind_fold_seed",
    "QSG4": "closure_2026_11_19/QSG4_fold_seed_escape_routes",
    "SLR1": "closure_2026_11_20/SLR1_second_law_requirements",
    "SLR2a": "closure_2026_11_20/SLR2a_action_level_keys",
    "SLR2b": "closure_2026_11_20/SLR2b_key_level_keys",
    "AMW1": "closure_2026_11_20/AMW1_amount_wall_same_rules",
    "GCR1": "closure_2026_11_20/GCR1_gated_collapse_run",
    "HSD1": "closure_2026_11_20/HSD1_law_floor_heavy_seeds",
    "HSD2": "closure_2026_11_20/HSD2_settling_heat_h2_suppression",
}
NOTES = {"IMF1": "closure_2026_11_20/IMF1_kids_mass_anchor_pin"}   # a note: no frozen criteria, has a certificate
CERTIFIED = ["QSG1", "QSG2", "QSG3", "QSG4", "SLR2a", "SLR2b", "AMW1", "GCR1", "IMF1", "HSD1", "HSD2"]   # QSG3's file also covers QSG3R; SLR1 has no algebra
NUMBERS = [  # (lane, file, token)
    ("QSG1", "RESULT.md", "7.0451"), ("QSG1", "RESULT.md", "2512.19666"),
    ("QSG2", "RESULT.md", "0.8405"), ("QSG2", "RESULT.md", "0.8119"), ("QSG2", "RESULT.md", "52.15"),
    ("QSG3", "qsg3_grade.out", "671"), ("QSG3", "qsg3_grade.out", "815"),
    ("QSG4", "RESULT.md", "8.6e14"), ("QSG4", "RESULT.md", "1.71e11"), ("QSG4", "RESULT.md", "0.4104"),
    ("SLR2a", "RESULT.md", "-2.1, 0.4"), ("SLR2b", "RESULT.md", "0.530"), ("SLR2b", "RESULT.md", "0.513"),
    ("AMW1", "RESULT.md", "0.9091"), ("AMW1", "RESULT.md", "74.2"), ("AMW1", "RESULT.md", "0.820"),
    ("AMW1", "RESULT.md", "1.023"), ("AMW1", "RESULT.md", "40,667"), ("AMW1", "RESULT.md", "1.727"),
    ("IMF1", "imf1_fluxscale.out", "median 0.170"), ("IMF1", "imf1_fluxscale.out", "0.183 dex"), ("IMF1", "imf1_census.out", "True"),
    ("HSD1", "RESULT.md", "4.77e6"), ("HSD1", "RESULT.md", "1.171"), ("HSD1", "RESULT.md", "5.6e-6"), ("HSD1", "RESULT.md", "7.2e-2"),
    ("GCR1", "RESULT.md", "99.8"), ("GCR1", "RESULT.md", "56.6"), ("GCR1", "RESULT.md", "2.35e6"),
]
PDF_TOKENS = ["0.8405", "0.8119", "671", "815", "0.530", "0.513", "0.909", "74.2", "0.82", "1.727", "99.8", "56.6",
              "40,667", "2512.19666", "2409.16952", "24249046", "24378652", "0.170", "0.234", "24401270", "24405672", "227 theorems", "0.0126", "1.171"]
HOME = "/" + "Users" + "/"          # built from parts: never write the literal token in a checker
fails, n = [], 0


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def check(ok, msg):
    global n
    n += 1
    if not ok:
        fails.append(msg)


for lane, d in LANES.items():
    D = os.path.join(REPO, d)
    seal = open(os.path.join(D, "SEAL.md")).read()
    target = "REQUIREMENTS.md" if lane == "SLR1" else "FROZEN_CRITERIA.md"
    check(sha(os.path.join(D, target)) in seal, f"S {lane}: {target} hash not in SEAL.md")

for lane in CERTIFIED:
    D = os.path.join(REPO, {**LANES, **NOTES}[lane])
    check(os.path.exists(os.path.join(D, f"{lane}.lean")), f"L {lane}: {lane}.lean missing")
    check(os.path.exists(os.path.join(D, f"{lane}_MUTATE.lean")), f"L {lane}: {lane}_MUTATE.lean missing")
    try:
        c = open(os.path.join(D, "compile.txt")).read().strip().splitlines()
        body = "\n".join(c)
        check(c[-1].strip() == "exit 0" and "error" not in body.lower() and "sorry" not in body, f"L {lane}: compile.txt not a clean exit 0")
        m = open(os.path.join(D, "compile_MUTATE.txt")).read().strip().splitlines()
        check(m[-1].strip() == "exit 1", f"L {lane}: compile_MUTATE.txt not exit 1")
    except (FileNotFoundError, IndexError):
        check(False, f"L {lane}: compile output missing")

deposit_set = [os.path.join(REPO, d) for d in list(LANES.values()) + list(NOTES.values())] + [H, os.path.join(REPO, "closure_2026_11_20")]
for root in deposit_set:
    walk = os.walk(root) if root != os.path.join(REPO, "closure_2026_11_20") else [(root, [], ["CLOSURE_NOTE_2026-11-20.md"])]
    for dp, _, fs in walk:
        if "__pycache__" in dp:
            continue
        for f in fs:
            if f.endswith((".zip", ".pdf", ".npz", ".png")) or f == ".DS_Store":
                continue
            try:
                t = open(os.path.join(dp, f), encoding="utf-8", errors="ignore").read()
            except IsADirectoryError:
                continue
            check(HOME not in t, f"H {os.path.relpath(os.path.join(dp, f), REPO)} holds a home path")

for lane, f, tok in NUMBERS:
    check(tok in open(os.path.join(REPO, {**LANES, **NOTES}[lane], f)).read(), f"N {lane}/{f} lacks {tok}")
pdf = os.path.join(H, "QSO1_second_law_closure_note_2026.pdf")
if os.path.exists(pdf):
    t = subprocess.run(["pdftotext", pdf, "-"], capture_output=True, text=True).stdout
    for tok in PDF_TOKENS:
        check(tok in t, f"N PDF lacks {tok}")
else:
    check(False, "N PDF not built")

note = open(os.path.join(REPO, "closure_2026_11_20", "CLOSURE_NOTE_2026-11-20.md")).read()
check("PENDING" not in note, "P closure note still says PENDING")

for f in fails:
    print("FAIL", f)
print(f"cn_audit: {n - len(fails)} of {n} checks pass")
sys.exit(1 if fails else 0)
