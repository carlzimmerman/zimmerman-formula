#!/usr/bin/env python3
"""DR4RES1 build: assembles the Gaia DR4 results deposit from the files on disk at build time.

  python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_build.py [--dry-run-partial]
        [--branch-out F] [--stopped-out F] [--vet1-out F]      (captures passed through to the ledger filler)

Steps, in order (all offline; sockets disabled here, the LaTeX and Lean tools run under a network-deny sandbox):
  1. Every file of DR4RES1_required.json must exist. If one is missing the build REFUSES (exit 3) and writes nothing,
     unless --dry-run-partial is given: then it lists what is missing and marks the build PARTIAL in the manifest, on
     the paper's first page and in the Zenodo title.
  2. DR4LED1's ledger_fill.py, read-only on the release folder, writes the ledger into ledger/ here.
  3. DR4RES1_generate.py writes the paper source, the Lean certificate and its twin, the Zenodo metadata and the facts
     file from the files on disk (no number typed into the kit).
  4. tectonic (cached resources only) compiles the PDF; Lean (lake env lean in fable_independent_2026/lean_2026)
     compiles the certificate (must exit 0) and the twin (must fail).
  5. The sha256 of every DR4 data product the results rest on (archive extract chunks, proper-motion files, catalogue,
     cones when they exist) is recorded, and checked against the file when the file is on this machine.
  6. The archive DR4RES1_archive_2026.zip and DR4RES1_archive_manifest.json (every member with sha256, size and whether
     it equals the committed copy at HEAD) are written.
Last line of DR4RES1_build.out: BUILD: FINAL, BUILD: PARTIAL (...) or BUILD: FAILED (...).
Never publishes; never reads a token. Read-only outside this folder. Runs at low priority (nice 15).
kappa = 1/2 FITTED; footings never pooled; a Newton-side result is "survives", never "confirmed".
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("DR4RES1: network disabled")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import argparse, datetime, glob, hashlib, io, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
REQ = json.load(open(os.path.join(HERE, "DR4RES1_required.json")))
REL = REQ["release_dir"]
MW = REL + "/milky_way"
TEX = "DR4RES1_gaia_dr4_results_2026.tex"
PDF = TEX[:-4] + ".pdf"
ZIP = "DR4RES1_archive_2026.zip"
MAN = "DR4RES1_archive_manifest.json"
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
NICE = ["nice", "-n", "15"]
HOME = os.path.expanduser("~")
LOG = []

# archive members: whole lane folders (filtered) and named files
LANES = ["closure_2026_12_02/DR4TL1_master_task_list", "closure_2026_12_02/DR4LED1_result_ledger",
         "closure_2026_12_02/DR4G1A_g1_blind_audit", "closure_2026_12_02/DR4LIT1_release_literature_scan",
         "closure_2026_12_02/DR4MWA_milky_way_path_audit", "closure_2026_12_02/DR4WBA_wide_binary_chain_audit",
         "closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction", "closure_2026_12_02/DR4FRZ_freeze_proof",
         "closure_2026_12_02/DR4MWV1_milky_way_blind_rerun", "closure_2026_12_02/DR4BLK1_bulk_transport",
         "closure_2026_12_02/DR4PAR1_parallel_execution", "closure_2026_12_02/DR4BASE1_base_composition",
         "closure_2026_12_02/DR4HIS1_every_prediction_tested", "closure_2026_12_01/VET1_dr4_information_vetoes",
         "closure_2026_12_01/SPM1_sb1_dr4_pm_fetch", "closure_2026_12_01/SMF1_sb1_mwb1_measurement_file", REL]
FILES = ["closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json", "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.out",
         "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py", "closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md",
         "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py", "closure_2026_11_24/MWB1_milky_way_dr4_scorer/FROZEN_CRITERIA.md",
         "closure_2026_11_24/MWB1_milky_way_dr4_scorer/AMENDMENT_A1.md",
         "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py", "closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md",
         "dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py", "dr4_push_2026_11_05/DP3_release_day/dr4_release_day.sh",
         "dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md", "dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md",
         "dr4_push_2026_11_05/DP3_release_day/FROZEN_CRITERIA.md", "dr4_push_2026_11_05/DP5_dr4_fetchers/DEPARTURES.md",
         "dr4_push_2026_11_05/DP9_gaia_login_hook/README.md", "dr4_push_2026_11_05/DP10_cone_missing_check/README.md",
         "campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json",
         "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md",
         "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-25_DR4_SELF_BUILT_CURVE.md",
         # version 2.0: the post hoc lanes the note reads (their result files and criteria; read only)
         "closure_2026_12_02/DR4AN1_split_direction_null/RESULT.md", "closure_2026_12_02/DR4AN1_split_direction_null/FROZEN_CRITERIA.md",
         "closure_2026_12_03/ARA5_dr4_shape_test/RESULT.md", "closure_2026_12_03/ARA5_dr4_shape_test/FROZEN_CRITERIA.md",
         "closure_2026_12_03/ARA5_dr4_shape_test/ara5.json",
         "closure_2026_12_03/AST1_astra_ideas_against_dr4/RESULT.md", "closure_2026_12_03/AST1_astra_ideas_against_dr4/FROZEN_CRITERIA.md",
         "closure_2026_12_03/DR4NZ1_noise_inflation/RESULT.md", "closure_2026_12_03/DR4NZ1_noise_inflation/FROZEN_CRITERIA.md",
         "closure_2026_12_02/DR4SF1_needed_pairs_route/DEPARTURES.md", "closure_2026_12_03/DR4NZ1_noise_inflation/nz1_results.json",
         "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/RESULT.md", "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/FROZEN_CRITERIA.md",
         "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/hc1_results.json",
         "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/hc1_crosstab.out"] + \
        sorted(os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02*.md")))
TEXT_EXT = (".md", ".out", ".json", ".txt", ".py", ".sh", ".adql", ".lean", ".tex", ".log", ".toml")
DATA_EXT = (".csv", ".fits", ".npz", ".parquet", ".fits.gz", ".html", ".xml", ".pdf", ".zip")
SKIP_NAMES = ("LEDGER_DR3_DRY_RUN_NON_SCORING", "__pycache__", ".DS_Store", "early_note_REHEARSAL_DR3_NOT_A_RESULT")
SKIP_DIRS = ("/datamodel", "/docs", "/__pycache__", "/cache")
MAX_BYTES = 8_000_000
KIT_OUT = (ZIP, MAN, PDF, "DR4RES1_build.out", "DR4RES1_audit.out", "DR4RES1_audit_MUTATE.out")


def P(*a):
    s = " ".join(str(x) for x in a)
    s = s.replace(ROOT + "/", "").replace(ROOT, ".").replace(HOME, "<home>")
    LOG.append(s)
    print(s, flush=True)


def finish(word, code):
    P(word)
    open(os.path.join(HERE, "DR4RES1_build.out"), "w").write("\n".join(LOG) + "\n")
    sys.exit(code)


def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def scrub_file(path):
    t = open(path, encoding="utf-8", errors="replace").read()
    t = t.replace(ROOT + "/", "").replace(ROOT, ".").replace(HOME, "<home>")
    open(path, "w", encoding="utf-8").write(t)


def git_blob_at_head(rel):
    r = subprocess.run(["git", "-C", ROOT, "rev-parse", "--verify", "-q", "HEAD:" + rel], capture_output=True, text=True)
    return r.stdout.strip() or None


def git_blob_of(data):
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def missing_required():
    out = []
    for r in REQ["required"]:
        w = r.get("when")
        if w:
            wf = os.path.join(ROOT, w["file"])
            if not (os.path.isfile(wf) and open(wf, errors="replace").read().startswith(w["starts_with"])):
                continue
        if not os.path.isfile(os.path.join(ROOT, r["path"])):
            out.append(dict(path=r["path"], group=r["group"], why=r["why"]))
    return out


HOME_RE = re.compile(rb"/(?:Users|home)/[A-Za-z0-9._-]+")
EMAIL_RE = re.compile(rb"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z0-9.-]*[A-Za-z]{2,}")
TOKEN_RE = re.compile(rb"(?<![A-Za-z0-9])(?=[A-Za-z0-9]*[A-Z])(?=[A-Za-z0-9]*[a-z])(?=[A-Za-z0-9]*[0-9])[A-Za-z0-9]{30,}(?![A-Za-z0-9])")


def member_problem(rel, data):
    if HOME_RE.search(data) or HOME.encode() in data:
        return "holds a home-directory path"
    m = EMAIL_RE.search(data)
    if m:
        return "holds an e-mail address"
    if TOKEN_RE.search(data) or (b"ZENODO_ACCESS_" + b"TOKEN=") in data:
        return "holds a token-like string"
    return None


def collect_members():
    cand = []
    for d in LANES:
        for root, ds, fs in os.walk(os.path.join(ROOT, d)):
            ds[:] = sorted(x for x in ds if not any(("/" + x).startswith(s) for s in SKIP_DIRS))
            for f in sorted(fs):
                cand.append(os.path.relpath(os.path.join(root, f), ROOT))
    cand += [f for f in FILES if os.path.isfile(os.path.join(ROOT, f))]
    for root, ds, fs in os.walk(HERE):
        ds[:] = [x for x in ds if x != "__pycache__"]
        for f in sorted(fs):
            if f not in KIT_OUT:
                cand.append(os.path.relpath(os.path.join(root, f), ROOT))
    members, excluded = [], []
    gitx_rel = REL + "/EXCLUDED_FROM_GIT.md"           # the release-day session's own list of files kept out of git and the archive
    gitx_files, gitx_dirs = set(), []
    if os.path.isfile(os.path.join(ROOT, gitx_rel)):
        for line in open(os.path.join(ROOT, gitx_rel), encoding="utf-8").read().splitlines():
            m = re.match(r"^\s+[0-9a-f]{64}\s+(\S+)$", line)
            if m:
                gitx_files.add(REL + "/" + m.group(1))
            m = re.match(r"^(\S+/)\s+\(", line)
            if m:
                gitx_dirs.append(REL + "/" + m.group(1))
            if line.startswith("`") and ":" in line:      # a prose entry: `name` [and `name`]: reason (files still being written have no sha256 line)
                for nm in re.findall(r"`([^`]+)`", line.split(":", 1)[0]):
                    if os.path.isfile(os.path.join(ROOT, REL, nm)):
                        gitx_files.add(REL + "/" + nm)
        gitx_dirs += sorted({os.path.dirname(f) + "/" for f in gitx_files if "/" in os.path.relpath(f, REL)})
    ignored = set(subprocess.run(["git", "-C", ROOT, "check-ignore", "--stdin"], input="\n".join(sorted(set(cand))),
                                 capture_output=True, text=True).stdout.split())
    for rel in sorted(set(cand)):
        name = os.path.basename(rel)
        full = os.path.join(ROOT, rel)
        if rel in gitx_files or any(rel.startswith(d) for d in gitx_dirs):
            excluded.append(dict(path=rel, reason=f"listed in {gitx_rel} (kept out of git and the archive by the release-day session)",
                                 sha256=sha_file(full)))
            continue
        if rel in ignored:                 # a git-ignored file (run logs) can never equal a committed copy; the record keeps committed copies
            excluded.append(dict(path=rel, reason="git-ignored (cannot be committed); not part of the committed record",
                                 sha256=sha_file(full)))
            continue
        if any(s in rel for s in SKIP_NAMES):
            excluded.append(dict(path=rel, reason="not part of the results (DR3 rehearsal or cache)")); continue
        if rel.endswith(DATA_EXT) or "/datamodel/" in rel:
            excluded.append(dict(path=rel, reason="data product or ESA page: sha256 recorded under data_products, not redistributed")); continue
        if not rel.endswith(TEXT_EXT) and "." in name:
            excluded.append(dict(path=rel, reason="not a text file of the record")); continue
        size = os.path.getsize(full)
        if size > MAX_BYTES:
            excluded.append(dict(path=rel, reason=f"larger than {MAX_BYTES} bytes")); continue
        data = open(full, "rb").read()
        prob = member_problem(rel, data)
        if prob:
            excluded.append(dict(path=rel, reason=prob, sha256=hashlib.sha256(data).hexdigest())); continue
        hb = git_blob_at_head(rel)
        members.append(dict(path=rel, sha256=hashlib.sha256(data).hexdigest(), bytes=len(data),
                            at_head=(hb is not None and hb == git_blob_of(data))))
    return members, excluded


def data_products():
    out, notes = [], []

    def rec(name, path, recorded=None, recorded_in=None, display=None):
        full = os.path.normpath(os.path.join(ROOT, path))
        row = dict(name=name, path=display or path, recorded_sha256=recorded, recorded_in=recorded_in)
        if os.path.isfile(full):
            row["sha256"] = sha_file(full)
            row["bytes"] = os.path.getsize(full)
            row["check"] = "no recorded value" if not recorded else ("EQUAL" if row["sha256"].startswith(recorded) else "DIFFERS")
        else:
            row["check"] = "file not on this machine at build time" if recorded else "absent at build time"
        out.append(row)
        if row["check"] == "DIFFERS":
            notes.append(f"{name}: recorded {recorded} in {recorded_in}, file now {row['sha256']}")
    g3 = REL + "/G3_chunk_sha256.txt"
    for line in open(os.path.join(ROOT, g3)).read().splitlines():
        h, p = line.split()
        rec("archive extract " + os.path.basename(p), p, h, g3)
    m1 = json.load(open(os.path.join(ROOT, "closure_2026_12_02/DR4BLK1_bulk_transport/m1_transport_manifest.json")))
    for fn in ("sb1_pm_dr4.csv", "sb1_pm_dr4_single.csv"):
        rec("proper motions " + fn, "../_external_data/sb1_dr4/" + fn, m1["outputs"][fn],
            "closure_2026_12_02/DR4BLK1_bulk_transport/m1_transport_manifest.json", display="<outside the repo>/_external_data/sb1_dr4/" + fn)
    rec("SPM1 archive report (outside the repo; holds a home path, so not archived)", "../_external_data/sb1_dr4/spm1_dr4_report.out",
        display="<outside the repo>/_external_data/sb1_dr4/spm1_dr4_report.out")
    rec("SPM1 report, in-repo copy of the bulk rebuild", "closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out",
        m1["outputs"]["spm1_dr4_report.out"], "closure_2026_12_02/DR4BLK1_bulk_transport/m1_transport_manifest.json")
    out.append(dict(name="Ou+24 input catalogue (recorded value only; the FITS is not looked up)", recorded_sha256=m1["catalogue_sha256"],
                    recorded_in="closure_2026_12_02/DR4BLK1_bulk_transport/m1_transport_manifest.json", check="recorded only"))
    for name, p in (("SB1 curve", "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json"), ("SMF1 measurement file", MW + "/frozen/sb1_dr4_mwb1.json"),
                    ("SMF1 random-only file", MW + "/frozen/sb1_dr4_mwb1_random_only.json"),
                    ("wide-binary primary catalogue (G8)", REL + "/wide_binaries_dr4.csv"), ("pair table (O12)", REL + "/pairs_dr4.csv")):
        rec(name, p)
    for o in REQ["optional_data_products"]:
        rec(o["name"], o["path"])
    w1 = json.load(open(os.path.join(ROOT, "closure_2026_12_02/DR4BLK1_bulk_transport/w1_manifest_dr4_bulk.json")))
    for k, v in sorted(w1.get("chunks", {}).items()):
        if isinstance(v, dict):
            out.append(dict(name=f"bulk extract chunk {k} (W1 transport check)", recorded_in="closure_2026_12_02/DR4BLK1_bulk_transport/w1_manifest_dr4_bulk.json",
                            recorded_sha256=v.get("sha256"), rows=v.get("rows"), check="recorded only"))
    for p in sorted(glob.glob(os.path.join(ROOT, REL, "datamodel", "*"))):
        rec("ESA data model page " + os.path.basename(p), os.path.relpath(p, ROOT))
    return out, notes


def run(cmd, cwd=ROOT, out=None):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    if out:
        open(out, "w").write(r.stdout + r.stderr + f"exit {r.returncode}\n")
        scrub_file(out)
    return r


def main():
    if "--early-note" in sys.argv:                 # the early note (decision 2026-12-02j) has its own builder
        rest = [x for x in sys.argv[1:] if x != "--early-note"]
        sys.exit(subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "DR4RES1_early_note.py")] + rest, cwd=ROOT).returncode)
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run-partial", action="store_true")
    for x in ("--branch-out", "--stopped-out", "--vet1-out"):
        ap.add_argument(x)
    a = ap.parse_args()
    try:
        os.nice(15)
    except OSError:
        pass
    utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")
    P(f"DR4RES1 build {utc}; kappa = 1/2 FITTED; footings never pooled. Nothing is published.")

    # 1. required files
    missing = missing_required()
    if missing:
        P(f"required files missing: {len(missing)}")
        for m in missing:
            P(f"  MISSING [{m['group']}] {m['path']}  ({m['why']})")
        if not a.dry_run_partial:
            P("REFUSED: a required result file is missing; nothing written. Rerun with --dry-run-partial for a marked PARTIAL build.")
            print("BUILD: REFUSED (required files missing)")
            sys.exit(3)
    status = "PARTIAL" if missing else "FINAL"
    json.dump(missing, open(os.path.join(HERE, "DR4RES1_missing.json"), "w"), indent=1)

    # 2. ledger (read-only on the release folder)
    os.makedirs(os.path.join(HERE, "ledger"), exist_ok=True)
    largs = ["--results", REL, "--rel", "dr4", "--tag", "DR4RES1", "--out-dir", os.path.relpath(os.path.join(HERE, "ledger"), ROOT),
             "--spm1-report", "closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out",
             "--smf1-json", MW + "/frozen/sb1_dr4_mwb1.json", "--mwb1-out", MW + "/frozen/mwb1_score.out", "--lfl1-out", MW + "/frozen/lfl1_score.out",
             "--mwb1-random-out", MW + "/frozen/mwb1_score_random_only.out", "--lfl1-random-out", MW + "/frozen/lfl1_score_random_only.out",
             "--sb1-single-out", MW + "/a2_7_single/sb1_dr4_single.out"]
    for x in ("branch_out", "stopped_out", "vet1_out"):
        if getattr(a, x):
            largs += ["--" + x.replace("_", "-"), getattr(a, x)]
    r = run([sys.executable, "-I", "-B", "closure_2026_12_02/DR4LED1_result_ledger/ledger_fill.py"] + largs,
            out=os.path.join(HERE, "ledger", "ledger_fill.out"))
    P("ledger: " + " | ".join(l.strip() for l in r.stdout.splitlines() if l.strip()))
    if r.returncode != 0:
        finish("BUILD: FAILED (ledger_fill.py exited %d: a PARSE FAILED or VOCAB FAIL row)" % r.returncode, 1)
    ledger_json = os.path.join(HERE, "ledger", "LEDGER_DR4RES1.json")
    counts = json.load(open(ledger_json))["counts"]

    # 3. generator
    r = run([sys.executable, "-I", "-B", os.path.join(HERE, "DR4RES1_generate.py"), "--ledger-json", ledger_json,
             "--missing-json", os.path.join(HERE, "DR4RES1_missing.json"), "--build-utc", utc])
    P(r.stdout.strip() + (("\n" + r.stderr.strip()) if r.returncode else ""))
    if r.returncode != 0:
        finish("BUILD: FAILED (generator)", 1)

    # 4. PDF and Lean
    for f in glob.glob(os.path.join(HERE, PDF)):
        os.remove(f)
    r = run(SANDBOX + ["tectonic", "--only-cached", "--keep-logs", TEX], cwd=HERE, out=os.path.join(HERE, "DR4RES1_tex_build.txt"))
    for junk in (TEX[:-4] + ".log", TEX[:-4] + ".aux", TEX[:-4] + ".out"):
        if os.path.exists(os.path.join(HERE, junk)):
            os.remove(os.path.join(HERE, junk))
    if r.returncode != 0 or not os.path.isfile(os.path.join(HERE, PDF)):
        finish("BUILD: FAILED (tectonic; see DR4RES1_tex_build.txt)", 1)
    P(f"PDF: {PDF} ({os.path.getsize(os.path.join(HERE, PDF))} bytes), tectonic offline, exit 0")
    lean_rel = os.path.relpath(HERE, LEAN_DIR)
    rl = run(SANDBOX + ["lake", "env", "lean", f"{lean_rel}/DR4RES1.lean"], cwd=LEAN_DIR, out=os.path.join(HERE, "compile.txt"))
    rm = run(SANDBOX + ["lake", "env", "lean", f"{lean_rel}/DR4RES1_MUTATE.lean"], cwd=LEAN_DIR, out=os.path.join(HERE, "compile_MUTATE.txt"))
    P(f"Lean: DR4RES1.lean exit {rl.returncode} (must be 0); DR4RES1_MUTATE.lean exit {rm.returncode} (must not be 0)")
    if rl.returncode != 0 or rm.returncode == 0:
        finish("BUILD: FAILED (Lean certificate does not compile, or its twin does)", 1)

    # 5. data products, 6. archive
    dprod, notes = data_products()
    for n in notes:
        P("NOTE (recorded hash differs from the file now): " + n)
    members, excluded = collect_members()
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for m in members:
            zi = zipfile.ZipInfo(m["path"], date_time=(2026, 12, 2, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, open(os.path.join(ROOT, m["path"]), "rb").read())
    zb = buf.getvalue()
    open(os.path.join(HERE, ZIP), "wb").write(zb)
    head = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short=10", "HEAD"], capture_output=True, text=True).stdout.strip()
    facts = json.load(open(os.path.join(HERE, "DR4RES1_facts.json")))
    man = dict(lane="DR4RES1", status=status, build_utc=utc, head=head, missing=missing,
               note="Every member is the file on disk at build time; at_head says whether it equals the committed copy at HEAD. "
                    "The publish script refuses unless every member is at HEAD, the status is FINAL and the audit passes.",
               ledger_args=largs, ledger_counts=counts, facts=len(facts["facts"]), wide_binaries_present=facts["wide_binaries_present"],
               lean_theorems=len(facts["lean_theorems"]), tex_sha256=sha_file(os.path.join(HERE, TEX)),
               lean_sha256=sha_file(os.path.join(HERE, "DR4RES1.lean")), lean_mutate_sha256=sha_file(os.path.join(HERE, "DR4RES1_MUTATE.lean")),
               pdf=PDF, pdf_sha256=sha_file(os.path.join(HERE, PDF)), pdf_bytes=os.path.getsize(os.path.join(HERE, PDF)),
               zip=ZIP, sha256=hashlib.sha256(zb).hexdigest(), zip_bytes=len(zb), count=len(members),
               members_not_at_head=sum(1 for m in members if not m["at_head"]), files=members, excluded=excluded,
               data_products=dprod, data_product_notes=notes)
    json.dump(man, open(os.path.join(HERE, MAN), "w"), indent=1)
    P(f"archive: {ZIP}: {len(members)} files, {len(zb) / 1e6:.2f} MB; {man['members_not_at_head']} not equal to HEAD's copy; "
      f"{len(excluded)} excluded (reasons in the manifest)")
    for e in excluded:
        if e["reason"] not in ("data product or ESA page: sha256 recorded under data_products, not redistributed",
                               "not part of the results (DR3 rehearsal or cache)"):
            P(f"  excluded: {e['path']}: {e['reason']}")
    P(f"data products: {len(dprod)} recorded; " + ", ".join(f"{k} {sum(1 for d in dprod if d.get('check') == k)}" for k in
                                                           ("EQUAL", "DIFFERS", "file not on this machine at build time", "absent at build time", "no recorded value")))
    P(f"ledger rows: " + ", ".join(f"{k} {v}" for k, v in counts.items()))
    if status == "PARTIAL":
        finish(f"BUILD: PARTIAL ({len(missing)} required files missing; marked on the paper's first page, in the manifest and in the Zenodo title)", 0)
    finish("BUILD: FINAL", 0)


if __name__ == "__main__":
    main()
