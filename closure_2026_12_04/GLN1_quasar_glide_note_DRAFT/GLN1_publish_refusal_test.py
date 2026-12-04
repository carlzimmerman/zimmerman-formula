#!/usr/bin/env python3
"""GLN1 (DRAFT, NOT PUBLISHED): tests ONLY the refusal paths of GLN1_publish.py, and the decision gate alone on one positive
control. The publish path is never exercised; no real publish is ever run.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_publish_refusal_test.py

Guards: sockets disabled; an audit hook (sys.addaudithook) records and blocks every "open" of the HTTP helper module or of a
token / credential / .env file, which also covers importlib's io.open_code; importlib's spec_from_file_location raises on the
helper path; builtins.open is guarded too. A guard self-test shows the hook and the importlib guard catch the helper.
Part 1: end-to-end cases, each run in this process with runpy; each must exit "REFUSED:" with no network call, no token or
helper open, and no helper spec created.
Part 2: decision-file fixtures passed to the script's own decision_gate() without committing any file; one positive control
must pass decision_gate() alone (nothing else runs).
Part 3: resume fixtures through resume_check(). Part 4: the post-decision gates in --check with the decision gate forced to
pass (they run the audit in a subprocess; no token, helper or network in this process).
Scope: the guards watch this process only; git subprocesses and the audit subprocess of Part 4 are not watched, and a
token taken from an environment variable would not be seen by the file-name guard (review finding 15).
Output: GLN1_publish_refusal_test.out (no paths). kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import socket
CALLS = []
def _no_network(*a, **k):
    CALLS.append("network"); raise RuntimeError("network disabled by the refusal test")
socket.socket = _no_network; socket.create_connection = _no_network; socket.getaddrinfo = _no_network

import builtins, contextlib, importlib.util, io, os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__)); SCRIPT = os.path.join(HERE, "GLN1_publish.py")
HELPER = "DR4REC1_zenodo_publish"

def _forbidden(name):
    n = os.path.basename(str(name)).lower()
    return HELPER.lower() in str(name).lower() or n == ".env" or "credential" in n or "token" in n

def _hook(event, args):
    if event == "open" and args and _forbidden(args[0]):
        CALLS.append("open " + os.path.basename(str(args[0])))
        raise PermissionError("the refusal test forbids opening " + os.path.basename(str(args[0])))
sys.addaudithook(_hook)

_spec = importlib.util.spec_from_file_location
def guarded_spec(name, location=None, *a, **k):
    if location is not None and _forbidden(location):
        CALLS.append("spec " + os.path.basename(str(location))); raise PermissionError("helper import forbidden")
    return _spec(name, location, *a, **k)
importlib.util.spec_from_file_location = guarded_spec

_open = builtins.open
def guarded_open(f, *a, **k):
    if _forbidden(f):
        CALLS.append("open " + os.path.basename(str(f))); raise PermissionError("the refusal test forbids opening " + os.path.basename(str(f)))
    return _open(f, *a, **k)
builtins.open = guarded_open

HELPER_PATH = os.path.join(HERE, "..", "..", "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", HELPER + ".py")
SELF = []
for label, fn in (("io.open_code", lambda: io.open_code(HELPER_PATH)),
                  ("importlib spec + exec", lambda: importlib.util.module_from_spec(importlib.util.spec_from_file_location("h", HELPER_PATH)))):
    n0 = len(CALLS)
    try: fn(); SELF.append((label, False))
    except PermissionError: SELF.append((label, len(CALLS) > n0))
del CALLS[:]

KIT = "closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/"
OTHER = "closure_2026_12_04/OWNER_DECISION_2026-12-04_KIL1_ZENODO_DEPOSIT.md"   # a real, committed owner decision on another question, in the right folder (review finding 15)
OTHER_DIR = "closure_2026_12_03/OWNER_DECISION_2026-12-03_OORT4_FOURTH_COMET_RUN.md"   # a committed owner decision outside closure_2026_12_04/
CASES = [
    ("no mode", []),
    ("both modes", ["--check", "--publish", "--owner-permission-recorded", OTHER]),
    ("no decision file (no permission flag)", ["--publish"]),
    ("permission flag without a path", ["--publish", "--owner-permission-recorded"]),
    ("no decision file (the path does not exist)", ["--publish", "--owner-permission-recorded", "closure_2026_12_04/OWNER_DECISION_2026-12-05_GLN1_ZENODO.md"]),
    ("not a dated owner decision (this kit's criteria, which quote the line)", ["--publish", "--owner-permission-recorded", KIT + "FROZEN_CRITERIA.md"]),
    ("not a dated owner decision (this kit's README, which quotes the line)", ["--publish", "--owner-permission-recorded", KIT + "README.md"]),
    ("a dated owner decision on another question (no decision line)", ["--publish", "--owner-permission-recorded", OTHER]),
    ("--check mode with that decision", ["--check", "--owner-permission-recorded", OTHER]),
    ("--resume without a deposition id", ["--publish", "--owner-permission-recorded", OTHER, "--resume"]),
    ("a dated owner decision outside closure_2026_12_04/", ["--publish", "--owner-permission-recorded", OTHER_DIR]),
]
out = ["GLN1 publish refusal test (DRAFT, NOT PUBLISHED; sockets off, audit hook on helper / token opens, helper spec blocked)"]
ok_all = all(ok for _, ok in SELF)
out += [f"  [{'PASS' if ok else 'FAIL'}] guard self-test: helper via {lab} is blocked and recorded" for lab, ok in SELF]
cwd = os.getcwd(); os.chdir(os.path.abspath(os.path.join(HERE, "..", "..")))
for name, argv in CASES:
    sys.argv = [SCRIPT] + argv; buf = io.StringIO(); code = None; n0 = len(CALLS)
    with contextlib.redirect_stdout(buf):
        try: runpy.run_path(SCRIPT, run_name="__main__")
        except SystemExit as e: code = e.code
    ok = isinstance(code, str) and code.startswith("REFUSED:") and len(CALLS) == n0
    ok_all &= ok
    out.append(f"  [{'PASS' if ok else 'FAIL'}] {name}: {code if isinstance(code, str) else repr(code)}")

mod = runpy.run_path(SCRIPT, run_name="gln1_publish_fixture")
gate = mod["decision_gate"]
P_OK = "closure_2026_12_04/OWNER_DECISION_2026-12-05_GLN1_ZENODO.md"
LINE = b"DECISION: publish the quasar glide note GLN1 on Zenodo\n"
HEAD_ = b"# Owner decision 2026-12-05: the quasar glide note (GLN1)\n\n"
OKC = lambda files: dict(commits=[("h1", files)], after_kit=True)
FIX = [
    ("names the note without the decision line", P_OK, HEAD_ + b"The GLN1 kit is ready; publish it on Zenodo when convenient.\n", [P_OK], "2026-12-04", None),
    ("'do not publish' file, properly named and alone", P_OK, HEAD_ + b"Do not publish GLN1.\n", [P_OK], "2026-12-04", None),
    ("decision line plus 'not yet publish' elsewhere", P_OK, HEAD_ + LINE + b"\nOn second thought, do not publish it yet.\n", [P_OK], "2026-12-04", None),
    ("decision line twice", P_OK, HEAD_ + LINE + LINE, [P_OK], "2026-12-04", None),
    ("another note's line (KIL1)", P_OK, HEAD_ + b"DECISION: publish KIL1 on Zenodo\n", [P_OK], "2026-12-04", None),
    ("the line with a different note id (GLN10)", P_OK, HEAD_ + b"DECISION: publish the quasar glide note GLN10 on Zenodo\n", [P_OK], "2026-12-04", None),
    ("decision line, but dated before the kit", "closure_2026_12_04/OWNER_DECISION_2026-12-03_GLN1_ZENODO.md", HEAD_ + LINE,
     ["closure_2026_12_04/OWNER_DECISION_2026-12-03_GLN1_ZENODO.md"], "2026-12-04", None),
    ("decision line, but committed with another file", P_OK, HEAD_ + LINE, [P_OK, "README.md"], "2026-12-04", None),
    ("decision line, but the file is outside closure_2026_12_04/", "closure_2026_12_03/OWNER_DECISION_2026-12-05_GLN1_ZENODO.md", HEAD_ + LINE,
     ["closure_2026_12_03/OWNER_DECISION_2026-12-05_GLN1_ZENODO.md"], "2026-12-04", None),
    ("positive control (decision gate only; nothing else runs)", P_OK, HEAD_ + LINE, [P_OK], "2026-12-04", "standalone"),
    ("committed alone first, later edited in a mixed commit", P_OK, HEAD_ + LINE, [P_OK], "2026-12-04", None,
     dict(commits=[("h2", [P_OK, "README.md"]), ("h1", [P_OK])], after_kit=True)),
    ("dated after the kit by name, but committed before the kit's last commit in history", P_OK, HEAD_ + LINE, [P_OK], "2026-12-04", None,
     dict(commits=[("h1", [P_OK])], after_kit=False)),
]
for row in FIX:
    name, perm, b, files, kdate, want = row[:6]
    extra = row[6] if len(row) > 6 else OKC(files)
    n0 = len(CALLS); code = None; got = None
    try: got = gate(perm, dict(head=b, disk=b, add_files=files, **extra), kdate)
    except SystemExit as e: code = e.code
    ok = (got == want) and (want is not None or (isinstance(code, str) and code.startswith("REFUSED:"))) and len(CALLS) == n0
    ok_all &= ok
    out.append(f"  [{'PASS' if ok else 'FAIL'}] fixture: {name}: {('decision gate passed (' + got + ')') if got else code}")
rc = mod["resume_check"]
NEW = ["GLN1_quasar_glide_2026.pdf", "GLN1_archive_2026.zip"]
RES = [("resume of a published deposition", dict(submitted=True, files=[]), False),
       ("resume of a draft holding a foreign file", dict(submitted=False, files=[{"filename": "other.pdf"}]), False),
       ("positive control: an unpublished draft holding this record's PDF", dict(submitted=False, files=[{"filename": NEW[0]}]), True)]
for name, dep, want in RES:
    n0 = len(CALLS); code = None; got = False
    try: got = rc(dep, NEW)
    except SystemExit as e: code = e.code
    ok = (bool(got) == want) and (want or (isinstance(code, str) and code.startswith("REFUSED"))) and len(CALLS) == n0
    ok_all &= ok
    out.append(f"  [{'PASS' if ok else 'FAIL'}] resume: {name}: {'accepted' if got else code}")
g = runpy.run_path(SCRIPT, run_name="gln1_publish_post_gates")
g["decision_gate"].__globals__["decision_gate"] = lambda perm, dec, kd: "standalone"
n0 = len(CALLS); code = None
try: g["gates"](["--check", "--owner-permission-recorded", OTHER]); code = "gates passed (--check would exit here)"
except SystemExit as e: code = e.code
ok = len(CALLS) == n0
ok_all &= ok
out.append(f"  [{'PASS' if ok else 'FAIL'}] post-decision gates, decision forced to pass, --check: no token, helper or network ({code})")
os.chdir(cwd)
out.append(f"network calls {CALLS.count('network')}, token / helper opens or specs {len([c for c in CALLS if c != 'network'])}")
out.append(f"REFUSAL TEST: {'PASS' if ok_all and not CALLS else 'FAIL'} ({len(SELF)} guard self-tests, {len(CASES)} end-to-end cases, {len(FIX)} decision fixtures, {len(RES)} resume fixtures, 1 post-decision gate run)")
builtins.open = _open
print("\n".join(out)); _open(os.path.join(HERE, "GLN1_publish_refusal_test.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all and not CALLS else 1)
