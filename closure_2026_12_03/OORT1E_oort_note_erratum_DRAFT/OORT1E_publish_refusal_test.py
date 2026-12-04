#!/usr/bin/env python3
"""OORT1E (DRAFT, NOT FILED): tests ONLY the refusal paths of OORT1E_publish.py, and the decision gate alone on two positive
controls. The publish path is never exercised; no real publish is ever run.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/OORT1E_publish_refusal_test.py

Guards: sockets disabled; an audit hook (sys.addaudithook) records and blocks every "open" of the HTTP helper module or of a
token / credential / .env file, which also covers importlib's io.open_code; importlib's spec_from_file_location raises on the
helper path; builtins.open is guarded too. A guard self-test shows the hook and the importlib guard catch the helper.
Part 1: end-to-end cases, each run in this process with runpy; each must exit "REFUSED:" with no network call, no token or
helper open, and no helper spec created.
Part 2: decision-file fixtures, passed to the script's own decision_gate() without committing any file: no decision line
(a file that names the erratum without it); a "do not file" file; a decision line with a "do not file" elsewhere; both lines;
a decision dated before the kit; a decision committed with another file. Positive controls (one per line) must pass
decision_gate() alone and return their mode; nothing else runs.
Output: OORT1E_publish_refusal_test.out (no paths). kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import socket
CALLS = []
def _no_network(*a, **k):
    CALLS.append("network"); raise RuntimeError("network disabled by the refusal test")
socket.socket = _no_network; socket.create_connection = _no_network; socket.getaddrinfo = _no_network

import builtins, contextlib, importlib.util, io, os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__)); SCRIPT = os.path.join(HERE, "OORT1E_publish.py")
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

KIT = "closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/"
OTHER = "closure_2026_12_03/OWNER_DECISION_2026-12-03_OORT4_FOURTH_COMET_RUN.md"   # a real, committed owner decision on another question
CASES = [
    ("no mode", []),
    ("both modes", ["--check", "--publish", "--owner-permission-recorded", OTHER]),
    ("no decision file (no permission flag)", ["--publish"]),
    ("permission flag without a path", ["--publish", "--owner-permission-recorded"]),
    ("no decision file (the path does not exist)", ["--publish", "--owner-permission-recorded", "closure_2026_12_03/OWNER_DECISION_2026-12-05_OORT1E_ERRATUM.md"]),
    ("not a dated owner decision (this kit's criteria, which quote both lines)", ["--publish", "--owner-permission-recorded", KIT + "FROZEN_CRITERIA.md"]),
    ("not a dated owner decision (this kit's README)", ["--publish", "--owner-permission-recorded", KIT + "README.md"]),
    ("a dated owner decision on another question (no decision line)", ["--publish", "--owner-permission-recorded", OTHER]),
    ("--check mode with that decision", ["--check", "--owner-permission-recorded", OTHER]),
    ("--resume without a deposition id", ["--publish", "--owner-permission-recorded", OTHER, "--resume"]),
]
out = ["OORT1E publish refusal test (DRAFT, NOT FILED; sockets off, audit hook on helper / token opens, helper spec blocked)"]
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

mod = runpy.run_path(SCRIPT, run_name="oort1e_publish_fixture")
gate = mod["decision_gate"]
P_OK = "closure_2026_12_03/OWNER_DECISION_2026-12-05_OORT1E_ERRATUM.md"
L_V2 = b"DECISION: file the Oort erratum as version 2 of 10.5281/zenodo.21966645\n"
L_SA = b"DECISION: publish the Oort erratum as a standalone record\n"
HEAD_ = b"# Owner decision 2026-12-05: the Oort erratum (OORT1E)\n\n"
OKC = lambda files: dict(commits=[("h1", files)], after_kit=True)
FIX = [
    ("names the erratum without a decision line", P_OK, HEAD_ + b"The Oort erratum kit OORT1E is ready; file it when convenient.\n", [P_OK], "2026-12-04", None),
    ("'do not file' file, properly named and alone", P_OK, HEAD_ + b"Do not file the Oort erratum.\n", [P_OK], "2026-12-04", None),
    ("decision line plus 'do not file' elsewhere", P_OK, HEAD_ + L_V2 + b"\nOn second thought, do not file it yet.\n", [P_OK], "2026-12-04", None),
    ("both decision lines present", P_OK, HEAD_ + L_V2 + L_SA, [P_OK], "2026-12-04", None),
    ("decision line, but dated before the kit", "closure_2026_12_03/OWNER_DECISION_2026-12-03_OORT1E_ERRATUM.md", HEAD_ + L_V2,
     ["closure_2026_12_03/OWNER_DECISION_2026-12-03_OORT1E_ERRATUM.md"], "2026-12-04", None),
    ("decision line, but committed with another file", P_OK, HEAD_ + L_V2, [P_OK, "README.md"], "2026-12-04", None),
    ("positive control, version-2 line (decision gate only; nothing else runs)", P_OK, HEAD_ + L_V2, [P_OK], "2026-12-04", "v2"),
    ("positive control, standalone line (decision gate only; nothing else runs)", P_OK, HEAD_ + L_SA, [P_OK], "2026-12-04", "standalone"),
]
FIX += [
    ("committed alone first, later edited in a mixed commit", P_OK, HEAD_ + L_V2, [P_OK], "2026-12-04", None,
     dict(commits=[("h2", [P_OK, "README.md"]), ("h1", [P_OK])], after_kit=True)),
    ("dated after the kit by name, but committed before the kit's last commit in history", P_OK, HEAD_ + L_V2, [P_OK], "2026-12-04", None,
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
    out.append(f"  [{'PASS' if ok else 'FAIL'}] fixture: {name}: {('decision gate passed, mode ' + got) if got else code}")
# Part 3: resume checks (S12 iii) through the script's own resume_check(), on fixture depositions; no network
rc = mod["resume_check"]
INH = ["OORT_CLOUD_EFE_INSTRUMENT.pdf", "tabby_exo_oort_a0_2026.py", "OORT_CLOUD_EFE_INSTRUMENT.md", "stage61_drain_reading_fork_2026.py"]
NEW = ["OORT1E_oort_erratum_2026.pdf", "OORT1E_archive_2026.zip"]
RES = [("v2 resume of a draft of another concept", "v2", dict(submitted=False, conceptrecid="99999999", files=[]), False),
       ("v2 resume of a published deposition", "v2", dict(submitted=True, conceptrecid="21966645", files=[]), False),
       ("v2 resume of a draft holding a foreign file", "v2", dict(submitted=False, conceptrecid="21966645", files=[{"filename": "other.pdf"}]), False),
       ("standalone resume of a draft holding other files", "standalone", dict(submitted=False, conceptrecid="123", files=[{"filename": "x.zip"}]), False),
       ("standalone resume of a draft of the August concept", "standalone", dict(submitted=False, conceptrecid="21966645", files=[]), False),
       ("positive control: v2 draft of concept 21966645 holding the four inherited files", "v2",
        dict(submitted=False, conceptrecid="21966645", files=[{"filename": f} for f in INH]), True)]
for name, mode, dep, want in RES:
    n0 = len(CALLS); code = None; got = False
    try: got = rc(mode, dep, INH, NEW)
    except SystemExit as e: code = e.code
    ok = (bool(got) == want) and (want or (isinstance(code, str) and code.startswith("REFUSED"))) and len(CALLS) == n0
    ok_all &= ok
    out.append(f"  [{'PASS' if ok else 'FAIL'}] resume: {name}: {'accepted' if got else code}")
# Part 4: the post-decision gates in --check with the decision gate forced to pass: they must stop or pass with no token / helper / network
g = runpy.run_path(SCRIPT, run_name="oort1e_publish_post_gates")
g["decision_gate"].__globals__["decision_gate"] = lambda perm, dec, kd: "v2"
n0 = len(CALLS); code = None
try: res = g["gates"](["--check", "--owner-permission-recorded", OTHER]); code = "gates passed (--check would exit here)"
except SystemExit as e: code = e.code
ok = len(CALLS) == n0
ok_all &= ok
out.append(f"  [{'PASS' if ok else 'FAIL'}] post-decision gates, decision forced to pass, --check: no token, helper or network ({code})")
# Part 5 (D14): the "latest version" guard's comparison, latest_is_version_1(status, record), on fixture records; no network
liv = mod["latest_is_version_1"]
LAT = [("the pointer resolves to version 1 itself (conceptrecid)", 200, dict(id=21966646, conceptrecid="21966645"), True),
       ("the pointer resolves to version 1 itself (conceptdoi only)", 200, dict(id="21966646", conceptdoi="10.5281/zenodo.21966645"), True),
       ("the pointer resolves to a later version of the same concept", 200, dict(id=29999999, conceptrecid="21966645"), False),
       ("the pointer resolves to a record of another concept", 200, dict(id=21966646, conceptrecid="11111111"), False),
       ("the pointer does not resolve (404)", 404, dict(status=404, message="not found"), False),
       ("the pointer resolves to an empty answer", 200, {}, False),
       ("the answer is not a record (a list)", 200, [], False)]
for name, st_, rec_, want in LAT:
    n0 = len(CALLS); got = liv(st_, rec_)
    ok = (got is want) and len(CALLS) == n0
    ok_all &= ok
    out.append(f"  [{'PASS' if ok else 'FAIL'}] latest guard: {name}: {'version 1 is the latest' if got else 'stops and tells the owner'}")
os.chdir(cwd)
out.append(f"network calls {CALLS.count('network')}, token / helper opens or specs {len([c for c in CALLS if c != 'network'])}")
out.append(f"REFUSAL TEST: {'PASS' if ok_all and not CALLS else 'FAIL'} ({len(SELF)} guard self-tests, {len(CASES)} end-to-end cases, {len(FIX)} decision fixtures, {len(RES)} resume fixtures, 1 post-decision gate run, {len(LAT)} latest-guard fixtures)")
builtins.open = _open
print("\n".join(out)); _open(os.path.join(HERE, "OORT1E_publish_refusal_test.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all and not CALLS else 1)
