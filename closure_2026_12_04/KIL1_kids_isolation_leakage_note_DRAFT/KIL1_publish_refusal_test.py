#!/usr/bin/env python3
"""KIL1 (DRAFT, NOT PUBLISHED): tests ONLY the refusal paths of KIL1_publish.py. The publish path is never exercised.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_publish_refusal_test.py

Guards (review 21): sockets disabled; an audit hook (sys.addaudithook) records and blocks every "open" of the HTTP helper
module or of a token / credential / .env file, which also covers importlib's io.open_code; importlib's
spec_from_file_location raises on the helper path; builtins.open is guarded as before.
Part 1: end-to-end cases, each run in this process with runpy; each must exit "REFUSED:" with no network call, no token
or helper open, and no helper spec created.
Part 2: decision-file fixtures (review 20), passed to the script's own decision_gate() without committing any file:
a properly named file that says "do not publish" must be refused, and so must one dated before the kit, one naming
KIL10, one committed with another file, and one with the affirmative line plus a negation. A positive control (a proper
affirmative decision) must pass decision_gate() alone; no other gate, no publish, no network.
Output: KIL1_publish_refusal_test.out (no paths). kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import socket
CALLS = []
def _no_network(*a, **k):
    CALLS.append("network"); raise RuntimeError("network disabled by the refusal test")
socket.socket = _no_network; socket.create_connection = _no_network; socket.getaddrinfo = _no_network

import builtins, contextlib, importlib.util, io, os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__)); SCRIPT = os.path.join(HERE, "KIL1_publish.py")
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

# Guard self-test: the guards must catch the helper through io.open_code and through importlib (then the record is cleared).
HELPER_PATH = os.path.join(HERE, "..", "..", "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", HELPER + ".py")
SELF = []
for label, fn in (("io.open_code", lambda: io.open_code(HELPER_PATH)),
                  ("importlib spec + exec", lambda: importlib.util.module_from_spec(importlib.util.spec_from_file_location("h", HELPER_PATH)))):
    n0 = len(CALLS)
    try: fn(); SELF.append((label, False))
    except PermissionError: SELF.append((label, len(CALLS) > n0))
del CALLS[:]
D4 = "closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/"
CASES = [
    ("no mode", []),
    ("both modes", ["--check", "--publish", "--owner-permission-recorded", "README.md"]),
    ("no permission flag", ["--publish"]),
    ("permission flag without a path", ["--publish", "--owner-permission-recorded"]),
    ("permission file not committed", ["--publish", "--owner-permission-recorded", "closure_2026_12_03/NO_SUCH_DECISION.md"]),
    ("not a dated owner decision (this kit's criteria name KIL1 and Zenodo)", ["--publish", "--owner-permission-recorded", D4 + "FROZEN_CRITERIA.md"]),
    ("dated owner decision that does not name KIL1 (FBL1's)", ["--publish", "--owner-permission-recorded", "closure_2026_12_03/OWNER_DECISION_2026-12-03_FBL1_ZENODO_DEPOSIT.md"]),
    ("--check mode without a KIL1 decision", ["--check", "--owner-permission-recorded", "closure_2026_12_03/OWNER_DECISION_2026-12-03_FBL1_ZENODO_DEPOSIT.md"]),
]
out = ["KIL1 publish refusal test (DRAFT, NOT PUBLISHED; sockets off, audit hook on helper / token opens, helper spec blocked)"]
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

# Part 2: decision fixtures through the script's own decision_gate()
mod = runpy.run_path(SCRIPT, run_name="kil1_publish_fixture")
gate = mod["decision_gate"]
P_OK = D4 + "OWNER_DECISION_2026-12-05_KIL1_ZENODO.md"
AFF = b"# Owner decision\n\nDECISION: publish KIL1 on Zenodo\n"
FIX = [
    ("'do not publish' file, properly named and alone", P_OK, b"# Owner decision\n\nDo not publish KIL1 on Zenodo.\n", [P_OK], "2026-12-04", False),
    ("affirmative line but dated before the kit", D4 + "OWNER_DECISION_2026-12-01_KIL1_ZENODO.md", AFF, [D4 + "OWNER_DECISION_2026-12-01_KIL1_ZENODO.md"], "2026-12-04", False),
    ("names KIL10, not KIL1", P_OK, b"DECISION: publish KIL10 on Zenodo\n", [P_OK], "2026-12-04", False),
    ("affirmative but committed with another file", P_OK, AFF, [P_OK, "README.md"], "2026-12-04", False),
    ("affirmative line plus a negation elsewhere", P_OK, AFF + b"\nOn second thought, do not publish yet.\n", [P_OK], "2026-12-04", False),
    ("positive control: proper affirmative decision (decision gate only; nothing else runs)", P_OK, AFF, [P_OK], "2026-12-04", True),
]
for name, perm, b, files, kdate, should_pass in FIX:
    n0 = len(CALLS); code = None
    try: gate(perm, dict(head=b, disk=b, add_files=files), kdate)
    except SystemExit as e: code = e.code
    passed = code is None
    ok = (passed == should_pass) and (should_pass or (isinstance(code, str) and code.startswith("REFUSED:"))) and len(CALLS) == n0
    ok_all &= ok
    out.append(f"  [{'PASS' if ok else 'FAIL'}] fixture: {name}: {'decision gate passed' if passed else code}")
os.chdir(cwd)
out.append(f"network calls {CALLS.count('network')}, token / helper opens or specs {len([c for c in CALLS if not c == 'network'])}")
out.append(f"REFUSAL TEST: {'PASS' if ok_all and not CALLS else 'FAIL'} ({len(SELF)} guard self-tests, {len(CASES)} end-to-end cases, {len(FIX)} decision fixtures)")
builtins.open = _open
print("\n".join(out)); _open(os.path.join(HERE, "KIL1_publish_refusal_test.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all and not CALLS else 1)
