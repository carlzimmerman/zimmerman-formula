#!/usr/bin/env python3
"""DR4FIRST1: tests the refusal paths of DR4FIRST1_publish.py and runs its --check mode, with sockets disabled and any
attempt to open a token or credentials file (or the HTTP helper module) turned into an error. The publish path itself is
never exercised.

  python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_publish_refusal_test.py

Each refusal case must exit with "REFUSED:" before any network call, token read or helper import. The --check case (with
a decision path that does not exist, as no owner decision exists) must exit 0 having made no network call and no token
read, and must say the decision file is NOT READY. Output: DR4FIRST1_publish_refusal_test.out.
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import socket
CALLS = []
def _no_network(*a, **k):
    CALLS.append("network"); raise RuntimeError("network disabled by the refusal test")
socket.socket = _no_network; socket.create_connection = _no_network; socket.getaddrinfo = _no_network

import builtins, contextlib, io, os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__)); SCRIPT = os.path.join(HERE, "DR4FIRST1_publish.py")
_open = builtins.open
def guarded_open(f, *a, **k):
    name = os.path.basename(str(f)).lower()
    if name == ".env" or "credential" in name or "token" in name or "DR4REC1_zenodo_publish" in str(f):
        CALLS.append("open " + name); raise PermissionError("the refusal test forbids opening " + name)
    return _open(f, *a, **k)
builtins.open = guarded_open

NODEC = "closure_2026_12_03/OWNER_DECISION_DR4FIRST1_NOT_YET_WRITTEN.md"
CASES = [
    ("no mode", [], "REFUSED"),
    ("both modes", ["--check", "--publish", "--owner-permission-recorded", "README.md"], "REFUSED"),
    ("publish without a permission flag", ["--publish"], "REFUSED"),
    ("check without a permission flag", ["--check"], "REFUSED"),
    ("permission flag without a path", ["--publish", "--owner-permission-recorded"], "REFUSED"),
    ("publish, decision file not committed", ["--publish", "--owner-permission-recorded", NODEC], "REFUSED"),
    ("publish, decision file does not name DR4FIRST1", ["--publish", "--owner-permission-recorded", "closure_2026_12_03/OWNER_DECISION_2026-12-03_DR4XA1_ZENODO_DEPOSIT.md"], "REFUSED"),
    ("check, no owner decision yet (sockets off)", ["--check", "--owner-permission-recorded", NODEC], "CHECK"),
]
out = ["DR4FIRST1 publish refusal test and --check (sockets off, token files unreadable)"]; ok_all = True
cwd = os.getcwd(); os.chdir(os.path.abspath(os.path.join(HERE, "..", "..")))
for name, argv, want in CASES:
    sys.argv = [SCRIPT] + argv; buf = io.StringIO(); code = None; n0 = len(CALLS)
    with contextlib.redirect_stdout(buf):
        try: runpy.run_path(SCRIPT, run_name="__main__")
        except SystemExit as e: code = e.code
    clean = len(CALLS) == n0 and "dr4rec1pub" not in sys.modules
    if want == "REFUSED":
        ok = isinstance(code, str) and code.startswith("REFUSED:") and clean; shown = code if isinstance(code, str) else repr(code)
    else:
        txt = buf.getvalue(); ok = code in (0, None) and clean and "NOT READY" in txt and "AUDIT: PASS" in txt
        shown = " / ".join(l for l in txt.splitlines() if l.startswith("--check"))
    ok_all &= ok
    out.append(f"  [{'PASS' if ok else 'FAIL'}] {name}: {shown}")
os.chdir(cwd)
out.append(f"network calls {CALLS.count('network')}, token / helper opens {len([c for c in CALLS if c.startswith('open')])}")
out.append(f"REFUSAL TEST: {'PASS' if ok_all and not CALLS else 'FAIL'} ({len(CASES)} cases, --check included)")
builtins.open = _open
print("\n".join(out)); open(os.path.join(HERE, "DR4FIRST1_publish_refusal_test.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all and not CALLS else 1)
