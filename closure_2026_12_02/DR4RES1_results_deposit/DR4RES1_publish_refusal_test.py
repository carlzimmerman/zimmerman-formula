#!/usr/bin/env python3
"""DR4RES1: tests ONLY the refusal paths of DR4RES1_publish.py, with the network disabled and with any attempt to open
a token or credentials file turned into an error. The publish path itself is never exercised.

  python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_publish_refusal_test.py

Each case runs the script in this process (runpy) with a given argv and must exit with a refusal before any network
call, any token read and any import of the HTTP helpers. Output: DR4RES1_publish_refusal_test.out (no paths).
"""
import socket

CALLS = []


def _no_network(*a, **k):
    CALLS.append("network")
    raise RuntimeError("network disabled by the refusal test")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import builtins, contextlib, io, os, runpy, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "DR4RES1_publish.py")
PERM = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02f_DR4_RESULTS_DEPOSIT.md"
PERMJ = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02j_DR4_EARLY_NOTE_DEPOSIT.md"
_open = builtins.open


def guarded_open(f, *a, **k):
    name = os.path.basename(str(f)).lower()
    if name == ".env" or "credential" in name or "token" in name or "DR4REC1_zenodo_publish" in str(f):
        CALLS.append("open " + name)
        raise PermissionError("the refusal test forbids opening " + name)
    return _open(f, *a, **k)


CASES = [
    ("no arguments", [], 2, "REFUSED (interlock)"),
    ("--help alone", ["--help"], 2, "REFUSED (interlock)"),
    ("--publish alone", ["--publish"], 2, "REFUSED (interlock)"),
    ("permission only", ["--owner-permission-recorded", PERM, "--publish"], 2, "REFUSED (interlock)"),
    ("confirmation only", ["--final-confirmed-by-release-session", "the release-day session says the results are final", "--publish"], 2, "REFUSED (interlock)"),
    ("wrong permission file", ["--owner-permission-recorded", "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02e_DR4_BULK_CONES.md",
                               "--final-confirmed-by-release-session", "the release-day session says the results are final", "--publish"], 2, "REFUSED (interlock)"),
    ("empty confirmation", ["--owner-permission-recorded", PERM, "--final-confirmed-by-release-session", "", "--publish"], 2, "REFUSED (interlock)"),
    ("short confirmation", ["--owner-permission-recorded", PERM, "--final-confirmed-by-release-session", "final", "--publish"], 2, "REFUSED (interlock)"),
    ("interlock, no mode", ["--owner-permission-recorded", PERM, "--final-confirmed-by-release-session", "TEST ONLY: not a real confirmation of anything"], 2, "nothing to do"),
    ("interlock + --check on a PARTIAL build", ["--owner-permission-recorded", PERM, "--final-confirmed-by-release-session",
                                                "TEST ONLY: not a real confirmation of anything", "--check"], "REFUSED", "REFUSED: the build is not FINAL"),
    ("interlock + --publish on a PARTIAL build", ["--owner-permission-recorded", PERM, "--final-confirmed-by-release-session",
                                                  "TEST ONLY: not a real confirmation of anything", "--publish"], "REFUSED", "REFUSED: the build is not FINAL"),
    ("early note: no fit-lines hash", ["--early-note", "--owner-permission-recorded", PERMJ, "--final-confirmed-by-release-session",
                                      "TEST ONLY: not a real confirmation of anything", "--check"], 2, "REFUSED (interlock)"),
    ("early note: malformed fit-lines hash", ["--early-note", "--owner-permission-recorded", PERMJ, "--final-confirmed-by-release-session",
                                             "TEST ONLY: not a real confirmation of anything", "--fit-lines-reproduced-sha256", "abc", "--check"], 2, "REFUSED (interlock)"),
    ("early note: only the full-results permission", ["--early-note", "--owner-permission-recorded", PERM, "--final-confirmed-by-release-session",
                                                     "TEST ONLY: not a real confirmation of anything", "--fit-lines-reproduced-sha256", "0" * 64, "--check"], 2, "REFUSED (interlock)"),
    ("early note: interlock met, no release-folder build (rehearsal only)", ["--early-note", "--owner-permission-recorded", PERMJ,
                                     "--final-confirmed-by-release-session", "TEST ONLY: not a real confirmation of anything",
                                     "--fit-lines-reproduced-sha256", "0" * 64, "--publish"], "REFUSED", "REFUSED: the early note is not built from the release folder"),
]


def main():
    out, ok_all = ["DR4RES1 publish refusal test (network disabled; token and credentials files may not be opened; publish path never run)"], True
    root = os.path.abspath(os.path.join(HERE, "..", ".."))
    os.chdir(root)
    for name, argv, want_code, want_text in CASES:
        CALLS.clear()
        buf = io.StringIO()
        code = None
        builtins.open = guarded_open
        try:
            with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
                sys.argv = [SCRIPT] + argv
                try:
                    runpy.run_path(SCRIPT, run_name="__main__")
                    code = 0
                except SystemExit as e:
                    code = e.code
        finally:
            builtins.open = _open
        text = buf.getvalue() + (code if isinstance(code, str) else "")
        loaded = any(m for m in sys.modules if m == "dr4rec1pub")
        good = (want_text in text and not CALLS and not loaded and
                ((isinstance(want_code, int) and code == want_code) or (want_code == "REFUSED" and isinstance(code, str) and code.startswith("REFUSED"))))
        ok_all &= good
        first = (text.strip().splitlines() or ["(no output)"])[-1][:150]
        out.append(f"{'PASS' if good else 'FAIL'} {name}: exit {code if isinstance(code, int) else 'message'}; network calls {len([c for c in CALLS if c == 'network'])}; "
                   f"forbidden opens {len([c for c in CALLS if c.startswith('open')])}; helpers imported {loaded}; said: {first}")
    out.append(f"REFUSAL TEST: {'PASS' if ok_all else 'FAIL'} ({sum(1 for l in out if l.startswith('PASS'))} of {len(CASES)} cases)")
    _open(os.path.join(HERE, "DR4RES1_publish_refusal_test.out"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
