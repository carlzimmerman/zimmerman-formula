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

import builtins, contextlib, io, json, os, runpy, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "DR4RES1_publish.py")
PERM = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02f_DR4_RESULTS_DEPOSIT.md"
PERMJ = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02j_DR4_EARLY_NOTE_DEPOSIT.md"
PERMK = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02k_DR4_NOTE_WITH_FIGURES.md"
TC = "TEST ONLY: not a real confirmation of anything"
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
    # (before release these two refused at the build gate; on the FINAL build --check may pass every gate (exit 0, nothing sent) or
    #  refuse at a later gate, and --publish with a TEST ONLY confirmation is always refused before the helpers are imported)
    ("interlock + --check on the current build", ["--owner-permission-recorded", PERM, "--final-confirmed-by-release-session",
                                                  "TEST ONLY: not a real confirmation of anything", "--check"], "REFUSED_OR_0",
     ("REFUSED: the build is not FINAL", "REFUSED: DR4RES1_audit.out does not end with AUDIT: PASS", "REFUSED: a fresh DR4RES1_audit.py --final does not pass", "is not the committed copy at HEAD", "REFUSED: the local copy of", "REFUSED: DR4RES1_record_v2_0.json exists", "REFUSED: a TEST ONLY confirmation", "--check: gates passed")),
    ("interlock + --publish on the current build (TEST ONLY confirmation)", ["--owner-permission-recorded", PERM, "--final-confirmed-by-release-session",
                                                  "TEST ONLY: not a real confirmation of anything", "--publish"], "REFUSED", ("REFUSED: the build is not FINAL", "REFUSED: DR4RES1_audit.out does not end with AUDIT: PASS", "REFUSED: a fresh DR4RES1_audit.py --final does not pass", "is not the committed copy at HEAD", "REFUSED: the local copy of", "REFUSED: DR4RES1_record_v2_0.json exists", "REFUSED: a TEST ONLY confirmation")),
    ("early note: no fit-lines hash", ["--early-note", "--owner-permission-recorded", PERMJ, "--final-confirmed-by-release-session",
                                      "TEST ONLY: not a real confirmation of anything", "--check"], 2, "REFUSED (interlock)"),
    ("early note: malformed fit-lines hash", ["--early-note", "--owner-permission-recorded", PERMJ, "--final-confirmed-by-release-session",
                                             "TEST ONLY: not a real confirmation of anything", "--fit-lines-reproduced-sha256", "abc", "--check"], 2, "REFUSED (interlock)"),
    ("early note: only the full-results permission", ["--early-note", "--owner-permission-recorded", PERM, "--final-confirmed-by-release-session",
                                                     "TEST ONLY: not a real confirmation of anything", "--fit-lines-reproduced-sha256", "0" * 64, "--check"], 2, "REFUSED (interlock)"),
    # (before the early note was built this case refused at the build gate; since the release build exists it refuses at the fit-lines gate)
    ("early note: interlock met, fit-lines hash of zeros", ["--early-note", "--owner-permission-recorded", PERMJ,
                                     "--final-confirmed-by-release-session", "TEST ONLY: not a real confirmation of anything",
                                     "--fit-lines-reproduced-sha256", "0" * 64, "--publish"], "REFUSED",
     ("REFUSED: the early note is not built from the release folder", "REFUSED: the independent re-run's fit lines",
      "REFUSED: a fresh early-note audit does not pass", "version 1 of the results record was already published")),
]
# version 1.1 (early note with figures, decision 2026-12-02k): a new version of the version-1.0 record
V11 = ["--early-note", "--figures", "--owner-permission-recorded", PERMJ, "--owner-permission-recorded", PERMK,
       "--final-confirmed-by-release-session", TC, "--fit-lines-reproduced-sha256", "0" * 64]
CASES += [
    ("v1.1: --figures without --early-note", ["--figures", "--owner-permission-recorded", PERM, "--final-confirmed-by-release-session", TC, "--check"],
     2, "REFUSED (interlock): --figures is the early note's version 1.1"),
    ("v1.1: only the 12-02j permission", ["--early-note", "--figures", "--owner-permission-recorded", PERMJ, "--final-confirmed-by-release-session", TC,
                                          "--fit-lines-reproduced-sha256", "0" * 64, "--new-version-of-deposition", "123", "--publish"], 2, "needs a second --owner-permission-recorded"),
    ("v1.1: only the 12-02k permission", ["--early-note", "--figures", "--owner-permission-recorded", PERMK, "--final-confirmed-by-release-session", TC,
                                          "--fit-lines-reproduced-sha256", "0" * 64, "--new-version-of-deposition", "123", "--publish"], 2, "REFUSED (interlock)"),
    ("v1.1: the 12-02k permission on the version-1.0 path", ["--early-note", "--owner-permission-recorded", PERMJ, "--owner-permission-recorded", PERMK,
                                                             "--final-confirmed-by-release-session", TC, "--fit-lines-reproduced-sha256", "0" * 64, "--publish"],
     2, "is the permission of version 1.1 only"),
    ("v1.1: no fit-lines hash", [x for x in V11 if x not in ("--fit-lines-reproduced-sha256", "0" * 64)] + ["--new-version-of-deposition", "123", "--publish"],
     2, "--fit-lines-reproduced-sha256 <64 hex>"),
    ("v1.1: no --new-version-of-deposition", V11 + ["--publish"], 2, "--new-version-of-deposition <id>"),
    ("v1.1: malformed deposition id", V11 + ["--new-version-of-deposition", "abc", "--publish"], 2, "--new-version-of-deposition <id>"),
    ("v1.1: short confirmation", [x if x != TC else "final" for x in V11] + ["--new-version-of-deposition", "123", "--publish"], 2, "REFUSED (interlock)"),
    # the version-1.0 receipt: absent -> refused; present -> a wrong id is refused, the right id (read from the receipt here, not typed) runs
    # every gate up to the fit-lines hash, where the zeros are refused
    ("v1.1: interlock met, deposition id not version 1.0's", V11 + ["--new-version-of-deposition", "1", "--publish"],
     "REFUSED", ("REFUSED: early_note/DR4RES1_record_v1.json is missing", "is not the deposition id in early_note/DR4RES1_record_v1.json")),
    ("v1.1: interlock met, version 1.0's id, fit-lines hash of zeros (--publish)", V11 + ["--new-version-of-deposition", "RECORD_V1_ID", "--publish"],
     "REFUSED", ("REFUSED: early_note/DR4RES1_record_v1.json is missing", "REFUSED: the independent re-run's fit lines",
                 "version 1.1 was already published")),
]


def main():
    out, ok_all = ["DR4RES1 publish refusal test (network disabled; token and credentials files may not be opened; publish path never run)"], True
    root = os.path.abspath(os.path.join(HERE, "..", ".."))
    os.chdir(root)
    rv1 = os.path.join(HERE, "early_note", "DR4RES1_record_v1.json")
    v1id = str(json.load(_open(rv1))["deposition_id"]) if os.path.isfile(rv1) else "999"
    for name, argv, want_code, want_text in CASES:
        argv = [v1id if x == "RECORD_V1_ID" else x for x in argv]
        want_texts = want_text if isinstance(want_text, tuple) else (want_text,)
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
        good = (any(w in text for w in want_texts) and not CALLS and not loaded and
                ((isinstance(want_code, int) and code == want_code) or (want_code in ("REFUSED", "REFUSED_OR_0") and isinstance(code, str) and code.startswith("REFUSED"))
                 or (want_code == "REFUSED_OR_0" and code == 0)))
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
