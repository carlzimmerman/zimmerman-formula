#!/usr/bin/env python3
"""Deposit kit for the eight corrected notes: the gates and steps of closure_2026_12_21/WIN2_corrected_records/win2_publish.py with these eight records.
  python3 -B wcn1_publish.py RECORD --prepare   every gate but the decision; never contacts Zenodo or reads the token
RECORD is WBN1, GEX1, WBD1, DR4XA1, DR4FIRST1, DLN1, CLS1 or DR4RES1. The other modes need Carl's dated decision file, committed on its own in the record's folder (see win2_publish.py)."""
import sys; sys.dont_write_bytecode = True
import os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "closure_2026_12_21", "WIN2_corrected_records"), HERE]
import win2_publish as P, wcn1_make as K
L = "/" + os.path.relpath(HERE, ROOT); SAYS = {"WBN1": "sections 2 and 8 are corrected", "GEX1": "is corrected", "WBD1": "gets its word", "DR4XA1": "one pair of numbers is corrected", "DR4FIRST1": "one row should not be used", "DLN1": "something this note did not say", "CLS1": "something this statement did not say", "DR4RES1": "a high draw, and an error in the motions"}
P.REC = {n: dict(dir=os.path.join(HERE, n), version=c["now"], old=c["old"], receipt=os.path.join(os.path.dirname(c["tex"]), c["receipt"]), audit="audit.py", files=[os.path.basename(c["tex"])[:-4] + ".pdf", L + "/WCN1_reruns_2026.zip"],
                 says=[f"Version {c['now']}, {K.DAY}", SAYS[n]], also=[os.path.basename(c["tex"]), "numbers_used.json", "../wcn1_make.py", "../wcn1_audit.py", "../wcn1_archive.py", "../wcn1_publish.py"]) for n, c in K.SPEC.items()}
if __name__ == "__main__":
    mode = [m for m in ("--prepare", "--public-check", "--check", "--publish") if m in sys.argv]
    if len(sys.argv) < 3 or sys.argv[1] not in P.REC or len(mode) != 1: sys.exit(__doc__)
    name, mode = sys.argv[1], mode[0]
    if mode == "--public-check": sys.exit(P.public_check(name))
    g = P.gates(name, sys.argv, mode != "--prepare")
    if mode == "--publish": P.publish(name, g); sys.exit(0)
    print(f"{name} {mode}: gates passed, {g['n']} checks ({g['audit']}; {g['twin']}); Zenodo not contacted, token not read")
    for k, b in g["local"].items(): print(f"  {k}  {len(b)} bytes  md5 {P.md5(b)}")
    print(f"  version {g['c']['version']}, a new version of deposition {g['c']['old']}; note {g['pages']} pages; " + ("decision " + g["dec"][0] if g["dec"] else "needs Carl's dated decision file, committed on its own"))
