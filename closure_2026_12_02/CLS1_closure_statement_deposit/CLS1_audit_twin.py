#!/usr/bin/env python3
"""Planted-error twins for the deposit-kit audit (owner decision 2026-12-02q). The same file serves both kits (prefix =
kit). Each twin plants one error into what the audit reads and must make the named check FAIL (and the audit as a whole):
  T1 one number in the PDF text changed (spec TWIN_NUMBER)            -> A2 / A3 / A4 must fail
  T2 a home path planted                                               -> A6 must fail
  T3 an e-mail address planted                                         -> A6 must fail
  T4 a token-like string planted                                       -> A6 must fail
  T5 a printed number no longer equal to its source (one fact altered) -> A1 must fail
  T6 a Lean literal changed                                            -> A7 must fail
  T0 control: nothing planted                                          -> every check passes
Nothing on disk is changed. Last line: "TWINS: PASS (n of n bite)" or "TWINS: FAIL (...)".
  python3 -I -B closure_2026_12_02/<kit folder>/<KIT>_audit_twin.py      writes <KIT>_audit_twin.out
kappa = 1/2 FITTED; footings never pooled.
"""
import copy, importlib.util, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
KIT = os.path.basename(os.path.abspath(__file__)).split("_")[0]
_s = importlib.util.spec_from_file_location(f"{KIT.lower()}audit_t", os.path.join(HERE, f"{KIT}_audit.py"))
A = importlib.util.module_from_spec(_s)
_s.loader.exec_module(A)
S = A.S


def main():
    man = __import__("json").load(open(os.path.join(HERE, f"{KIT}_manifest.json")))
    text = subprocess.run([A.tool("pdftotext"), os.path.join(HERE, man["pdf"]), "-"], capture_output=True, text=True).stdout
    lean = open(os.path.join(HERE, f"{KIT}.lean"), encoding="utf-8").read()
    old, new = S.TWIN_NUMBER
    assert old in text.replace("\n", " "), "TWIN_NUMBER not in the PDF text"
    flat = A.norm(text)
    bad_facts = copy.deepcopy(S.FACTS)
    f0 = next(f for f in bad_facts if f["id"] == S.TWIN_FACT)
    f0["printed"] = f0["printed"][:-1] + str((int(f0["printed"][-1]) + 1) % 10)
    lit = next(l for l in __import__("re").findall(r"/- fact \S+ -/ \(([0-9.]+) : ℚ\)", lean))
    twins = [
        ("T0 control (nothing planted)", dict(), None),
        (f"T1 PDF text: {old!r} -> {new!r}", dict(pdf_text=flat.replace(old, new, 1)), ("A2", "A3", "A4")),
        ("T2 home path planted", dict(extra_leak="see " + "/" + "Users" + "/someone/secret.txt"), ("A6",)),
        ("T3 e-mail planted", dict(extra_leak="write to someone" + chr(64) + "example.org"), ("A6",)),
        ("T4 token planted", dict(extra_leak="token " + "".join("aB3dE5gH7j"[i % 10] for i in range(36))), ("A6",)),
        (f"T5 fact {f0['id']} altered to {f0['printed']!r}", dict(facts=bad_facts), ("A1",)),
        (f"T6 Lean literal {lit} changed", dict(lean_text=lean.replace(f"({lit} : ℚ)", f"({lit}1 : ℚ)", 1)), ("A7",)),
    ]
    out, nbite = [f"{KIT} audit twins; kappa = 1/2 FITTED; footings never pooled"], 0
    for name, kw, must in twins:
        R, _ = A.audit(**kw)
        failed = [n.split()[0] for n, ok in R if not ok]
        if must is None:
            ok = not failed
            out.append(("PASS " if ok else "FAIL ") + f"{name}: the audit passes ({len(R)} of {len(R)} checks)" if ok else f"FAIL {name}: failed {failed}")
        else:
            ok = bool(failed) and any(m in failed for m in must)
            out.append(("PASS " if ok else "FAIL ") + f"{name}: audit FAILS as it must (failed {failed}; expected one of {list(must)})")
        nbite += ok
    out.append(f"TWINS: {'PASS' if nbite == len(twins) else 'FAIL'} ({nbite} of {len(twins)} behave as required)")
    s = "\n".join(out) + "\n"
    print(s, end="")
    open(os.path.join(HERE, f"{KIT}_audit_twin.out"), "w").write(s)
    return 0 if nbite == len(twins) else 1


if __name__ == "__main__":
    sys.exit(main())
