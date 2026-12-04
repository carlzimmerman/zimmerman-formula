#!/usr/bin/env python3
"""GTL2 audit (FROZEN_CRITERIA section 6).

Checks: (1) every /- fact id -/ literal in GTL2.lean and GTL2_MUTATE.lean equals its fact's value exactly; (2) every
/- src id -/ names a fact; (3) every /- plant id -/ differs from its fact; (4) every fact's excerpt is a verbatim
substring of its line at the pinned commit, <= 20 words, contains value_str, and each file's sha256 at the pin matches;
(5) the Lean L2 equals the sympy-checked L2 string; (6) untagged numerals are structural only; (7) every twin differs
from its theorem; (8) the sympy H1 check holds and its twin bites; (9) the Lean run: certificate exit 0, no sorryAx,
every twin fails. Then a planted-error run: a wrong literal in a copy of the Lean text and a wrong source line in a copy
of the facts must both be caught.
Run: python3 gtl2_audit.py   (writes gtl2_audit.out and gtl2_audit_MUTATE.out)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, os, re, subprocess, hashlib, sys, tempfile
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
from gtl2_build_lean import rat, value_of  # noqa: E402

TAG = re.compile(r"\(/- (fact|plant) ([A-Za-z0-9_]+) -/ (\((-?\d+)(?: / 10 \^ (\d+))? : ℚ\))\)")
SRC = re.compile(r"/- src ([A-Za-z0-9_]+) -/")


def lit_value(m):
    num = Fraction(int(m.group(4)))
    return num / Fraction(10) ** int(m.group(5)) if m.group(5) else num


def show(pin, path):
    return subprocess.run(["git", "show", f"{pin}:{path}"], cwd=ROOT, capture_output=True, check=True).stdout


def audit(lean_texts, facts_doc):
    out, ok = [], True
    facts = {f["id"]: f for f in facts_doc["facts"]}
    pin = facts_doc["pin"]

    def chk(name, cond, detail=""):
        nonlocal ok
        ok &= bool(cond)
        out.append(f"{'PASS' if cond else 'FAIL'} {name} {detail}".rstrip())

    # (1)-(3)
    n_fact = n_plant = n_src = 0
    for fname, text in lean_texts.items():
        for m in TAG.finditer(text):
            kind, fid = m.group(1), m.group(2)
            if fid not in facts or facts[fid]["value"] is None:
                chk(f"tag {kind} {fid} in {fname}", False, "unknown fact or word fact"); continue
            fv = value_of(facts[fid]["value"])
            if kind == "fact":
                n_fact += 1
                if lit_value(m) != fv:
                    chk(f"literal {fid} in {fname}", False, f"{m.group(3)} != fact {facts[fid]['value']}")
            else:
                n_plant += 1
                if lit_value(m) == fv:
                    chk(f"plant {fid} in {fname}", False, "plant equals the fact")
        for m in SRC.finditer(text):
            n_src += 1
            if m.group(1) not in facts:
                chk(f"src {m.group(1)} in {fname}", False, "unknown fact")
    chk("(1) fact literals", True, f"{n_fact} tagged literals checked")
    chk("(2)-(3) src and plant tags", True, f"{n_src} src tags, {n_plant} plants")
    # (4)
    shas, bad = {}, []
    for fid, f in facts.items():
        raw = show(pin, f["path"])
        shas[f["path"]] = hashlib.sha256(raw).hexdigest()
        line = raw.decode().split("\n")[f["line"] - 1]
        if not (f["excerpt"] in line and len(f["excerpt"].split()) <= 20 and f["value_str"] in f["excerpt"]):
            bad.append(f"{fid} ({f['path']}:{f['line']})")
    chk("(4) facts against pinned lines", not bad, f"{len(facts)} facts; bad: {bad}")
    sha_bad = [p for p, s in shas.items() if facts_doc["sha256"].get(p) != s]
    chk("(4) sha256 at pin", not sha_bad, f"{len(shas)} files; mismatched: {sha_bad}")
    # (5)
    h1src = open(os.path.join(HERE, "gtl2_sympy_h1.py")).read()
    L2s = re.search(r'L2_STRING = "([^"]+)"', h1src).group(1).replace("**", "^")
    for fname, text in lean_texts.items():
        chk(f"(5) L2 in {fname} equals the sympy-checked string", f"  {L2s}\n" in text)
    # (6) untagged numerals in theorem statements and proofs (comments and tagged spans removed)
    allowed = {"0", "1", "2", "4", "6", "10"}
    seen = set()
    for fname, text in lean_texts.items():
        t = re.sub(r"/- claim -/ \d+", " ", SRC.sub(" ", TAG.sub(" ", text)))
        t = re.sub(r"/-.*?-/", " ", t, flags=re.S)
        t = re.sub(r"--[^\n]*", " ", t)
        t = re.sub(r"\(/-.*?\)", " ", t)
        t = re.sub(r"[A-Za-z_][A-Za-z0-9_'.]*", " ", t)
        seen |= set(re.findall(r"\d+(?:\.\d+)?", t))
    stray = sorted(seen - allowed)
    chk("(6) untagged numerals structural", not stray, f"seen {sorted(seen)}; not allowed: {stray}")
    # (7)
    main, twin = lean_texts.get("GTL2.lean", ""), lean_texts.get("GTL2_MUTATE.lean", "")
    names = json.load(open(os.path.join(HERE, "gtl2_theorems.json")))["theorems"]

    def body(text, nm):
        m = re.search(rf"theorem {nm}\b(.*?)(?=\n/--|\nend |\Z)", text, flags=re.S)
        return m.group(1) if m else None
    same = [n for n in names if body(main, n) is None or body(twin, "TWIN_" + n) is None or body(main, n) == body(twin, "TWIN_" + n)]
    chk("(7) every twin differs from its theorem", not same, f"{len(names)} pairs; identical or missing: {same}")
    # (8)
    try:
        h1 = json.load(open(os.path.join(HERE, "gtl2_sympy_h1.json")))
        h1m = json.load(open(os.path.join(HERE, "gtl2_sympy_h1_MUTATE.json")))
        chk("(8) sympy H1 holds; its twin bites", h1["verdict"].startswith("H1 HOLDS") and h1m["verdict"].startswith("TWIN BITES"),
            f"{h1['verdict']} / {h1m['verdict']}")
    except FileNotFoundError as e:
        chk("(8) sympy H1 outputs", False, str(e))
    # (9)
    tw = json.load(open(os.path.join(HERE, "gtl2_twins.json")))
    chk("(9) Lean run", tw["certificate_ok"] and tw["biting"] == tw["total"] == len(names) and not tw["stray"],
        f"certificate exit {tw['certificate_exit']}, sorry-free {tw['certificate_ok']}; twins {tw['biting']}/{tw['total']} fail; stray {tw['stray']}")
    return ok, out


def main():
    texts = {f: open(os.path.join(HERE, f)).read() for f in ("GTL2.lean", "GTL2_MUTATE.lean")}
    facts = json.load(open(os.path.join(HERE, "gtl2_facts.json")))
    ok, out = audit(texts, facts)
    out.append("AUDIT PASSES" if ok else "AUDIT FAILS")
    open(os.path.join(HERE, "gtl2_audit.out"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))
    # planted-error run
    bad_texts = dict(texts)
    good = f"(/- fact G5_slip_alt -/ {rat('5.87e-15')})"
    assert good in bad_texts["GTL2.lean"]
    bad_texts["GTL2.lean"] = bad_texts["GTL2.lean"].replace(good, f"(/- fact G5_slip_alt -/ {rat('5.78e-15')})", 1)
    ok1, out1 = audit(bad_texts, facts)
    with tempfile.TemporaryDirectory() as td:
        pf = os.path.join(td, "facts_planted.json")
        subprocess.run([sys.executable, "-B", os.path.join(HERE, "gtl2_sources.py"), "--facts", pf, "--plant"],
                       capture_output=True)
        planted = json.load(open(pf))
    ok2, out2 = audit(texts, planted)
    caught1 = (not ok1) and any("literal G5_slip_alt" in l for l in out1)
    caught2 = (not ok2) and any("G5_slip_alt" in l and l.startswith("FAIL (4)") for l in out2)
    mo = ["Planted run 1: wrong literal (G5_slip_alt 5.87e-15 -> 5.78e-15 in a copy of GTL2.lean)"] + \
         [l for l in out1 if l.startswith("FAIL")] + [f"caught: {caught1}", "",
         "Planted run 2: wrong source line (G5_slip_alt read from qx19.out line 25 instead of 26, in a copy of the facts)"] + \
         [l for l in out2 if l.startswith("FAIL")] + [f"caught: {caught2}", "",
         "BOTH PLANTED ERRORS CAUGHT" if caught1 and caught2 else "A PLANTED ERROR WAS NOT CAUGHT"]
    open(os.path.join(HERE, "gtl2_audit_MUTATE.out"), "w").write("\n".join(mo) + "\n")
    print("\n".join(mo))
    final_ok = ok and caught1 and caught2
    with open(os.path.join(HERE, "gtl2_audit.out"), "a") as fh:
        fh.write(f"planted errors caught: {caught1 and caught2}\nAUDIT {'PASSES' if final_ok else 'FAILS'} (with the planted run)\n")
    sys.exit(0 if final_ok else 1)


if __name__ == "__main__":
    main()
