#!/usr/bin/env python3
"""PAY1 Lean audit: the certificate compiles clean, every mutant fails inside its own lines, axioms are standard.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Run: python3 pay1_lean_audit.py"""
import json, os, re, sys
H = os.path.dirname(os.path.abspath(__file__))
rd = lambda n: open(os.path.join(H, n), encoding="utf-8").read()
src, twin, c, cm, ca = rd("PAY1.lean"), rd("PAY1_MUTATE.lean"), rd("compile.txt"), rd("compile_MUTATE.txt"), rd("compile_AXIOMS.txt")
mp = json.loads(rd("pay1_lean_mutants.json"))
names = [n for _p, n in re.findall(r"^(private )?theorem ([A-Za-z0-9_']+)", src, re.M)]
code = re.sub(r"--.*", "", re.sub(r"/-.*?-/", "", src, flags=re.S))
res = []
def add(name, ok, detail=""): res.append((name, bool(ok), detail))
add("no sorry, admit, added axiom, native_decide or set_option in the source",
    not any(w in code for w in ("sorry", "admit", "native_decide", "axiom ", "set_option")))
m = re.search(r"CONTENTS \((\d+) theorems, one definition Dvir, and one private helper lemma: sq_lt_imp\)", src)
add("the header's count equals the number of public theorems", bool(m) and int(m.group(1)) == len(names) - 1, str(len(names)))
add("compile.txt: Lean printed nothing and exited 0", c.strip() == "exit 0", repr(c[:80]))
add("compile_AXIOMS.txt ends exit 0 with no error", ca.rstrip("\n").split("\n")[-1] == "exit 0" and "error" not in ca)
found = {mm.group(1).split(".")[-1]: {a.strip() for a in mm.group(2).split(",") if a.strip()}
         for mm in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", ca.replace("\n  ", " "))}
ok_ax = {"propext", "Classical.choice", "Quot.sound"}
add("every theorem is in the axiom listing with standard axioms only",
    all(n in found and not (found[n] - ok_ax) for n in names), str([n for n in names if n not in found]))
add("compile_MUTATE.txt ends exit 1", cm.rstrip("\n").split("\n")[-1] == "exit 1")
head = src[: src.rindex("\nend PAY1")].rstrip("\n")
add("the twin's first part is PAY1.lean unchanged", twin.startswith(head))
errs = [int(x) for x in re.findall(r"PAY1_MUTATE\.lean:(\d+):\d+: error", cm)]
rng = mp["ranges"]
add("one mutant per theorem", sorted(rng) == sorted("M_" + n for n in names))
add("every error lies inside a mutant", bool(errs) and all(any(a <= e <= b for a, b in rng.values()) for e in errs))
add("every mutant fails", all(any(a <= e <= b for e in errs) for a, b in rng.values()),
    str([k for k, (a, b) in rng.items() if not any(a <= e <= b for e in errs)]))
home = "/" + "Users" + "/"
add("no home path in the source or the outputs", home not in src + twin + c + cm + ca)
for n, ok, d in res:
    print(("PASS  " if ok else "FAIL  ") + n + ("" if ok else f"   [{d}]"))
print(f"PAY1 Lean: {len(names) - 1} theorems and 1 helper lemma; twin {len(rng)} mutants, {len(errs)} errors")
print(f"pay1_lean_audit: {sum(1 for _n, ok, _d in res if ok)} of {len(res)} checks pass")
sys.exit(0 if all(ok for _n, ok, _d in res) else 1)
