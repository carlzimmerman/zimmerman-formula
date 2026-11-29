#!/usr/bin/env python3
"""FBC1 audit: check the certificate, its twin and its axiom listing by script, not by eye.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Reads only files beside this script. Prints one line per check and a final count; exit 0 only if all pass.
Run: python3 fbc1_audit.py            (after fbc1_build.py and run_compile.sh)
     python3 fbc1_audit.py --mutate   (self-test: every check must FAIL on a damaged copy of its input)
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
HOME = "/" + "Users" + "/"          # built from parts: never write the literal token in a checker
HOME2 = "/" + "home" + "/"
FORBIDDEN = ["sorry", "admit", "native_decide", "axiom ", "unsafe ", "opaque ", "implemented_by", "decide +kernel",
             "set_option"]
DECL = re.compile(r"^(private )?theorem ([A-Za-z0-9_']+)", re.M)


def read(name):
    return open(os.path.join(HERE, name), encoding="utf-8").read()


def load():
    return {
        "src": read("FBC1.lean"),
        "twin": read("FBC1_MUTATE.lean"),
        "axsrc": read("FBC1_AXIOMS.lean"),
        "c": read("compile.txt"),
        "cm": read("compile_MUTATE.txt"),
        "ca": read("compile_AXIOMS.txt"),
        "map": json.loads(read("fbc1_mutants.json")),
        "note": read("RESULT.md"),
        "sweep": read("existing_certificates_recompile.txt"),
    }


def strip_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--.*", "", text)


def checks(d):
    out = []

    def add(name, ok, detail=""):
        out.append((name, bool(ok), detail))

    src, twin, cm, ca, mp = d["src"], d["twin"], d["cm"], d["ca"], d["map"]
    decls = DECL.findall(src)
    names = [n for _p, n in decls]
    public = [n for p, n in decls if not p]
    private = [n for p, n in decls if p]

    # 1 the source
    code = strip_comments(src)
    bad = [w for w in FORBIDDEN if w in code]
    add("source: no sorry, admit, added axiom, native_decide, unsafe, opaque or set_option", not bad, str(bad))
    add("source: theorem names are distinct", len(set(names)) == len(names))
    m = re.search(r"CONTENTS \((\d+) theorems, and (\w+) private helper lemmas: ([^)]*)\)", src)
    words = {"one": 1, "two": 2, "three": 3, "four": 4, "five": 5, "six": 6}
    listed = [x.strip() for x in m.group(3).split(",")] if m else []
    add("source: the header's counts and helper names equal the declarations",
        bool(m) and int(m.group(1)) == len(public) and words.get(m.group(2)) == len(private)
        and sorted(listed) == sorted(private),
        f"header {m.group(1) if m else None} / {m.group(2) if m else None}, public {len(public)}, private {private}")
    add("source: the open item is a structure, never a theorem or an axiom",
        "structure StandingEndState" in src and "theorem StandingEndState" not in src)
    add("source: the standing line is present", "kappa = 1/2 FITTED; not theory closed" in src)

    # 2 the certificate's compile
    add("compile.txt: Lean printed nothing and exited 0", d["c"].strip() == "exit 0", repr(d["c"][:80]))

    # 3 the axioms
    add("compile_AXIOMS.txt: last line is exit 0", ca.rstrip("\n").split("\n")[-1] == "exit 0")
    flat = ca.replace("\n  ", " ")
    found = {}
    for mm in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", flat):
        short = mm.group(1).split(".")[-1]
        found[short] = {a.strip() for a in mm.group(2).split(",") if a.strip()}
    add("axioms: every theorem is listed", all(n in found for n in names),
        str([n for n in names if n not in found]))
    worst = {n: sorted(a - ALLOWED_AXIOMS) for n, a in found.items() if a - ALLOWED_AXIOMS}
    add("axioms: none beyond propext, Classical.choice, Quot.sound (so no sorryAx)", not worst, str(worst))
    add("axioms: no error and no warning in the listing's compile", "error" not in ca and "warning" not in ca)
    head_src = src[: src.rindex("\nend FBC1")].rstrip("\n")
    add("axiom listing: its text before the #print lines is FBC1.lean unchanged", d["axsrc"].startswith(head_src))

    # 4 the twin
    add("compile_MUTATE.txt: last line is exit 1", cm.rstrip("\n").split("\n")[-1] == "exit 1")
    add("twin: its text before the mutants is FBC1.lean unchanged", twin.startswith(head_src))
    ranges = mp["ranges"]
    add("twin: one mutant per theorem", sorted(ranges) == sorted("M_" + n for n in names),
        f"{len(ranges)} mutants, {len(names)} theorems")
    errs = [int(x) for x in re.findall(r"FBC1_MUTATE\.lean:(\d+):\d+: error", cm)]
    first = mp["first_mutant_line"]
    add("twin: no error above the first mutant (the unchanged part still compiles)",
        bool(errs) and min(errs) >= first, f"first error line {min(errs) if errs else None}, first mutant {first}")
    outside = [e for e in errs if not any(a <= e <= b for a, b in ranges.values())]
    add("twin: every error lies inside a mutant", not outside, str(outside[:5]))
    silent = [k for k, (a, b) in ranges.items() if not any(a <= e <= b for e in errs)]
    add("twin: every mutant fails (an error inside its own lines)", not silent, str(silent))
    tl = twin.split("\n")
    mism = [k for k, (a, _b) in ranges.items() if not tl[a - 1].startswith("theorem " + k)]
    add("twin: each recorded range starts at its mutant's theorem line", not mism, str(mism))
    add("twin: no warning that a mutant was accepted with sorry", "declaration uses 'sorry'" not in cm
        and "declaration uses `sorry`" not in cm)

    # 5 the note says what the outputs say
    note, sweep = d["note"], d["sweep"]
    add("RESULT.md: its theorem and mutant counts are the compiled ones",
        f"{len(public)} theorems, compile exit 0" in note and f"{len(ranges)} of {len(ranges)} mutants fail" in note
        and f"{len(errs)} errors, every one inside a mutant" in note
        and f"each of the {len(names)} declarations" in note)
    tot = sweep.rstrip("\n").split("\n")[-1].split("\t")
    nfiles = int(tot[1].split()[1]); nok = int(tot[2].split()[-1]); nthm = int(tot[3].split()[-1])
    rows = [ln for ln in sweep.split("\n") if ln.startswith(("../../", "QX", "MK", "GRW"))]
    add("recompile: every listed certificate exits 0 with no error and no sorry",
        tot[0] == "TOTAL" and nfiles == nok == len(rows) and tot[4] == "errors 0" and tot[5] == "sorry 0"
        and all("\texit 0\t" in ln for ln in rows), str(tot))
    add("RESULT.md: its recompile counts are the recompile file's",
        f"{nfiles} files, {nok} exit 0, {nthm} theorems and lemmas" in note
        and f"The {nfiles} certificate files" in note)
    add("RESULT.md: the standing line and the label's two halves are present",
        "kappa = 1/2 FITTED; not theory closed. Adopts nothing." in note
        and "CERTIFIED as mathematics" in note and "NO COMPLETION as physics" in note)

    # 6 hygiene
    allout = d["c"] + cm + ca + src + twin + note + sweep
    add("no home path in the source or the outputs", HOME not in allout and HOME2 not in allout)
    return out, len(public), len(private), len(errs)


def mutate(d):
    """Each damaged input must make at least one check fail."""
    src0 = d["src"]
    k = next(iter(d["map"]["ranges"]))
    a, b = d["map"]["ranges"][k]
    cases = {
        "a sorry in the source": dict(d, src=src0.replace("linear_combination (1 / 4) * hs", "sorry", 1)),
        "an added axiom in the source": dict(d, src=src0 + "\naxiom kappa_derived : True\n"),
        "a wrong header count": dict(d, src=re.sub(r"CONTENTS \((\d+)", lambda mm: f"CONTENTS ({int(mm.group(1)) + 1}", src0, count=1)),
        "the open item made a theorem": dict(d, src=src0.replace("structure StandingEndState", "theorem StandingEndState", 1)),
        "an error in the certificate's compile": dict(d, c="FBC1.lean:1:1: error: x\nexit 1\n"),
        "a sorryAx in the axiom listing": dict(d, ca=d["ca"].replace("[propext, Classical.choice, Quot.sound]",
                                                                      "[propext, sorryAx, Classical.choice, Quot.sound]", 1)),
        "a theorem missing from the axiom listing": dict(d, ca="\n".join(d["ca"].split("\n")[1:])),
        "a twin that compiles": dict(d, cm="exit 0\n"),
        "a mutant that does not fail": dict(d, cm="\n".join(
            ln for ln in d["cm"].split("\n")
            if not any(a <= int(x) <= b for x in re.findall(r"FBC1_MUTATE\.lean:(\d+):\d+: error", ln)))),
        "an error in the unchanged part of the twin": dict(d, cm="../../x/FBC1_MUTATE.lean:60:2: error: y\n" + d["cm"]),
        "a home path in an output": dict(d, cm=d["cm"] + "\n" + HOME + "someone/x\n"),
        "a twin whose first part was edited": dict(d, twin=d["twin"].replace("noncomputable def law", "noncomputable def  law", 1)),
        "a wrong count in the note": dict(d, note=re.sub(r"\d+ of \d+ mutants fail", "1 of 2 mutants fail", d["note"])),
        "a failed file in the recompile": dict(d, sweep=d["sweep"].replace("\texit 0\t", "\texit 1\t", 1)),
        "the label's second half dropped from the note": dict(d, note=d["note"].replace("NO COMPLETION as physics", "", 1)),
    }
    bad = 0
    for label, dd in cases.items():
        res, *_ = checks(dd)
        failed = [n for n, ok, _ in res if not ok]
        ok = bool(failed)
        bad += 0 if ok else 1
        print(("BITES  " if ok else "NO BITE") + f"  {label}" + (f"  -> {failed[0]}" if ok else ""))
    print(f"mutation self-test: {len(cases) - bad} of {len(cases)} damaged inputs are caught")
    return 1 if bad else 0


def main():
    d = load()
    if "--mutate" in sys.argv:
        return mutate(d)
    res, npub, npriv, nerr = checks(d)
    for name, ok, detail in res:
        print(("PASS  " if ok else "FAIL  ") + name + ("" if ok else f"   [{detail}]"))
    npass = sum(1 for _n, ok, _d in res if ok)
    print(f"FBC1: {npub} theorems and {npriv} helper lemmas; certificate exit 0; "
          f"twin {len(d['map']['ranges'])} mutants, {nerr} errors, all inside mutants")
    print(f"audit: {npass} of {len(res)} checks pass")
    return 0 if npass == len(res) else 1


if __name__ == "__main__":
    sys.exit(main())
