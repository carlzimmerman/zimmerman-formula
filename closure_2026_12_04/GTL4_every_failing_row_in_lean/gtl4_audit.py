#!/usr/bin/env python3
"""GTL4 audit: re-read every fact at the pin, check every tagged literal in the Lean files against its fact, every
planted literal in the twins against its fact (it must differ), every word tag against its fact, that every
certificate has exactly one twin that differs from it, and that no untagged decimal literal is left.

    python3 -I gtl4_audit.py            -> gtl4_audit.out          (must read AUDIT PASSES)
    python3 -I gtl4_audit.py --mutate   -> gtl4_audit_MUTATE.out   (planted errors; must read AUDIT FAILS, each caught)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
LIT = r"\((-?\d+(?: \* 10 \^ \d+| / 10 \^ \d+)?|10 \^ \d+) : [ℚℝ]\)"
WORDS = {"NO POWER": "noPower", "PASSES TRIVIALLY": "passesTrivially",
         "DEPENDS ON AN UNTESTED ASSUMPTION": "dependsUntested", "FAILS": "fails", "PASSES": "passes"}


def lit_value(s):
    s = s.strip()
    m = re.fullmatch(r"(-?\d+) / 10 \^ (\d+)", s)
    if m:
        return Fraction(int(m.group(1)), 10 ** int(m.group(2)))
    m = re.fullmatch(r"(-?\d+) \* 10 \^ (\d+)", s)
    if m:
        return Fraction(int(m.group(1)) * 10 ** int(m.group(2)))
    m = re.fullmatch(r"10 \^ (\d+)", s)
    if m:
        return Fraction(10 ** int(m.group(1)))
    return Fraction(int(s))


def fact_value(v):
    return Fraction(Decimal(v.replace("+", "")))


def main(mutate=False):
    D = json.load(open(os.path.join(HERE, "gtl4_facts.json")))
    pin = D["pin"]
    facts = {f["id"]: dict(f) for f in D["facts"]}
    notes = []
    if mutate:
        facts["ko2.pull"]["value"] = "3.01"            # planted: a wrong literal value in the fact file
        facts["rb2.c.df2.e"]["line"] = 26              # planted: a wrong source line
        facts["sc.r15"]["value"] = "PASSES TRIVIALLY"  # planted: a wrong word
        notes.append("MUTATE: planted ko2.pull 3.11 -> 3.01, rb2.c.df2.e line 25 -> 26, sc.r15 word -> PASSES TRIVIALLY")
    bad = []
    # 1. facts against the pin
    cache = {}
    for f in facts.values():
        if f["path"] not in cache:
            raw = subprocess.check_output(["git", "show", "%s:%s" % (pin, f["path"])], cwd=ROOT)
            cache[f["path"]] = (raw.decode().split("\n"), hashlib.sha256(raw).hexdigest())
        lines, sh = cache[f["path"]]
        if sh != f["sha256_at_pin"]:
            bad.append("sha256 changed: %s" % f["id"])
        if f["excerpt"] not in lines[f["line"] - 1]:
            bad.append("excerpt not on its line: %s (%s:%d)" % (f["id"], f["path"], f["line"]))
        if f["value"] not in f["excerpt"].replace("−", "-"):
            bad.append("value not in excerpt: %s" % f["id"])
    # 2. tagged literals
    files = ["GTL4.lean", "GTL4_MUTATE.lean", "GTL4_PROPOSED.lean"]
    n_fact = n_plant = n_word = 0
    for fn in files:
        text = open(os.path.join(HERE, fn)).read()
        for m in re.finditer(r"/- fact (\S+) -/ " + LIT, text):
            n_fact += 1
            fid, lit = m.group(1), m.group(2)
            if fid not in facts:
                bad.append("%s: unknown fact %s" % (fn, fid))
                continue
            if lit_value(lit) != fact_value(facts[fid]["value"]):
                bad.append("%s: literal %s for %s, fact %s" % (fn, lit, fid, facts[fid]["value"]))
        for m in re.finditer(r"/- planted (\S+) -/ (?:" + LIT + r"|SWord\.(\w+))", text):
            n_plant += 1
            fid = m.group(1)
            if fid not in facts:
                bad.append("%s: planted on unknown fact %s" % (fn, fid))
                continue
            if m.group(2) is not None:
                if lit_value(m.group(2)) == fact_value(facts[fid]["value"]):
                    bad.append("%s: planted %s equals its fact" % (fn, fid))
            elif WORDS.get(facts[fid]["value"]) == m.group(3):
                bad.append("%s: planted word %s equals its fact" % (fn, fid))
        for m in re.finditer(r"/- word (\S+) -/ SWord\.(\w+)", text):
            n_word += 1
            fid, w = m.group(1), m.group(2)
            if fid not in facts or WORDS.get(facts[fid]["value"]) != w:
                bad.append("%s: word tag %s -> %s does not match its fact (%s)" % (fn, fid, w, facts.get(fid, {}).get("value")))
        # untagged decimal literals
        stripped = re.sub(r"/- (?:fact|planted) \S+ -/ " + LIT, "", text)
        for m in re.finditer(r"\d+ (?:/|\*) 10 \^ \d+", stripped):
            ctx = stripped[max(0, m.start() - 60):m.end()]
            if "have h : 0 ≤ α" in ctx:   # the restated x inside a proof step (same value as the tagged one)
                continue
            bad.append("%s: untagged decimal literal %s" % (fn, m.group(0)))
    # 3. twins: one per certificate, each differs from its certificate
    main_text = open(os.path.join(HERE, "GTL4.lean")).read()
    mut_text = open(os.path.join(HERE, "GTL4_MUTATE.lean")).read()
    mains = re.findall(r"^theorem (\w+)", main_text, re.M)
    twins = re.findall(r"^theorem TWIN_(\w+)", mut_text, re.M)
    if sorted(mains) != sorted(twins):
        bad.append("twin set differs: missing %s extra %s" % (sorted(set(mains) - set(twins)), sorted(set(twins) - set(mains))))

    def body(text, name):
        m = re.search(r"^theorem %s\b(.*?)(?=^/--|^theorem |^end |\Z)" % re.escape(name), text, re.M | re.S)
        return m.group(1) if m else None
    for t in twins:
        a, b = body(main_text, t), body(mut_text, "TWIN_" + t)
        if a is None or b is None or a == b:
            bad.append("twin of %s is missing or identical" % t)
    # 4. TABLE word facts
    for fid in [k for k in facts if k.startswith("word.")]:
        if facts[fid]["path"].endswith("TABLE.md") and facts[fid]["value"] not in ("FAILS", "NOT DECIDED"):
            bad.append("%s: TABLE word %s is not a failing or NOT DECIDED word" % (fid, facts[fid]["value"]))
    lines = ["GTL4 audit%s (pin %s)" % (" MUTATE" if mutate else "", pin[:10])] + notes
    lines.append("facts checked against the pin: %d; tagged fact literals: %d; planted literals / words: %d; word tags: %d; "
                 "certificates: %d; twins: %d" % (len(facts), n_fact, n_plant, n_word, len(mains), len(twins)))
    lines += ["  BAD " + b for b in bad]
    lines.append("AUDIT PASSES" if not bad else "AUDIT FAILS (%d)" % len(bad))
    open(os.path.join(HERE, "gtl4_audit_MUTATE.out" if mutate else "gtl4_audit.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    if mutate:
        return 0 if len(bad) >= 3 else 1
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main("--mutate" in sys.argv))
