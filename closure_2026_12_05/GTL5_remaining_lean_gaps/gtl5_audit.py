#!/usr/bin/env python3
"""GTL5 audit: every tagged literal in GTL5.lean equals its fact; every fact re-reads from its source line (record files
at the pin, this lane's run outputs by sha256); every TWIN_ in GTL5_MUTATE.lean is its main theorem with only planted
literals changed (and at least one planted literal differs from its fact); no untagged decimal literal outside the
listed structural ones.

A certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
data or the code that produced them.

    python3 -I gtl5_audit.py            -> gtl5_audit.out         (exit 0 iff AUDIT PASSES)
    python3 -I gtl5_audit.py --mutate   -> gtl5_audit_MUTATE.out  (planted errors; exit 0 iff the audit catches all)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import os
import re
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gtl5_sources as SRC  # noqa: E402

MUT = "--mutate" in sys.argv
TAG = re.compile(r"\(/- (fact|planted) ([A-Za-z0-9_.\-]+) -/ \((-?\d+)(?: / 10 \^ (\d+))? : ℚ\)\)")
STRUCT = {"1 / 10 ^ 12", "5 / 10 ^ 3"}


def val(num, exp):
    return Fraction(int(num), 10 ** int(exp)) if exp else Fraction(int(num))


def decls(text, prefix=""):
    """name -> statement text (from 'theorem name' to ':= by'), docstrings excluded"""
    out = {}
    for m in re.finditer(r"^theorem (%s[A-Za-z0-9_]+)(.*?):= by" % prefix, text, re.S | re.M):
        out[m.group(1)] = m.group(2)
    return out


def audit(lean, mut, facts_override=None):
    errs, notes = [], []
    run_facts = []
    rf = os.path.join(HERE, "gtl5_run_facts.json")
    if os.path.exists(rf):
        run_facts = [tuple(x) for x in json.load(open(rf))]
    if facts_override:
        SRC.F[:] = facts_override
    facts, ferrs = SRC.main(run_facts)
    errs += ["source: " + e for e in ferrs]
    stored = {f["id"]: f for f in json.load(open(os.path.join(HERE, "gtl5_facts.json")))["facts"]}
    fv = {f["id"]: f for f in facts}
    for fid, f in fv.items():
        s = stored.get(fid)
        if s is None or s["sha256"] != f["sha256"] or s["value"] != f["value"] or s["line"] != f["line"]:
            errs.append("fact %s differs from gtl5_facts.json (value, line or sha256)" % fid)
    ntag = 0
    for m in TAG.finditer(lean):
        kind, fid, num, exp = m.groups()
        if kind != "fact":
            errs.append("planted tag in the main file: %s" % fid)
            continue
        ntag += 1
        if fid not in fv:
            errs.append("unknown fact %s" % fid)
            continue
        if val(num, exp) != Fraction(fv[fid]["value"]):
            errs.append("literal for %s is %s, fact says %s" % (fid, val(num, exp), fv[fid]["value"]))
    stripped = TAG.sub("", lean)
    stripped = re.sub(r"/-.*?-/", "", stripped, flags=re.S)
    for m in re.finditer(r"\d+ / 10 \^ \d+", stripped):
        if m.group(0) not in STRUCT:
            errs.append("untagged literal %s" % m.group(0))
    main = decls(lean)
    twins = decls(mut, "TWIN_")
    nplant = 0
    for name, body in main.items():
        tb = twins.get("TWIN_" + name)
        if tb is None:
            errs.append("no twin for %s" % name)
            continue
        planted = [(fid, val(n, e)) for k, fid, n, e in TAG.findall(tb) if k == "planted"]
        if not planted:
            errs.append("twin of %s plants nothing" % name)
        for fid, v in planted:
            nplant += 1
            if fid in fv and v == Fraction(fv[fid]["value"]):
                errs.append("twin of %s plants the fact's own value for %s" % (name, fid))

        def restore(mm):
            k, fid, n, e = mm.groups()
            if k == "planted" and fid in fv:
                return "(/- fact %s -/ %s)" % (fid, "(%s : ℚ)" % _lit(fv[fid]["value"]))
            return mm.group(0)
        if TAG.sub(restore, tb) != body:
            errs.append("twin of %s differs from it beyond the planted literals" % name)
    for t in twins:
        if t[5:] not in main:
            errs.append("twin %s has no main theorem" % t)
    for fid, w in (("word.r36", "FAILS"), ("word.g10c", "FAILS"), ("word.g11b", "NOT DECIDED")):
        if fv.get(fid, {}).get("value") != w:
            errs.append("word %s is not %s" % (fid, w))
    notes.append("%d facts re-read; %d tagged literals; %d theorems, %d twins, %d planted literals" %
                 (len(fv), ntag, len(main), len(twins), nplant))
    return errs, notes


def _lit(v):
    neg = v.startswith("-")
    v = v.lstrip("-")
    if "." in v:
        a, b = v.split(".")
        return "%s%d / 10 ^ %d" % ("-" if neg else "", int(a + b), len(b))
    return "%s%d" % ("-" if neg else "", int(v))


if __name__ == "__main__":
    lean = open(os.path.join(HERE, "GTL5.lean")).read()
    mut = open(os.path.join(HERE, "GTL5_MUTATE.lean")).read()
    hdr = ["GTL5 audit%s. A certificate checks the step from the quoted numbers to the word, not the numbers." %
           (" (MUTATE: planted errors)" if MUT else ""),
           "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.", ""]
    if not MUT:
        errs, notes = audit(lean, mut)
        lines = hdr + notes + ["ERROR " + e for e in errs] + ["AUDIT PASSES" if not errs else "AUDIT FAILS"]
        open(os.path.join(HERE, "gtl5_audit.out"), "w").write("\n".join(lines) + "\n")
        print("\n".join(lines))
        sys.exit(1 if errs else 0)
    # planted errors: (1) a wrong literal, (2) a wrong source line, (3) a wrong word, (4) a twin changed beyond its plant
    plants = []
    l1 = lean.replace("(/- fact rb2j.c.n147.s -/ (11014747819640985 / 10 ^ 17 : ℚ))",
                      "(/- fact rb2j.c.n147.s -/ (11014747819640986 / 10 ^ 17 : ℚ))", 1)
    plants.append(("wrong literal (NGC 147 canonical s_i, last digit)", l1, mut, None))
    F2 = [tuple(x) for x in SRC.F]
    F2 = [(r[0], r[1], r[2], r[3], r[4], r[5] + 1) + tuple(r[6:]) if r[0] == "hiw1.c.corner.f.hi" else r for r in F2]
    plants.append(("wrong source line (hiw1.c.corner.f.hi moved one line)", lean, mut, F2))
    F3 = [tuple(x) for x in SRC.F]
    F3 = [(r[0], "NOT DECIDED") + tuple(r[2:]) if r[0] == "word.r36" else r for r in F3]
    plants.append(("wrong word (row 36 read as NOT DECIDED)", lean, mut, F3))
    m4 = mut.replace("hiwWord (/- fact line.hiw1.explained -/ (-10 / 10 ^ 2 : ℚ)) (/- fact hiw1.a.central.h.hi",
                     "hiwWord (/- fact line.hiw1.explained -/ (-20 / 10 ^ 2 : ℚ)) (/- fact hiw1.a.central.h.hi", 1)
    plants.append(("twin changed beyond its plant (alt HUD line moved in the twin)", lean, m4, None))
    base = [tuple(x) for x in SRC.F]
    lines = hdr[:]
    caught = 0
    for desc, l, m, fo in plants:
        SRC.F[:] = base
        errs, _ = audit(l, m, fo)
        SRC.F[:] = base
        ok = bool(errs)
        caught += ok
        lines.append("%-70s -> %s (%d error%s)" % (desc, "CAUGHT" if ok else "MISSED", len(errs), "" if len(errs) == 1 else "s"))
        lines += ["    " + e for e in errs[:4]]
    lines.append("%d of %d planted errors caught -> %s" % (caught, len(plants),
                 "MUTATE AUDIT PASSES" if caught == len(plants) else "MUTATE AUDIT FAILS"))
    open(os.path.join(HERE, "gtl5_audit_MUTATE.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    sys.exit(0 if caught == len(plants) else 1)
