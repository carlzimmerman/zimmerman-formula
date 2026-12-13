#!/usr/bin/env python3
# QW5_GATE_PATHS checker. Reads a gate_paths JSON and enforces the frozen criteria.
# Exit 0 = the file compiles (all rules hold). Exit 1 = at least one frozen rule fired.
# Usage: python3 -B gate_paths_check.py [path-to-json]
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
import json
import os
import re
import sys

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

LEAF = ["G0a", "G0b", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9",
        "G10a", "G10b", "G10c", "G10d", "G11a", "G11b", "G11c", "G12",
        "G13a", "G13b", "G13c", "G13d", "G14", "G15", "G16"]
TOP = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9",
       "G10", "G11", "G12", "G13", "G14", "G15", "G16"]

# the record's frozen words; a file that differs fails T1
EXPECTED = {
    "G0a": ("PASSES", "PASSES"), "G0b": ("NO-GO (PROVEN)", "NO-GO (PROVEN)"),
    "G1": ("PASSES", "PASSES"), "G2": ("FAILS", "FAILS"), "G3": ("PASSES", "PASSES"),
    "G4": ("PASSES", "PASSES"), "G5": ("PASSES", "PASSES"), "G6": ("PASSES", "PASSES"),
    "G7": ("PASSES", "PASSES"), "G8": ("PASSES", "PASSES"), "G9": ("PASSES", "PASSES"),
    "G10a": ("PASSES", "PASSES"), "G10b": ("NOT DECIDED (RED TEAM)", "PASSES"),
    "G10c": ("FAILS", "FAILS"), "G10d": ("NOT DECIDED (RED TEAM)", "NOT DECIDED (RED TEAM)"),
    "G11a": ("FAILS", "FAILS"), "G11b": ("NOT DECIDED", "NOT DECIDED"),
    "G11c": ("PASSES", "PASSES"), "G12": ("PASSES", "PASSES"),
    "G13a": ("FAILS", "FAILS"), "G13b": ("NOT DECIDED", "NOT DECIDED"),
    "G13c": ("NOT DECIDED", "NOT DECIDED"), "G13d": ("NOT DECIDED", "NOT DECIDED"),
    "G14": ("PASSES", "PASSES"), "G15": ("NOT DECIDED", "NOT DECIDED"),
    "G16": ("NOT DECIDED", "NOT DECIDED"),
}
PARENT_EXPECTED = {"G0": ("NO-GO (PROVEN)", "NO-GO (PROVEN)"), "G10": ("FAILS", "FAILS"),
                   "G11": ("FAILS", "FAILS"), "G13": ("FAILS", "FAILS")}
PARENT_CARRIES = {"G0": ("G0a", "G0b"), "G10": ("G10a", "G10b", "G10c", "G10d"),
                  "G11": ("G11a", "G11b", "G11c"),
                  "G13": ("G13a", "G13b", "G13c", "G13d")}

ALLOWED_WORDS = {"PASSES", "FAILS", "NOT DECIDED", "NOT DECIDED (RED TEAM)", "NO-GO (PROVEN)", "RETIRED"}
ALLOWED_STATUS = {"live", "scoped", "data-only"}
ING_STATUS = {"DERIVED", "DERIVED-SLICE", "POSTULATED", "RULED-OUT", "DATA", "RECORD-DECISION"}
RULED_OUT = ["aether vector", "second scalar", "new W", "gated cold component",
             "velocity-keyed stiffness", "mean-field", "kappa-modulus", "GAS1", "ELA1",
             "class F repair", "form-B-G"]

fails = []


def fail(rule, msg):
    fails.append("%s: %s" % (rule, msg))


def num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def close(a, b, tol=1e-9):
    if a == b:
        return True
    if a == 0 or b == 0:
        return abs(a - b) <= tol
    return abs(a - b) <= tol * max(abs(a), abs(b))


def walk_strings(obj, path="doc"):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from walk_strings(v, path + "." + str(k))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from walk_strings(v, path + "[%d]" % i)
    elif isinstance(obj, str):
        yield path, obj


def main(path):
    with open(path) as f:
        d = json.load(f)
    name = os.path.basename(path)

    # R1 schema
    for key in ["lane", "wave", "frozen_criteria", "footings", "tally", "rows", "parents", "paths", "verdict", "termination"]:
        if key not in d:
            fail("R1-schema", "missing top-level key " + key)
    if d.get("termination") != TERM:
        fail("R1-termination", "termination line differs")

    # R2 row inventory and words
    rows = d.get("rows", [])
    ids = [r.get("id") for r in rows]
    if sorted(ids) != sorted(LEAF):
        fail("R2-inventory", "leaf ids differ: %s" % (sorted(set(ids) ^ set(LEAF))))
    if len(ids) != len(set(ids)):
        fail("R2-duplicate", "duplicate row id")
    for r in rows:
        rid = r.get("id")
        if rid not in EXPECTED:
            continue
        got = (r.get("word_can"), r.get("word_alt"))
        if got != EXPECTED[rid]:
            fail("T1-gate-word", "%s word %s vs record %s" % (rid, got, EXPECTED[rid]))
        for w in got:
            if w not in ALLOWED_WORDS:
                fail("R2-word-vocab", "%s word %r not in the allowed set" % (rid, w))
        for fld in ["observable", "frozen_rule", "measured", "requirement", "record_file", "status", "direction"]:
            if not r.get(fld):
                fail("R6-missing-field", "%s lacks %s" % (rid, fld))
        if not str(r.get("record_file", "")).endswith(".md") and not str(r.get("record_file", "")).endswith(".out"):
            fail("R6-citation", "%s record_file is not a record file: %r" % (rid, r.get("record_file")))
        if r.get("status") not in ALLOWED_STATUS:
            fail("R2-status", "%s status %r" % (rid, r.get("status")))
        # T4: line present requires both footings
        if r.get("line") is not None and not (num(r.get("m_can")) and num(r.get("m_alt"))):
            fail("T4-pooled-footing", "%s has a line but not both footing numbers" % rid)
        # T5 arithmetic
        if r.get("line") is not None and num(r.get("m_can")):
            ln = r["line"]
            if not close(r.get("gap_can"), ln - r["m_can"]):
                fail("T5-arithmetic", "%s gap_can %r vs line-measured %r" % (rid, r.get("gap_can"), ln - r["m_can"]))
            if r["m_can"] != 0 and not close(r.get("ratio_can"), ln / r["m_can"]):
                fail("T5-arithmetic", "%s ratio_can %r vs %r" % (rid, r.get("ratio_can"), ln / r["m_can"]))
            if r.get("direction") == "at_most":
                sf, mg = max(r["m_can"] - ln, 0.0), max(ln - r["m_can"], 0.0)
            else:
                sf, mg = max(ln - r["m_can"], 0.0), max(r["m_can"] - ln, 0.0)
            if not close(r.get("shortfall_can"), sf):
                fail("T5-arithmetic", "%s shortfall_can %r vs %r" % (rid, r.get("shortfall_can"), sf))
            if not close(r.get("margin_can"), mg):
                fail("T5-arithmetic", "%s margin_can %r vs %r" % (rid, r.get("margin_can"), mg))
        line_alt = r.get("line_alt", r.get("line"))
        if line_alt is not None and num(r.get("m_alt")):
            if not close(r.get("gap_alt"), line_alt - r["m_alt"]):
                fail("T5-arithmetic", "%s gap_alt %r" % (rid, r.get("gap_alt")))

    # R3 parents
    for p in d.get("parents", []):
        pid = p.get("id")
        if pid not in PARENT_EXPECTED:
            fail("R3-parent", "unknown parent %r" % pid)
            continue
        if (p.get("word_can"), p.get("word_alt")) != PARENT_EXPECTED[pid]:
            fail("T1-gate-word", "%s parent word %s vs record %s" % (pid, (p.get("word_can"), p.get("word_alt")), PARENT_EXPECTED[pid]))
    # parent rule: a parent may not read PASSES while a sub-row is not PASSES
    byid = {r["id"]: r for r in rows}
    for pid, subs in PARENT_CARRIES.items():
        pw = [p for p in d.get("parents", []) if p.get("id") == pid]
        if not pw:
            fail("R3-parent", "missing parent " + pid)
            continue
        if pw[0].get("word_can") == "PASSES" and any(byid[s]["word_can"] != "PASSES" for s in subs):
            fail("R3-parent-rule", "%s reads PASSES with a non-PASSES sub-row" % pid)

    # R4 tally
    t = d.get("tally", {})
    words = {p["id"]: p["word_can"] for p in d.get("parents", [])}
    for r in rows:
        if r["id"] in TOP:
            words[r["id"]] = r["word_can"]
    cnt = {"PASSES": 0, "FAILS": 0, "NOT_DECIDED": 0, "NO_GO": 0, "total": 0}
    for g in TOP:
        if g not in words:
            fail("T7-tally", "top row %s has no word" % g)
            continue
        w = words[g]
        cnt["total"] += 1
        if w == "PASSES":
            cnt["PASSES"] += 1
        elif w == "FAILS":
            cnt["FAILS"] += 1
        elif w.startswith("NOT DECIDED"):
            cnt["NOT_DECIDED"] += 1
        elif w.startswith("NO-GO"):
            cnt["NO_GO"] += 1
        else:
            fail("T7-tally", "unclassified top word %s = %r" % (g, w))
    for k in cnt:
        if t.get(k) != cnt[k]:
            fail("T7-tally", "tally %s %r vs recomputed %r" % (k, t.get(k), cnt[k]))

    # R5 paths
    paths = d.get("paths", [])
    if not paths:
        fail("R5-paths", "no paths")
    for p in paths:
        pid = p.get("id")
        for fld in ["name", "summary", "ingredients", "gates_moved", "passes_at_risk", "n_postulates", "falsifier", "falsifiability", "coverage", "rank"]:
            if fld not in p:
                fail("R5-field", "%s lacks %s" % (pid, fld))
            elif fld in ("name", "summary", "falsifier") and not p.get(fld):
                fail("R5-field", "%s has an empty %s" % (pid, fld))
        if p.get("falsifiability") not in (0, 1, 2):
            fail("R5-falsifiability", "%s grade %r" % (pid, p.get("falsifiability")))
        # ingredients
        npst = 0
        for i in p.get("ingredients", []):
            st = i.get("status")
            if st not in ING_STATUS:
                fail("R5-ing-status", "%s ingredient %r status %r" % (pid, i.get("name"), st))
            if st in ("DERIVED", "DERIVED-SLICE") and not str(i.get("cite", "")).strip():
                fail("T2-uncited-derived", "%s ingredient %r is %s without a citation" % (pid, i.get("name"), st))
            if st == "DERIVED-SLICE" and not str(i.get("slice", "")).strip():
                fail("T2-uncited-derived", "%s ingredient %r has no named slice" % (pid, i.get("name")))
            if st == "POSTULATED":
                if not str(i.get("falsifier", "")).strip() and not str(p.get("falsifier", "")).strip():
                    fail("R5-postulate-falsifier", "%s ingredient %r has no falsifier" % (pid, i.get("name")))
                npst += max(1, int(i.get("params", 0)))
        if npst != p.get("n_postulates"):
            fail("R5-postulate-count", "%s n_postulates %r vs recomputed %r" % (pid, p.get("n_postulates"), npst))
        # T3 ruled-out doors: a path proposes them in its name/summary/ingredient names
        scan = [p.get("name", ""), p.get("summary", "")] + [i.get("name", "") for i in p.get("ingredients", [])]
        for s in scan:
            low = s.lower()
            for door in RULED_OUT:
                if door.lower() in low:
                    fail("T3-ruled-out-door", "%s names %r in %r" % (pid, door, s[:80]))
        # coverage
        cov = sum(1 for g in p.get("gates_moved", []) if g.get("to_word") == "PASSES")
        if cov != p.get("coverage"):
            fail("R5-coverage", "%s coverage %r vs recomputed %r" % (pid, p.get("coverage"), cov))
        # gate ids in gates_moved exist
        for g in p.get("gates_moved", []):
            if g.get("gate") not in EXPECTED and g.get("gate") not in PARENT_EXPECTED:
                fail("R5-gate-id", "%s moves unknown row %r" % (pid, g.get("gate")))
            if not g.get("number"):
                fail("R5-gate-number", "%s move %s has no number" % (pid, g.get("gate")))

    # R6 rank: recompute the frozen lexicographic order
    key = lambda p: (-p.get("coverage", 0), p.get("n_postulates", 0),
                     len(p.get("passes_at_risk", [])), -p.get("falsifiability", 0), p.get("id", ""))
    order = sorted(paths, key=key)
    for i, p in enumerate(order, 1):
        if p.get("rank") != i:
            fail("T7-rank", "%s rank %r vs recomputed %d" % (p.get("id"), p.get("rank"), i))
    # stored coverage must also order the file
    stored = [p.get("rank") for p in paths]
    if stored != list(range(1, len(paths) + 1)):
        fail("T7-rank", "stored ranks are not 1..n in file order")

    # R7 verdict
    v = d.get("verdict", {})
    if v.get("word") not in ("SINGLE PATH EXISTS", "INCOMPATIBILITY", "OPEN"):
        fail("R7-verdict", "verdict word %r" % v.get("word"))
    if v.get("word") == "INCOMPATIBILITY" and not v.get("pairs"):
        fail("R7-verdict", "INCOMPATIBILITY without pairs")
    for pair in v.get("pairs", []):
        for fld in ["name", "a", "b", "number", "scope"]:
            if not pair.get(fld):
                fail("R7-pair", "pair lacks %s" % fld)

    # R8 no absolute paths, no network claim. The detector token is built at run time so the
    # checker's own source carries no absolute-path literal.
    abs_home = os.sep + "Us" + "ers" + os.sep
    for pth, s in walk_strings(d):
        if abs_home in s or "file://" in s or s.startswith("/"):
            fail("R8-absolute-path", "%s = %r" % (pth, s[:80]))
        if "http://" in s or "https://" in s:
            fail("R8-network", "%s = %r" % (pth, s[:80]))

    # R9 termination line in every committed .md beside the checker
    base = os.path.dirname(os.path.abspath(__file__))
    for md in ["FROZEN_CRITERIA.md", "REPORT.md", "DEPARTURES.md", "SOURCES.md"]:
        fp = os.path.join(base, md)
        if os.path.exists(fp):
            txt = open(fp).read().rstrip()
            if not txt.endswith(TERM):
                fail("R9-termination", "%s does not end with the termination line" % md)

    if fails:
        print("CHECK FAIL (%d rule fires) on %s" % (len(fails), name))
        for f in fails:
            print("  " + f)
        return 1
    print("CHECK PASS on %s: %d rows, %d parents, %d paths, tally %d/%d/%d/%d"
          % (name, len(rows), len(d.get("parents", [])), len(paths),
             t.get("PASSES"), t.get("FAILS"), t.get("NOT_DECIDED"), t.get("NO_GO")))
    return 0


if __name__ == "__main__":
    target = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "gate_paths.json")
    sys.exit(main(target))
