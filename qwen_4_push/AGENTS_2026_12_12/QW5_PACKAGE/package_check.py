"""QW5_PACKAGE · the checker.

Validates package.json (and every twin/control) against the frozen criteria and the frozen
constants in package_common.py. Exit 0 on the deliverable and on every control; non-zero on every
twin (a twin is a one-field mutation and must fail on content).

Usage:
    python3 -B package_check.py                # package.json + twins/ + twins/controls/
    python3 -B package_check.py <file> [...]   # explicit files
"""

import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import package_common as C  # noqa: E402

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

REQUIRED = ["lane", "wave", "frozen_criteria", "frozen_criteria_commit", "kappa", "share",
            "lstar", "footings", "roster", "roster_size", "combinations", "rows", "baseline",
            "baseline_literal_frozen", "pass_set", "regression_leaves", "items", "numbers",
            "combination_table", "distinct_tallies", "maxima", "packages", "frontier",
            "impossible", "conditional", "owner_decisions", "honest_sentence", "termination"]

ITEM_FIELDS = ["id", "name", "in_roster", "postulates", "decisions", "data", "status",
               "credits", "credits_with", "breaks", "leaf_breaks", "key_conflicts",
               "inherited_conflicts", "buys_note", "falsifier", "falsifiability", "cite",
               "record_file", "doors", "witnessed"]


def subset_of(bits):
    return {C.ROSTER[j] for j, b in enumerate(bits) if b == "1"}


def validate(doc):
    f = []

    def need(cond, msg):
        if not cond:
            f.append(msg)

    for k in REQUIRED:
        need(k in doc, "missing key %s" % k)
    if f:
        return f

    need(doc["lane"] == C.LANE, "lane")
    need(doc["wave"] == C.WAVE, "wave")
    need(doc["kappa"] == "1/2 FITTED", "kappa")
    need(doc["share"] == "5.41 FITTED", "share")
    need(doc["lstar"] == "L* FITTED", "lstar")
    need(doc["termination"] == C.TERMINATION, "termination line")

    ft = doc["footings"]
    need(ft.get("pooled") is False, "footings pooled flag")
    need(ft.get("canonical_a0") == 9.3603e-11 and ft.get("alt_a0") == 1.1312e-10,
         "footings a0 values")

    # ---- rows
    need(len(doc["rows"]) == 17, "row count")
    need([r["id"] for r in doc["rows"]] == [r["id"] for r in C.ROWS], "row ids/order")
    for r, fr in zip(doc["rows"], C.ROWS):
        for k in ("word_can", "word_alt", "requirement", "cls", "carries", "record_file", "cite"):
            need(r.get(k) == fr[k], "row %s field %s" % (r["id"], k))
    need(doc["pass_set"] == C.PASS_SET, "pass set")
    need(doc["regression_leaves"] == C.REGRESSION_LEAVES, "regression leaves")

    # ---- baseline
    b = doc["baseline"]
    words = [r["word_can"] for r in doc["rows"]]
    need(b["passes"] == sum(1 for w in words if w == "PASSES"), "baseline passes count")
    need(b["fails"] == sum(1 for w in words if w == "FAILS"), "baseline fails count")
    need(b["not_decided"] == sum(1 for w in words if w == "NOT DECIDED"), "baseline nd count")
    need(b["no_go"] == sum(1 for w in words if w.startswith("NO-GO")), "baseline no-go count")
    need(b["retired"] == 0, "baseline retired")
    need(b["total"] == 17, "baseline total")
    need((b["passes"], b["fails"], b["not_decided"], b["no_go"]) == (10, 4, 2, 1),
         "baseline is not 10/4/2/1")
    lit = doc["baseline_literal_frozen"]
    need((lit["passes"], lit["fails"], lit["not_decided"]) == (10, 5, 2),
         "literal-frozen baseline")

    # ---- roster and items
    need(doc["roster"] == C.ROSTER, "roster")
    need(doc["roster_size"] == len(C.ROSTER), "roster size")
    need(len(doc["items"]) == len(C.ITEMS), "item count")
    by_id = {it["id"]: it for it in doc["items"]}
    for frozen in C.ITEMS:
        got = by_id.get(frozen["id"])
        need(got is not None, "missing item %s" % frozen["id"])
        if got is None:
            continue
        for k in ITEM_FIELDS:
            need(got.get(k) == frozen[k], "item %s field %s" % (frozen["id"], k))
        if frozen["in_roster"]:
            need(not got["doors"], "item %s names a ruled-out door" % frozen["id"])

    # ---- numbers
    num = {x["id"]: x for x in doc["numbers"]}
    need(len(doc["numbers"]) == len(C.NUMBERS), "number count")
    for fr in C.NUMBERS:
        got = num.get(fr["id"])
        need(got is not None, "missing number %s" % fr["id"])
        if got is None:
            continue
        for k in ("value_can", "value_alt", "footing", "name", "source", "hypothesis"):
            need(got.get(k) == fr[k], "number %s field %s" % (fr["id"], k))
        need(bool(got["source"]), "number %s has no source" % fr["id"])
        need(got["footing"] in ("pair", "both-independent"), "number %s footing tag" % fr["id"])
        if got["footing"] == "both-independent":
            need(got["value_can"] == got["value_alt"], "number %s pooled" % fr["id"])

    # ---- combinations
    table = doc["combination_table"]
    need(len(table) == 512, "combination count")
    need(len({c["id"] for c in table}) == len(table), "duplicate combination ids")
    engine = {}
    for s in C.all_subsets():
        engine[C.id_of(s)] = C.tally(s, generous=True)
    need(set(c["id"] for c in table) == set(engine), "combination id set")
    for c in table:
        t = engine.get(c["id"])
        need(t is not None, "unknown combination %s" % c["id"])
        if t is None:
            continue
        for k in ("passes", "fails", "not_decided", "no_go", "retired", "total", "postulates",
                  "conflicts", "decisions", "data"):
            need(c[k] == t[k], "combination %s cell %s (%s vs %s)"
                 % (c["id"], k, c[k], t[k]))
        need(c["admissible"] == t["admissible"], "combination %s admissible flag" % c["id"])
        need(c["total"] == 17, "combination %s total" % c["id"])
        need(c["passes"] >= 0 and c["fails"] >= 0, "negative cell %s" % c["id"])

    # ---- ranks
    ranked = sorted(table, key=lambda c: (-c["passes"], c["postulates"], c["conflicts"],
                                          c["decisions"], c["id"]))
    for i, c in enumerate(ranked, 1):
        need(c["rank"] == i, "rank of %s is %s, recomputed %d" % (c["id"], c["rank"], i))

    # ---- maxima
    m = doc["maxima"]
    claimed = max(table, key=lambda c: (c["passes"], -c["postulates"], -c["conflicts"], c["id"]))
    need(m["claimed"]["passes"] == claimed["passes"], "claimed max passes")
    need(m["claimed"]["id"] == claimed["id"], "claimed max id")
    adm = [c for c in table if c["admissible"]]
    if adm:
        am = max(adm, key=lambda c: (c["passes"], -c["postulates"], -c["conflicts"], c["id"]))
        need(m["admissible"]["passes"] == am["passes"], "admissible max passes")
        need(m["admissible"]["id"] == am["id"], "admissible max id")
    else:
        f.append("no admissible combination")
    def is_witnessed(bits):
        s = subset_of(bits)
        for i in s:
            if C.item_credits(i, s) and not C.ITEM_BY_ID[i]["witnessed"]:
                return False
        return True

    wit = [c for c in table if is_witnessed(c["id"])]
    wpass = max(c["passes"] for c in wit)
    need(m["witnessed"]["passes"] == wpass, "witnessed max passes")
    need(m["witnessed"]["id"] in [c["id"] for c in wit if c["passes"] == wpass],
         "witnessed max id")
    strict = max(((C.tally(subset_of(c["id"]), False)["passes"], c["id"]) for c in table),
                 key=lambda x: (x[0], x[1]))
    need(m["strict_i2"]["passes"] == strict[0], "strict-i2 max passes")
    bvals = [(c["id"], c["postulates"], C.tally_b(subset_of(c["id"]), True)) for c in table]
    bp = max(v["passes"] for _, _, v in bvals)
    pool = [(i, p, v) for i, p, v in bvals if v["passes"] == bp]
    bid, _, bmax = min(pool, key=lambda x: (x[1], x[0]))
    need(m["convention_b"]["passes"] == bp, "convention-b max passes")
    need(m["convention_b"]["not_decided"] == bmax["not_decided"], "convention-b max nd")
    need(m["convention_b"]["id"] == bid, "convention-b id")

    # ---- impossible / conditional
    need(len(doc["impossible"]) == 1 and doc["impossible"][0]["row"] == "G10c",
         "the strict impossible set must be exactly G10c")
    for im in doc["impossible"]:
        need(not any(im["row"] in engine[c["id"]]["credited"] for c in table),
             "combination credits the impossible row %s" % im["row"])
        need(im["scope"] and im["source"] and im["reachable_only_by"], "impossible entry fields")
        need(im["number_can"] and im["number_alt"], "impossible entry numbers")
    need(len(doc["conditional"]) == 3, "conditional set size")
    need({im["row"] for im in doc["conditional"]} == {"G0b", "G2", "G11a"}, "conditional rows")
    for im in doc["conditional"]:
        need(im["scope"] and im["source"] and im["reachable_only_by"], "conditional entry fields")

    # ---- packages
    need(len(doc["packages"]) >= 4, "package count")
    for p in doc["packages"]:
        t = C.tally(set(p["subset"]), generous=True)
        for k in ("passes", "fails", "not_decided", "no_go", "retired", "postulates",
                  "conflicts", "decisions", "data", "admissible"):
            need(p[k] == t[k], "package %s cell %s" % (p["id"], k))
        need(p["admissible"] == t["admissible"], "package %s admissible" % p["id"])
    pr = sorted(doc["packages"], key=lambda p: (-p["passes"], p["postulates"], p["conflicts"],
                                                p["id"]))
    for i, p in enumerate(pr, 1):
        need(p["rank"] == i, "package rank %s" % p["id"])

    # ---- owner decisions
    dec = {d["id"]: d for d in doc["owner_decisions"]}
    need(set(dec) == set(C.ROSTER), "owner decision ids")
    for iid in C.ROSTER:
        d = dec.get(iid)
        if d is None:
            continue
        with_it = [c for c in table if iid in subset_of(c["id"])]
        without = [c for c in table if iid not in subset_of(c["id"])]
        mw = max(c["passes"] for c in with_it)
        mo = max(c["passes"] for c in without)
        need(d["marginal"] == mw - mo, "marginal of %s (%d vs %d)"
             % (iid, d["marginal"], mw - mo))
        need(d["falsifier"] and d["cite"] and d["record_file"], "decision %s fields" % iid)

    # ---- hygiene
    need(doc["honest_sentence"].find("14/17") >= 0, "honest sentence max")
    for row in ("G0b", "G2", "G10c", "G11a"):
        need(row in doc["honest_sentence"], "honest sentence row %s" % row)
    for k in ("frozen_criteria",):
        need(isinstance(doc[k], str) and not doc[k].startswith("/"), "absolute path in %s" % k)
    for r in doc["rows"]:
        need(not r["record_file"].startswith("/"), "absolute path in row %s" % r["id"])
    for it in doc["items"]:
        need(not it["record_file"].startswith("/"), "absolute path in item %s" % it["id"])
    return f


def main(argv):
    explicit = argv[1:]
    files = explicit or (
        ["package.json"] +
        [p for p in sorted(glob.glob(os.path.join(OUT_DIR, "twins", "*.json")))
         if os.path.basename(p) != "twins.json"] +
        sorted(glob.glob(os.path.join(OUT_DIR, "twins", "controls", "*.json"))))
    results = []
    for path in files:
        rel = os.path.relpath(path, OUT_DIR)
        try:
            doc = json.load(open(path))
        except Exception as e:  # noqa: BLE001
            print("FAIL %-40s unreadable: %s" % (os.path.basename(path), e))
            results.append((rel, False))
            continue
        fails = validate(doc)
        name = os.path.basename(path)
        if fails:
            print("FAIL %-40s %d problem(s): %s" % (name, len(fails), fails[0]))
        else:
            print("PASS %-40s" % name)
        results.append((rel, not fails))

    if explicit:
        ok = all(r[1] for r in results)
        print("QW5_PACKAGE CHECK: %d file(s), %s" % (len(results), "PASS" if ok else "FAIL"))
        print(C.TERMINATION)
        return 0 if ok else 1

    deliverable = [r for r in results if r[0] == "package.json"]
    twins = [r for r in results if r[0].startswith("twins" + os.sep) and
             not r[0].startswith(os.path.join("twins", "controls"))]
    controls = [r for r in results if r[0].startswith(os.path.join("twins", "controls"))]
    ok = (all(r[1] for r in deliverable) and all(not r[1] for r in twins)
          and all(r[1] for r in controls))
    print("DELIVERABLE %s | TWINS %d/%d FAILED AS REQUIRED | CONTROLS %d/%d PASS"
          % ("PASS" if all(r[1] for r in deliverable) else "FAIL",
             sum(1 for r in twins if not r[1]), len(twins),
             sum(1 for r in controls if r[1]), len(controls)))
    print("QW5_PACKAGE CHECK: %s" % ("PASS" if ok else "FAIL"))
    print(C.TERMINATION)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
