"""QW5_PACKAGE · twins and controls.

Each twin is a full copy of package.json with exactly ONE content mutation; each must FAIL the
checker. Each control is a full copy with a LEGAL variation (key order, an extra note field,
re-serialization); each must PASS. Written to twins/ and twins/controls/, listed in twins/twins.json.

Writes: twins/T1..T10, twins/controls/C1..C6, twins/twins.json, twins_make.out.
"""

import copy
import json
import os
import sys

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
TW = os.path.join(OUT_DIR, "twins")
CT = os.path.join(TW, "controls")


def load():
    return json.load(open(os.path.join(OUT_DIR, "package.json")))


def write(path, doc, compact=False):
    with open(path, "w") as f:
        if compact:
            json.dump(doc, f, separators=(",", ":"))
        else:
            json.dump(doc, f, indent=1)
        f.write("\n")


def rev_keys(obj):
    if isinstance(obj, dict):
        return {k: rev_keys(v) for k, v in reversed(list(obj.items()))}
    if isinstance(obj, list):
        return [rev_keys(v) for v in obj]
    return obj


def main():
    lines = []
    base = load()
    entries = []

    def twin(tid, rule, mutation, fn):
        d = copy.deepcopy(base)
        got = fn(d)
        path = os.path.join(TW, "%s_%s.json" % (tid, mutation))
        write(path, d, compact=True)
        entries.append(dict(id=tid, kind="twin", rule=rule, mutation=mutation,
                            file="twins/" + os.path.basename(path), must="FAIL", measured=got))
        lines.append("%s  %-18s rule %s  must FAIL  %s" % (tid, mutation, rule, got))

    def control(cid, variation, fn):
        d = copy.deepcopy(base)
        got = fn(d)
        path = os.path.join(CT, "%s_%s.json" % (cid, variation))
        write(path, d, compact=True)
        entries.append(dict(id=cid, kind="control", rule="-", mutation=variation,
                            file="twins/controls/" + os.path.basename(path), must="PASS",
                            measured=got))
        lines.append("%s  %-18s legal variation  must PASS  %s" % (cid, variation, got))

    # ------------------------------------------------------------------ twins
    def t1(d):
        for r in d["rows"]:
            if r["id"] == "G11":
                r["word_can"] = "PASSES"
        return "G11 word_can -> PASSES"

    def t2(d):
        for it in d["items"]:
            if it["id"] == "I5":
                it["cite"] = ""
        return "I5 cite emptied (a DERIVED-SLICE with no citation)"

    def t3(d):
        c = d["combination_table"][7]
        c["passes"] = c["passes"] + 1
        return "combination %s passes + 1" % c["id"]

    def t4(d):
        for n in d["numbers"]:
            if n["id"] == "N01":
                n["value_alt"] = n["value_can"]
                n["footing"] = "both-independent"
        return "N01 pooled (the two footings collapsed to one number)"

    def t5(d):
        for c in d["combination_table"]:
            if not c["admissible"] and c["passes"] < 10:
                c["admissible"] = True
                return "combination %s marked admissible (violations present)" % c["id"]
        return "no violations combination found"

    def t6(d):
        c = d["combination_table"][3]
        c["rank"] = c["rank"] + 5
        return "combination %s rank + 5" % c["id"]

    def t7(d):
        d["maxima"]["claimed"]["passes"] = d["maxima"]["claimed"]["passes"] + 1
        return "claimed max + 1"

    def t8(d):
        for it in d["items"]:
            if it["id"] == "I5":
                it["doors"] = ["second scalar"]
        return "I5 names a ruled-out door"

    def t9(d):
        d["rows"][0]["record_file"] = "/abs/record.md"
        return "an absolute path in row G0"

    def t10(d):
        d["honest_sentence"] = ("the maximal framework within the current class is 17/17 with the "
                                "residual impossible set {} ")
        return "honest sentence claims 17/17 with an empty residual"

    twin("T1", "T1 (a baseline word differs from the record)", "word_changed", t1)
    twin("T2", "T2 (an item has no committed citation)", "uncited_item", t2)
    twin("T3", "T3 (a combination's tally is not the recount)", "tally_mismatch", t3)
    twin("T4", "T4 (a row pools the two footings)", "pooled_footing", t4)
    twin("T5", "T5 (an inadmissible combination is marked admissible)", "false_admissible", t5)
    twin("T6", "T6 (a stored rank differs from the recomputed rank)", "rank_mismatch", t6)
    twin("T7", "T7 (the stored maximum is not the maximum)", "max_mismatch", t7)
    twin("T8", "T2 (a live item names a ruled-out door)", "ruled_out_door", t8)
    twin("T9", "hygiene (an absolute path in a committed output)", "absolute_path", t9)
    twin("T10", "T7 (the impossible set contains a credited row / a false maximum)",
         "false_honest_sentence", t10)

    # ------------------------------------------------------------------ controls
    def c1(d):
        return "identity"

    def c2(d):
        r = rev_keys(base)
        d.clear()
        d.update(r)
        return "key order reversed"

    def c3(d):
        d["lane_note"] = "information only; adopts nothing"
        return "extra top-level field"

    def c4(d):
        d["items"][0]["note"] = "read-only item"
        return "extra item field"

    def c5(d):
        d["combination_table"][0]["note"] = "legal"
        return "extra combination field"

    def c6(d):
        r = json.loads(json.dumps(base, sort_keys=True))
        d.clear()
        d.update(r)
        return "sort_keys re-serialization"

    control("C1", "identity_copy", c1)
    control("C2", "reverse_key_order", c2)
    control("C3", "extra_top_level_note", c3)
    control("C4", "extra_item_note", c4)
    control("C5", "extra_combination_note", c5)
    control("C6", "reeserialize_sorted_keys", c6)

    with open(os.path.join(TW, "twins.json"), "w") as f:
        json.dump(dict(lane="QW5_PACKAGE", twins=entries), f, indent=1)
        f.write("\n")

    lines.append("")
    lines.append("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never "
                 "pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(OUT_DIR, "twins_make.out"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
