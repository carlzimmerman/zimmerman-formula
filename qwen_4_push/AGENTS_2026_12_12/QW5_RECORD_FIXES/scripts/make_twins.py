#!/usr/bin/env python3
"""QW5_RECORD_FIXES — generate the twins (must FAIL on content) and controls (must PASS).

Each case is a pair (corrections_items.json, CORRECTIONS_2026_12_12.md) written under
twins/<T>/ and twins/controls/<C>/. run_twins.py runs the checker on each and records
the outcome.
"""
import json
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
TW = os.path.join(LANE, "twins")
CT = os.path.join(TW, "controls")


def load():
    return json.load(open(os.path.join(LANE, "corrections_items.json"), encoding="utf-8"))


def dossier():
    return open(os.path.join(LANE, "CORRECTIONS_2026_12_12.md"), encoding="utf-8").read()


def write_case(root, name, roster, text):
    d = os.path.join(root, name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "corrections_items.json"), "w", encoding="utf-8") as f:
        json.dump(roster, f, indent=1, ensure_ascii=False)
        f.write("\n")
    with open(os.path.join(d, "CORRECTIONS_2026_12_12.md"), "w", encoding="utf-8") as f:
        f.write(text)
    return d


def item(roster, rid):
    for it in roster["items"]:
        if it["id"] == rid:
            return it
    raise KeyError(rid)


def main():
    roster = load()
    text = dossier()
    made = []

    # ---------------- twins: each must FAIL on content ----------------
    # T1 quote altered by one character
    r = json.loads(json.dumps(roster))
    old = "0.104806"
    new = "0.104807"
    hit = False
    for q in item(r, "R4")["quotes"]:
        if old in q["text"]:
            q["text"] = q["text"].replace(old, new, 1)
            hit = True
    assert hit
    made.append(write_case(TW, "T1_quote_altered", r, text.replace(old, new, 1)))

    # T2 invented correction: a departure that does not exist
    r = json.loads(json.dumps(roster))
    fake = json.loads(json.dumps(item(r, "R1")))
    fake["id"] = "R17"
    fake["title"] = "INVENTED: QW5_PACKAGE D9 says the two G0b clauses are equivalent"
    fake["dep_marker"] = "## D99"
    fake["dep_label"] = "D99"
    fake["word"] = "VERIFIED"
    fake["issue"] = ("`QW5_PACKAGE` D9 states the two G0b clauses are equivalent. (No such departure "
                     "exists; this is the invented-correction twin.)")
    r["items"].append(fake)
    r["roster_size"] = len(r["items"])
    t2 = text + "\n### R17 · INVENTED: QW5_PACKAGE D9 says the two G0b clauses are equivalent\n\n"
    t2 += "**Gate word:** none. None.\n\n**Proposed diff (not applied).**\n\n```diff\n- x\n+ y\n```\n"
    made.append(write_case(TW, "T2_invented_correction", r, t2))

    # T3 arithmetic: the C_law/share factor mis-stated
    r = json.loads(json.dumps(roster))
    n = item(r, "R1")["numbers"][0]
    n["stated"] = "1.6570"
    made.append(write_case(TW, "T3_arithmetic", r, text.replace("1.6577", "1.6570")))

    # T4 gate word moved
    r = json.loads(json.dumps(roster))
    item(r, "R1")["gate_word"] = "PASSES"
    made.append(write_case(TW, "T4_gate_word", r,
                           text.replace("**Gate word:** None as drafted",
                                        "**Gate word:** PASSES as drafted")))

    # T5 unverifiable citation
    r = json.loads(json.dumps(roster))
    q = item(r, "R6")["quotes"][0]
    q["file"] = "closure_2026_12_08/FRZ1_record_freeze/DOES_NOT_EXIST.md"
    made.append(write_case(TW, "T5_unverifiable_citation", r, text))

    # ---------------- controls: each must PASS ----------------
    made.append(write_case(CT, "C1_byte_copy", roster, text))

    # C2 reordered: roster reversed, dossier item sections reversed
    r = json.loads(json.dumps(roster))
    r["items"] = list(reversed(r["items"]))
    idx = [m.start() for m in re.finditer(r"(?m)^### R\d+ · ", text)]
    pre = text[:idx[0]]
    secs = [text[idx[i]:(idx[i + 1] if i + 1 < len(idx) else len(text))]
            for i in range(len(idx))]
    t2 = pre + "".join(reversed(secs))
    made.append(write_case(CT, "C2_reordered", r, t2))

    # C3 reflowed dossier: blank lines inserted and a preamble added; quotes/numbers untouched
    t3 = "Reflow control: identical quotes and numbers, different wrapping.\n\n" + text
    t3 = t3.replace("**The issue, with numbers.**\n\n", "**The issue, with numbers.**\n\n\n")
    made.append(write_case(CT, "C3_reflowed", roster, t3))

    print("QW5_RECORD_FIXES twins/controls written:")
    for d in made:
        print("  " + os.path.relpath(d, LANE))
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
          "adopts nothing; changes no gate word.")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
