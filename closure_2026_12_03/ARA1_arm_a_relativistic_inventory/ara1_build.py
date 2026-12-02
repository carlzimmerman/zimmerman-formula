#!/usr/bin/env python3
"""Build INVENTORY.md from rows.json, evidence_A.json and evidence_B.json (ARA1).

The Gaia DR4 wide-binary fit carried NO registered label when this was written; nothing built here scores any
theory against it. The prose blocks live in rows.json; every cell comes from the evidence files, so the cross-check
(ara1_check.py) can compare the built file with its sources.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
COLS = ["WB", "A0", "NP", "SS", "MW", "RC", "LG", "GW", "CL", "CM", "HL"]
SHORT = {"REDUCES ONLY BY CHOICE": "REDUCES ONLY BY CHOICE", "DOES NOT REDUCE": "DOES NOT REDUCE"}


def src_string(e):
    if e["table"] == "A":
        if e.get("path"):
            return f"`{e['path']}:{e['line']}`"
        return "looked: " + e.get("looked", "")
    return f"{e['ref']}; {e.get('loc', '')}; grade {e.get('grade', '')}; look-up {e['lookup']}"


def esc(s):
    return s.replace("|", "\\|")


def block(rows, cells, title, qhead):
    out = [f"## {title}", ""]
    by = {}
    for e in cells:
        by.setdefault(e["row"], {})[e["col"]] = e
    out.append("| id | candidate | " + " | ".join(COLS) + " |")
    out.append("|---|---|" + "---|" * len(COLS))
    for r in rows:
        c = by.get(r["id"], {})
        out.append(f"| {r['id']} | {esc(r['name'])} | " + " | ".join(c[k]["word"] if k in c else "?" for k in COLS) + " |")
    out.append("")
    for r in rows:
        c = by.get(r["id"], {})
        out.append(f"### {r['id']} — {r['name']}")
        out.append("")
        for p in r.get("prose", []):
            out.append(p)
        out.append("")
        out.append(f"| col | word | source | {qhead} |")
        out.append("|---|---|---|---|")
        for k in COLS:
            if k not in c:
                continue
            e = c[k]
            q = esc(e.get("quote", ""))
            out.append(f"| {k} | {e['word']} | {esc(src_string(e))} | \"{q}\" |")
        if r.get("notes"):
            out.append("")
            for n in r["notes"]:
                out.append(f"- {n}")
        out.append("")
    return out


def main(out_path=None, evA_path=None, evB_path=None):
    rows = json.load(open(os.path.join(HERE, "rows.json"), encoding="utf-8"))
    evA = json.load(open(evA_path or os.path.join(HERE, "evidence_A.json"), encoding="utf-8"))
    evB = json.load(open(evB_path or os.path.join(HERE, "evidence_B.json"), encoding="utf-8"))
    out = list(rows["head"])
    out.append("")
    out += block(rows["A"], evA["cells"], rows["titleA"], "the cited line says (verbatim)")
    out += block(rows["B"], evB["cells"], rows["titleB"], "the look-up record says (may paraphrase the source)")
    out += list(rows["tail"])
    with open(out_path or os.path.join(HERE, "INVENTORY.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(out).rstrip() + "\n")
    print("wrote INVENTORY.md:", len(evA["cells"]), "table-A cells,", len(evB["cells"]), "table-B cells")


if __name__ == "__main__":
    main()
