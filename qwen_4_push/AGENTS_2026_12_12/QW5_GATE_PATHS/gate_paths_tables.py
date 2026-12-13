#!/usr/bin/env python3
# QW5_GATE_PATHS table printer: emits the REPORT.md tables straight from gate_paths.json so no
# number is transcribed by hand. Pipes are escaped so the markdown tables render.
# Run: python3 -B gate_paths_tables.py
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "gate_paths.json")))
TERM = d["termination"]


def g(x, nd=6):
    if x is None:
        return "-"
    if isinstance(x, float):
        if x != 0 and (abs(x) < 1e-3 or abs(x) > 1e4):
            return "%.4e" % x
        return ("%%.%dg" % nd) % x
    return str(x)


def esc(x):
    return str(x).replace("|", "\\|").replace("\n", " ")


def mrow(cells):
    print("| " + " | ".join(esc(c) for c in cells) + " |")


print("### Table M1 · the 26 leaf rows, in the record's words")
print("")
mrow(["id", "word can / alt", "observable", "frozen rule", "measured (per footing)",
      "gap, shortfall to the line", "passing requirement", "record file"])
print("|---|---|---|---|---|---|---|---|")
for r in d["rows"]:
    gap = "-"
    if r["shortfall_can"] is not None:
        if r["shortfall_can"] > 0:
            gap = "can short by %s" % g(r["shortfall_can"])
        elif r["margin_can"] and r["margin_can"] > 0:
            gap = "can margin %s" % g(r["margin_can"])
        else:
            gap = "can at the line"
        if r["shortfall_alt"] is not None:
            if r["shortfall_alt"] > 0:
                gap += "; alt short by %s" % g(r["shortfall_alt"])
            elif r["margin_alt"] and r["margin_alt"] > 0:
                gap += "; alt margin %s" % g(r["margin_alt"])
    elif r["line"] is not None:
        gap = "line %s; measured %s" % (g(r["line"]), g(r["m_can"]))
    mrow([r["id"], "%s / %s" % (r["word_can"], r["word_alt"]), r["observable"], r["frozen_rule"],
          r["measured"], gap, r["requirement"], "`%s`" % r["record_file"]])
print("")
print("### Table M2 · parents and the tally")
print("")
mrow(["parent", "carries", "word can / alt", "record file"])
print("|---|---|---|---|")
for p in d["parents"]:
    mrow([p["id"], p["carries"], "%s / %s" % (p["word_can"], p["word_alt"]), "`%s`" % p["record_file"]])
print("")
t = d["tally"]
print("Tally (17 top rows): **%d PASSES / %d FAILS / %d NOT DECIDED / %d NO-GO**, total %d."
      % (t["PASSES"], t["FAILS"], t["NOT_DECIDED"], t["NO_GO"], t["total"]))
print("")
print("### Table P1 · paths, ranked")
print("")
mrow(["rank", "path", "coverage", "postulates", "conflicts", "falsifiability", "falsifier"])
print("|---|---|---|---|---|---|---|")
for p in d["paths"]:
    mrow([p["rank"], p["name"], p["coverage"], p["n_postulates"],
          len(p["passes_at_risk"]), p["falsifiability"], p["falsifier"]])
print("")
print("### Table P2 · ingredients and status")
print("")
mrow(["path", "ingredient", "status", "citation", "params"])
print("|---|---|---|---|---|")
for p in d["paths"]:
    for i in p["ingredients"]:
        mrow([p["name"], i["name"], i["status"], i["cite"], i.get("params", 0)])
print("")
print("### Table P3 · gates moved")
print("")
mrow(["path", "gate", "from -> to", "number"])
print("|---|---|---|---|")
for p in d["paths"]:
    if not p["gates_moved"]:
        mrow([p["name"], "-", "none delivered", "-"])
    for gm in p["gates_moved"]:
        mrow([p["name"], gm["gate"], "%s -> %s" % (gm["from_word"], gm["to_word"]), gm["number"]])
print("")
print("### Table P4 · passes at risk")
print("")
mrow(["path", "row / key", "number", "why"])
print("|---|---|---|---|")
for p in d["paths"]:
    if not p["passes_at_risk"]:
        mrow([p["name"], "none", "-", "-"])
    for q in p["passes_at_risk"]:
        mrow([p["name"], "%s (%s)" % (q["row"], q["level"]), q["number"], q["why"]])
print("")
print(TERM)
