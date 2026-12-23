#!/usr/bin/env python3
"""DOR1: marks set by rule from dor1_roads.py, per road and footing (FROZEN_CRITERIA.md, "Marks"). No mark is typed by hand.
    python3 -B dor1_marks.py             -> dor1_marks.out / .tsv, exit 0 if the three known answers come out
    MUTATE=nochange python3 -B dor1_marks.py -> every repair set to "no change": REOPENED must be empty, the known answers must fail, exit 1
    MUTATE=alone    python3 -B dor1_marks.py -> every fault-free decider dropped: REOPENED must rise, exit 1
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys
sys.dont_write_bytecode = True
from collections import Counter
from dor1_roads import ROADS, d, r
HERE = os.path.dirname(os.path.abspath(__file__)); MUT = os.environ.get("MUTATE", ""); assert MUT in ("", "nochange", "alone"); OK = ("fits", "not by itself", "no power"); O = []; P = lambda s="": (print(s), O.append(s))
def fails(v, line, sense):
    if isinstance(v, str): return v not in OK + ("running",)
    return abs(v) > line if sense == "<" else abs(v) >= line if sense == "<=" else v < line
def at(x, i): return x if isinstance(x, str) or x is None else x[i]
def mark(road, i):
    D = [q for q in road["deciders"] if fails(at(q["value"], i), at(q["line"], i) if isinstance(q["line"], tuple) else q["line"], q["sense"])]
    if MUT == "alone": D = [q for q in D if q["fault"] and q["where"] == "own"]
    own = [q for q in D if q["where"] == "own"]
    if not own: return ("NOT CLOSED ON THIS FOOTING" if not MUT else "NO DECIDER LEFT"), "", []
    if not any(q["fault"] for q in own): return "UNTOUCHED", "", []
    fall, stay, run = [], [], []
    for q in own:
        if not q["fault"]: continue
        rep = at(q["value"], i) if MUT == "nochange" else at(q["repaired"], i); assert rep is not None, (road["id"], q["name"], "no repaired number")
        (run if rep == "running" else stay if fails(rep, q["line"][i] if isinstance(q["line"], tuple) else q["line"], q["sense"]) else fall).append(q)
    ln = lambda q: at(q["line"], i) if isinstance(q["line"], tuple) else q["line"]; clean = [q for q in D if not q["fault"]] + [q for q in D if q["fault"] and q["where"] == "sister" and at(q["repaired"], i) != "running" and fails(at(q["repaired"], i), ln(q), q["sense"])]   # a sister result counts if it has no fault, or fails with its fault repaired
    if road["regraded"]: return "ALREADY REGRADED", road["regraded"], fall
    if stay and not fall and not run: return "TOUCHED BUT STANDS (a)", "still fails after the repair: " + "; ".join(q["name"] for q in stay), fall
    if stay or clean: return ("TOUCHED BUT STANDS (b)"), ("number falls, road stays shut by: " if fall else "waits on discs, shut without them by: " if run else "shut by: ") + "; ".join(q["name"] + ("" if q["where"] == "own" else " [other page]") for q in (clean or stay)), fall
    if run: return "WAITING", "; ".join(q["name"] for q in run), fall
    return "REOPENED", "; ".join(q["name"] for q in fall), fall
KA = [("1", r("KA1", "one stiffness fails today, from CLF2's page alone", "", "", [d("disc bend, errors", (5.5, 5.4), 5, "F1 F2", "no power", "CLF2; CLF4")]), "REOPENED"),
      ("2", r("KA2", "SYN15, law alone, settled field", "", "", [d("disc bend, errors", (16.8, 17.7), 5, "F1", (6.0, 6.3), "SDA1")]), "TOUCHED BUT STANDS (a)"),
      ("3", r("KA3", "CTS1 row R11, single fluid", "", "", [d("chi2 worse", (840.61, 840.61), 9, "F5", (0.0058, 0.0058), "CTS1 A1")]), "REOPENED")]
if __name__ == "__main__":
    P(f"DOR1 marks{'   *** MUTATE ' + MUT + ' ***' if MUT else ''}: {len(ROADS)} closed roads"); ok = True
    for n, q, w in KA:
        try: g = [mark(q, i)[0] for i in (0, 1)]
        except AssertionError as e: g = [str(e)] * 2
        c = all(x == w for x in g); ok &= c; P(f"known answer {n} ({q['road']}): {g[0]} / {g[1]}, wanted {w}: {'PASS' if c else 'FAIL'}")
    rows = []; C = [Counter(), Counter()]
    for q in ROADS:
        m = [mark(q, i) for i in (0, 1)]; [C[i].update([m[i][0]]) for i in (0, 1)]; rows.append((q["id"], q["road"], q["word"], m[0][0], m[1][0], m[0][1] or m[1][1], " ".join(sorted({f for z in q["deciders"] for f in z["fault"].split()}, key=lambda x: int(x[1:]))) or "-", "; ".join(sorted({z["name"] for i in (0, 1) for z in m[i][2]})) or "-", q["note"]))
    for i, f in enumerate(("canonical", "alt")): P(f"[{f}] " + "; ".join(f"{k} {v}" for k, v in sorted(C[i].items())))
    for x in rows:
        if x[3] != "UNTOUCHED" or x[4] != "UNTOUCHED": P(f"{x[0]} {x[1]}: {x[3]} / {x[4]} | faults {x[6]} | {x[5]}")
    n = [sum(1 for x in rows if x[3 + i] == "REOPENED") for i in (0, 1)]; nd = [x[0] for x in rows if "REOPENED" in x[3:5]]; P(f"REOPENED: {n[0]} canonical, {n[1]} alt ({', '.join(nd) or 'none'})"); P("Lane word by the rule: " + ("NO DOOR REOPENS" if not nd else f"{len(nd)} DOOR{'S' if len(nd) > 1 else ''} REOPEN{'S' if len(nd) == 1 else ''}"))
    if MUT == "nochange": P("sabotage: REOPENED empty " + ("yes" if not nd else "NO") + ", known answers fail " + ("yes" if not ok else "NO"))
    if MUT == "alone": base = json.load(open(os.path.join(HERE, "dor1_marks.json")))["reopened"]; P(f"sabotage: REOPENED {len(base)} -> {len(nd)}: " + ("RISES" if len(nd) > len(base) else "DOES NOT RISE")); ok = False if len(nd) > len(base) else ok
    tag = f"_MUTATE_{MUT}" if MUT else ""; open(os.path.join(HERE, f"dor1_marks{tag}.out"), "w").write("\n".join(O) + "\nInformation only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED.\n")
    if not MUT: open(os.path.join(HERE, "dor1_marks.tsv"), "w").write("id\troad\tclosing word\tmark canonical\tmark alt\twhy\tfaults read\tnumbers that fall\tnote\n" + "\n".join("\t".join(x) for x in rows) + "\n"); json.dump(dict(reopened=nd, counts=[dict(c) for c in C]), open(os.path.join(HERE, "dor1_marks.json"), "w"), indent=1)
    sys.exit(0 if ok else 1)
