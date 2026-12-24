"""kappa_1000: puts the judges' marks on the rows and writes the list. python3 -B build.py [counts]
marks/*.json hold {"FIELD-NNN": [mark, worth, reason]}; marks/changes.json (last word, each with its reason) goes over the others.
Kept = F, C, N. Of more than 1,000 kept rows the last ones of the fullest fields go (still in ideas/ and in all_rows.csv)."""
import collections, csv, glob, json, os, sys
from check import FIELDS, HERE, load, value
NEAR = "nearest on record"; KEEP = "FCN"; MARK = dict(F="a choice is still free", C="definite calculation, not done", N="ends in a number, nothing chosen", R="already on record", D="repeats another row", X="wrong")
R = load(); M = {}; seen = collections.Counter()
for p in sorted(glob.glob(os.path.join(HERE, "marks", "*.json")), key=lambda p: (p.endswith("changes.json"), p)):
    for k, v in json.load(open(p)).items(): M[k] = v; seen[k] += not p.endswith("changes.json")
ids = [r["id"] for r in R]; miss = [i for i in ids if i not in M]; extra = [k for k in M if k not in set(ids)]; twice = [k for k, n in seen.items() if n > 1]
print(len(R), "rows, marked", len(M), "without a mark", miss[:12], "unknown", extra[:5], "marked twice", twice[:5]); c = collections.Counter(M[i][0] for i in ids if i in M); print("marks", dict(c), "worth", dict(collections.Counter(M[i][1] for i in ids if i in M and M[i][0] in KEEP)))
per = {f: [r for r in R if r["f"] == f and r["id"] in M and M[r["id"]][0] in KEEP] for f in FIELDS}; print("kept per field", {f: len(v) for f, v in per.items()}, "in all", sum(map(len, per.values())))
if len(sys.argv) > 1: sys.exit()
low = min(per, key=lambda f: len(per[f]))
while sum(map(len, per.values())) > 1000: f = max(per, key=lambda f: len(per[f])); per[f].pop()
assert sum(map(len, per.values())) == 1000 and not miss and not extra
os.makedirs(os.path.join(HERE, "list"), exist_ok=True); n = 0; rows = {}; index = ["# The 1,000 routes, by title", "", "Each links to its field's page, where the premise, the chain, what is left to work out, what is still chosen by hand, the quickest way to kill it and the nearest earlier attempt stand. **None of them derives kappa.** The mark says how far it goes: C = a definite calculation that nobody has done, N = ends in a number with nothing chosen, F = something is still free. Stars: how much a judge who did not write it would like to see it worked on (0 to 3). What came of the best ones: [README](README.md).", ""]
for k, (f, name) in enumerate(FIELDS.items(), 1):
    page = f"{k:02d}_{f}.md"; L = [f"# {k}. {name}", "", f"Rows {n + 1} to {n + len(per[f])} of the 1,000 ([all titles](../KAPPA_1000.md), [what came of it](../README.md)). These are ideas, not results; none derives kappa.", ""]; index += [f"## {k}. [{name}](list/{page})", ""]
    for r in per[f]:
        n += 1; m, w, why = (list(M[r["id"]]) + [""])[:3]; v = value(r["x"]); rows[r["id"]] = n; val = f" = {v:.3g}" if v is not None and v == v else ""; index.append(f"{n}. {r['t']} ({m}{' ' + '*' * w if w else ''})".replace("*", "\\*"))
        L += [f"**{n}. {r['t']}** ({m}{', worth ' + str(w) if w else ''})  ", f"*Premise.* {r['p']}  ", f"*Chain.* {r['c']}  "] + ([f"*Number.* kappa = `{r['x']}`{val}  "] if r["x"].strip() else []) + ([f"*To work out.* {r['todo']}  "] if r["todo"].strip() else []) + ([f"*Chosen by hand.* {r['hand']}  "] if r["hand"].strip() else []) + [f"*Quickest kill.* {r['kill']}  ", f"*Nearest on record.* {r['near'] or 'none'}", ""]
    open(os.path.join(HERE, "list", page), "w").write("\n".join(L)); index.append("")
index[2] += " `K(...)`, `cH(...)`, `Lam(...)` and `En(...)` in the pages are the four ways a chain can end; see [check.py](check.py)."
open(os.path.join(HERE, "KAPPA_1000.md"), "w").write("\n".join(index))
with open(os.path.join(HERE, "all_rows.csv"), "w", newline="") as fo:
    w = csv.writer(fo); w.writerow("number id field title premise chain formula kappa to_do chosen_by_hand quickest_kill nearest mark worth judges_note".split())
    for r in R: v = value(r["x"]); m = (list(M[r["id"]]) + [""])[:3]; w.writerow([rows.get(r["id"], ""), r["id"], FIELDS[r["f"]], r["t"], r["p"], r["c"], r["x"], "" if v is None else f"{v:.4g}", r["todo"], r["hand"], r["kill"], r["near"], *m])
print("written", n, "rows")
