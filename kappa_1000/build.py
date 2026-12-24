"""kappa_1000: puts the marks on the rows and writes the list. python3 -B build.py [counts]
marks/*.json hold {"FIELD-NNN": [mark, worth, reason, tie]}; marks/changes.json (made by merge.py, last word, each with its reason) goes over the others.
Kept = F, C, N. Of more than 1,000 kept rows the last ones of the fullest fields go (still in ideas/ and in all_rows.csv).
tried/part*.json: what a reader of the whole record says (NEW, NEAR with the row it is near to). worked/<ID>.md: first line ends in the word for a row that was worked on."""
import collections, csv, glob, json, os, re, sys
from check import FIELDS, HERE, inside, load, value
KEEP = "FCN"; TIE = dict(SAME="both are one field, one constant or one term of an action", SYMM="a symmetry, a duality or an identity links them", TOPO="an integer: winding, index, quantised flux", BOUND="a limit is reached", EDGE="a threshold: just stable, just formed", BALANCE="two energies, pressures or flows are equal", RATE="a rate equals the rate of expansion", UNIV="a universal ratio: critical point, random ensemble, average", BEST="an optimum", MATCH="a boundary condition, a join, a whole history")
R = load(); M = {}; T = {}; seen = collections.Counter(); ids = [r["id"] for r in R]
for p in sorted(glob.glob(os.path.join(HERE, "marks", "*.json")), key=lambda p: (p.endswith("changes.json"), p)):
    for k, v in json.load(open(p)).items(): M[k] = (list(v) + ["", ""])[:4]; seen[k] += not p.endswith("changes.json")
for p in sorted(glob.glob(os.path.join(HERE, "tried", "part*.json"))): T.update(json.load(open(p)))
W = {os.path.basename(p)[:-3]: open(p).readline().rsplit(":", 1)[-1].strip(" *#.\n") for p in sorted(glob.glob(os.path.join(HERE, "worked", "*-*.md")))}
OUT = []; miss = [i for i in ids if i not in M]; extra = [k for k in M if k not in set(ids)]; twice = [k for k, n in seen.items() if n > 1]
def say(*a): s = " ".join(map(str, a)); print(s); OUT.append(s)
say(f"written {len(R)}, marked {sum(i in M for i in ids)}"); per = {f: [r for r in R if r["f"] == f and M.get(r["id"], "?")[0] in KEEP] for f in FIELDS}; kept = sum(map(len, per.values())); c = collections.Counter(M[i][0] for i in ids if i in M); say("marks:", ", ".join(f"{k} {c[k]}" for k in "FCNRDX"), "| kept", kept)
if miss or extra or twice: print("  without a mark", len(miss), miss[:8], "unknown", extra[:5], "marked twice", twice[:5])
print("kept per field", {f: len(v) for f, v in per.items()})
if len(sys.argv) > 1: sys.exit()
while sum(map(len, per.values())) > 1000: f = max(per, key=lambda f: len(per[f])); per[f].pop()
assert sum(map(len, per.values())) == 1000 and not miss and not extra and not twice
L1 = [r for v in per.values() for r in v]; on = {r["id"] for r in L1}; say(f"in the list 1000, left out only for the count {kept - 1000}")
say("marks in the list:", dict(collections.Counter(M[i][0] for i in on)), "| worth:", dict(sorted(collections.Counter(M[i][1] for i in on).items(), reverse=True))); nw = collections.Counter(T[i][0] for i in on if i in T); say("beside the record of earlier attempts:", dict(nw))
F = [r for r in L1 if r["x"].strip()]; say(f"end in a formula {len(F)}, kappa in the window {sum(inside(value(r['x'])) for r in F)}, within 5 per cent of 1/2: {sum(abs(value(r['x']) - .5) < .025 for r in F)}")
say("\nfield | written | kept | on record | repeats | wrong | in the list"); [say(f"{n} | {sum(r['f'] == f for r in R)} | " + " | ".join(str(sum(r["f"] == f and M[r["id"]][0] in m for r in R)) for m in ("FCN", "R", "D", "X")) + f" | {len(per[f])}") for f, n in FIELDS.items()]
say("\nway of tying the push to the vacuum | written | kept | in the list | thrown out as wrong"); [say(f"{t}: {n} | {sum(M[i][3] == t for i in ids)} | {sum(M[i][3] == t and M[i][0] in KEEP for i in ids)} | {sum(M[i][3] == t for i in on)} | {sum(M[i][3] == t and M[i][0] == 'X' for i in ids)}") for t, n in TIE.items()]
say("\nworked on:", len(W), dict(collections.Counter(W.values()))); [say(" ", k, w, "" if k in on else "(kept, over the count)" if M[k][0] in KEEP else f"(marked {M[k][0]})") for k, w in W.items()]
open(os.path.join(HERE, "counts.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n"); os.makedirs(os.path.join(HERE, "list"), exist_ok=True); n = 0; num = {}
index = ["# The 1,000 routes, by title", "", "Each heading links to its field's page. There, for every route: the premise, the chain, what is left to work out, what is still chosen by hand, the quickest way to kill it, and how it stands to the earlier attempts. **None of them derives kappa.** Marks: F = something is still free, C = a definite calculation that nobody has done, N = ends in a number with nothing chosen. Stars = how much a judge who did not write it would like to see it worked on (0 to 3). A word in capitals = it was worked on; [what came of it](README.md).", ""]
def text(r, head):
    i = r["id"]; m, w, why, tie = M[i]; v = value(r["x"]); t = T.get(i, ["", ""]); word = W.get(i, "")
    return [f"**{head}{r['t']}** ({i}; {m}{', worth ' + str(w) if w else ''}{'; ' + tie if tie else ''})  ", f"*Premise.* {r['p']}  ", f"*Chain.* {r['c']}  "] + ([f"*Number.* kappa = `{r['x']}` = {v:.3g}  "] if v is not None and v == v else []) + ([f"*To work out.* {r['todo']}  "] if r["todo"].strip() else []) + ([f"*Chosen by hand.* {r['hand']}  "] if r["hand"].strip() else []) + [f"*Quickest kill.* {r['kill']}  "] + ([f"*Judge's note.* {why}  "] if why.strip() else []) + ([f"*Worked on:* [{word}](../worked/{i}.md)  "] if word else []) + [f"*Earlier attempts.* {dict(NEW='nothing like it on record', NEAR='near ' + str(t[1])).get(t[0], r['near'] or 'none named')}", ""]
def line(r): m, w = M[r["id"]][:2]; word = W.get(r["id"], ""); stars = (chr(92) + "*") * w; return f"{r['t']} ({m}{' ' + stars if w else ''}{', **' + word + '**' if word else ''})"
for k, (f, name) in enumerate(FIELDS.items(), 1):
    page = f"{k:02d}_{f}.md"; L = [f"# {k}. {name}", "", f"Rows {n + 1} to {n + len(per[f])} of the 1,000 ([all titles](../KAPPA_1000.md), [what came of it](../README.md), [notation](../BRIEF_FOR_WRITERS.md)). These are ideas, not results; none derives kappa.", ""]; index += [f"## {k}. [{name}](list/{page})", ""]
    for r in per[f]: n += 1; num[r["id"]] = n; index.append(f"{n}. {line(r)}"); L += text(r, f"{n}. ")
    open(os.path.join(HERE, "list", page), "w").write("\n".join(L)); index.append("")
over = [r for r in R if M[r["id"]][0] in KEEP and r["id"] not in on]; L = ["# Over the count", "", f"{len(over)} more routes that the judges kept. By the rule fixed beforehand the list stops at 1,000 and the last rows of the fullest fields go, so these are left out only for the count, not because they are worse ([the 1,000](../KAPPA_1000.md), [what came of it](../README.md), [notation](../BRIEF_FOR_WRITERS.md)). None derives kappa.", ""]
for r in over: L += text(r, "")
open(os.path.join(HERE, "list", "over_the_count.md"), "w").write("\n".join(L)); index += [f"## [Over the count](list/over_the_count.md)", "", f"{len(over)} more were kept by the judges and left out only for the count.", ""]
open(os.path.join(HERE, "KAPPA_1000.md"), "w").write("\n".join(index))
with open(os.path.join(HERE, "all_rows.csv"), "w", newline="") as fo:
    w = csv.writer(fo); w.writerow("number id field title premise chain formula kappa to_do chosen_by_hand quickest_kill nearest_by_writer mark worth judges_note tie beside_record record_row worked".split())
    for r in R: i = r["id"]; v = value(r["x"]); w.writerow([num.get(i, ""), i, FIELDS[r["f"]], r["t"], r["p"], r["c"], r["x"], "" if v is None else f"{v:.4g}", r["todo"], r["hand"], r["kill"], r["near"], *M[i], *(T.get(i) or ["", ""]), W.get(i, "")])
print("written", n, "rows")
