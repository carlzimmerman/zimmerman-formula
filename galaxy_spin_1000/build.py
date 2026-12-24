"""Reads ideas/*.txt (title | how | check | mark), checks them and writes IDEAS.md. python3 build.py"""
import glob, re, sys
M = {"1": "now", "2": "calculate", "3": "new data", "4": "leans dead", "5": "run"}; out, seen, n, C, fam = [], {}, 0, {k: 0 for k in M}, []
for f in sorted(glob.glob("ideas/*.txt")):
    k = 0
    for l in open(f):
        l = l.rstrip("\n")
        if not l: continue
        if l[0] == "#": h, why = l[2:].split(" | "); fam.append([h, n + 1, why]); out += ["", f"## {len(fam)}. {h}", "", why, "", "| no. | idea | how it would work | first check | state |", "|---|---|---|---|---|"]; continue
        t, how, chk, m = l.split(" | "); n += 1; k += 1; C[m] += 1; key = re.sub(r"\W", "", t.lower()); assert key not in seen, (t, seen.get(key)); seen[key] = n; assert len((how + chk).split()) > 9, l; out.append(f"| {n} | **{t}** | {how} | {chk} | {M[m]} |")
    assert k == 50, (f, k)
s = "\n".join(out); assert n == 1000 and "\u2014" not in s and "/Users/" not in s and not re.search(r"dark matter|owner", s, re.I), n
open("IDEAS.md", "w").write("# 1,000 ideas for the galaxy spin puzzle\n\nWhat the states mean and where to start: [README.md](README.md). Untested unless a lane is named.\n\nFamilies: " + ", ".join(f"[{i + 1}](#{i + 1}-{re.sub(r'[^a-z0-9 -]', '', h.lower()).replace(' ', '-')}) {h.lower()}" for i, (h, a, w) in enumerate(fam)) + ".\n" + s + "\n\nInformation only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n"); print(n, C, len(s) // 1000, "KB"); [print(i + 1, h, a, a + 49) for i, (h, a, w) in enumerate(fam)]
