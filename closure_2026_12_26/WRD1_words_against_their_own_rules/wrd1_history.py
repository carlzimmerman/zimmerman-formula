#!/usr/bin/env python3
"""WRD1: two searches of the git history of this repository.
    python3 -I wrd1_history.py rules   -> rules pages with lines taken out or changed after their first commit
    python3 -I wrd1_history.py lost    -> files whose text went A, B, A again and still stands at A: a later commit put the older text back
Reads the local history (the public one has other commits, so the short ids differ). Information only; adopts nothing; moves no gate word."""
import collections, os, re, subprocess, sys
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../.."); g = lambda *a: subprocess.run(["git", "-C", R, *a], capture_output=True, text=True, errors="replace").stdout
if sys.argv[1] == "rules":
    NAMES = [f"*{x}*.md" for x in ("FROZEN", "CRITERIA", "PLAN", "RULE", "PREREG", "CHARTER", "AMENDMENT")]; H = collections.defaultdict(list); cur = None
    for l in g("log", "--since=2026-10-28", "--diff-filter=M", "--format=@%h|%cs|%s", "--numstat", "--", *NAMES, ":!ai_slop").split("\n"):
        if l.startswith("@"): cur = l[1:].split("|", 2)
        elif l.count("\t") == 2:
            a, d, p = l.split("\t")
            if d.isdigit() and int(d): H[p].append(f"{cur[0]} {cur[1]} +{a} -{d} {cur[2][:60]}")
    print(len(H), "rules pages with lines taken out or changed after their first commit, since 28 October 2026")
    for p, v in sorted(H.items()): print(f"{p}\n    " + "\n    ".join(v))
else:
    H = collections.defaultdict(list); cur = None; Z = "0" * 40
    for l in g("log", "--since=2026-11-15", "--reverse", "--no-renames", "--raw", "--no-abbrev", "--format=@%H|%cs|%s").split("\n"):
        if l.startswith("@"): cur = l[1:].split("|", 2)
        elif l.startswith(":"): m, p = l.split("\t", 1); _, _, a, b, s = m[1:].split(); H[p].append((cur[0][:10], cur[1], a, b, cur[2][:80]))
    head = {l.split("\t", 1)[1]: l.split()[2] for l in g("ls-tree", "-r", "HEAD").split("\n") if "\t" in l}; by = collections.defaultdict(list)
    for p, v in H.items():
        t = [v[0][2]] + [x[3] for x in v]
        for k in range(1, len(v)):
            b = v[k][3]
            if b != Z and b in t[:k] and t[k] not in (b, Z) and head.get(p) == b and all(x[3] == b for x in v[k:]): by[v[k][1], v[k][0], v[k][4]].append((p, v[k - 1][0])); break
    print(sum(map(len, by.values())), "files stand at an older text that a later commit put back, in", len(by), "commits since 15 November 2026")
    for k, v in sorted(by.items()): print(f"{k[1]} {k[0]} {k[2]}"); [print(f"    {p}   (what {c} brought is out)") for p, c in v]
