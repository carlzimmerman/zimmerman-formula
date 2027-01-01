#!/usr/bin/env python3
"""SLC1: the words and the main numbers of the rule from the runs as frozen (slc1.out) and as repaired (slc1_feet.out) side by side, ready to paste.
python3 -I slc1_both.py [file of the frozen runs] [file of the repaired runs, or slc1_lbl3.out]
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); F = sys.argv[1:3] if len(sys.argv) > 2 else [os.path.join(H, "slc1.out"), os.path.join(H, "slc1_feet.out")]
def block(t, head, last=False):
    i = [n for n, z in enumerate(t) if z.startswith(head)]; i = i[-1] if last else i[0]; o = []
    for z in t[i+1:]:
        if not z.strip(): break
        o.append(z)
    return o
def read(f):
    t = open(f).read().split("\n"); d = {}
    for h, n in (("WORDS, BY THE LETTER", "by the letter"), ("WORDS, ALL FROM MEASURED POINTS", "measured points")):
        b = block(t, h)
        for w in ("30", "100"):
            z = next(q for q in b if re.match(rf"  the rule +window {w} *:", q)); s = re.sub(r" \([+-]\d\.\d\d\)", "", z.split(":", 1)[1]); a, c = s.split(" -> "); d[f"{n}, {w} kpc, measured over the rule, log10"] = a.strip()+" -> "+c.split(" |")[0].strip()
        d[f"{n}, both windows: the word"] = next(q for q in b if q.startswith("  the rule: both")).split(": ")[-1]
    for w in ("30", "100"): z = next(q for q in block(t, "FACTORS, all") if re.match(rf"  window {w} +all", q)); d[f"factor at {w} kpc, all surveys: measured"] = re.search(r"measured ([^;]+);", z).group(1); d[f"factor at {w} kpc, all surveys: the rule"] = re.search(r"; the rule ([^;]+);", z).group(1)
    for n, h in (("close to the middle", "close"), ("middle distance", "middle")): z = next(q for q in block(t, "BY PLACE", True) if q.strip().startswith(h)); d[f"100 kpc, galaxies {n}: measured"] = re.search(r"mean ([^(]+) \(", z).group(1); d[f"100 kpc, galaxies {n}: the rule"] = re.search(r"\| the rule ([^|]+) \|", z).group(1)
    z = next(q for q in block(t, "WHAT WOULD SETTLE") if "old members over new" in q); d["old over new members at 100 kpc, the rule: round orbit, deep orbit"] = ", ".join(re.findall(r"the rule (\d\.\d\d)", z))
    return d
a, b = read(F[0]), read(F[1]); w = [re.search(r"runs of the rule: (.+?)\. Information", open(f).readline()).group(1) for f in F]; print(f"| the rule, runs: | {w[0]} | {w[1]} |\n|---|---|---|")
for k in a: print(f"| {k} | {a[k]} | {b[k]} |".replace("+-", "±"))
