"""GRH7, D2: the page's finer falls after the vote, read by the rules fixed before they ran (DEPARTURES.md). python3 -B grh7_fine_falls.py
FRAGILE marks the page's NO WORD and does not change it; a word after the fact stands beside the page's NO WORD and D1's word, never replacing them.
Information only; adopts nothing; footings never pooled."""
import os, re, grh7_run as g
LINE = .10
def read(p):
    """as grh7_grade.py and grh7_fine.py: the last RUN line's misses at 11 places, smaller mark, broken share, largest energy stray, last distance between the galaxies"""
    s = open(p).read(); r = s[s.index("\nRUN"):]; f = lambda k: float(re.search(r"\b%s=(\S+)" % k, r).group(1))
    m = [float(x) for x in re.search(r"lm=(\S+)", r).group(1).split(",")]; return dict(m=m, minor=f("minor"), broken=f("broken"), stray=g.stray(p), apart=re.findall(r"apart (\S+)", s)[-1])
def done(p): return os.path.exists(p) and "\nRUN" in open(p).read()
def off(m): return [i + 1 for i, x in enumerate(m) if abs(x) > LINE]
def on_law(a): return max(map(abs, a["m"])) <= LINE and a["minor"] <= .05 and a["broken"] <= .10
def graded_file(n): p = os.path.join(g.RUNS, n); return p + ("_half" if os.path.exists(p + "_half.txt") else "") + ".txt"
# the page's graded readings (grh7_grade.out, RESULT.md): "on" on the law, "off" off the law, "none" no reading
GRADED = dict(canonical=dict(equal_head_on="on", equal_tenth="none", equal_fifth="none", equal_rest="on", small_head_on="on", small_fifth="on"),
              alt=dict(equal_head_on="on", equal_tenth="none", equal_fifth="none", equal_rest="on", small_head_on="on", small_fifth="on"))
FINER = dict(canonical=("equal_rest", "equal_tenth"), alt=("equal_tenth", "small_head_on"))   # D2: the two falls nearest the line, each footing
def control_reading(f, hq, places):
    """D2 rule 3: the finer control of the same fall (D1's recipe). None if it has not run."""
    p = os.path.join(g.RUNS, "fine_control_%s_%s.txt" % (f, hq))
    if not done(p): return None, "its finer control fine_control_%s_%s has not run%s" % (f, hq, "" if hq.endswith("tenth") else ": add it to the runner with D1's recipe and run it once (D2 rule 3)")
    c = read(p); near = {j for i in places for j in (i - 1, i, i + 1) if 1 <= j <= 11}; hit = sorted(set(off(c["m"])) & near)
    t = "finer control: energy strays %.3f, places off the law %s, galaxies %s kpc apart" % (c["stray"], off(c["m"]) or "none", c["apart"])
    if c["stray"] >= .05: return "none", t + " -> no reading, so the finer fall has none"
    if hit: return "none", t + " -> misses at place(s) %s, where the finer fall misses or next to it: the finer fall has no reading" % hit
    return "off", t + " -> on the law at those places: the finer fall's miss stands off the law"
def d1_fifth(f):
    """D1's reading of the fall at 0.2 of R, from its finer control, with D1's places set right by D3 (grh7_fine.py's rule)"""
    p = os.path.join(g.RUNS, "fine_control_%s_equal_fifth.txt" % f)
    if not done(p): return None
    c = read(p); fo = off(read(graded_file("fall_%s_equal_fifth" % f))["m"]); near = {j for i in fo for j in (i - 1, i, i + 1) if 1 <= j <= 11}
    if c["stray"] >= .05 or set(off(c["m"])) & near: return "none"   # D3: the page's words, where the fall misses or next to it
    return "off"
word = {}
for f in ("canonical", "alt"):
    print("==", f); R = dict(GRADED[f]); turns = []; ready = True
    for hq in FINER[f]:
        n = "fine_fall_%s_%s" % (f, hq); p = os.path.join(g.RUNS, n + ".txt"); G = read(graded_file("fall_%s_%s" % (f, hq)))
        if not done(p): print("  %-32s not in%s" % (n, " yet (running, or stopped without an end; it goes on from its save)" if os.path.exists(p) else "")); ready = False; continue
        a = read(p); m = a["m"]
        print("  %-32s places off the law %s | worst %+.3f | smaller mark %.3f, broken %.4f, energy strays %.3f" % (n, off(m) or "none", max(m, key=abs), a["minor"], a["broken"], a["stray"]))
        print("      beside, no vote: place 1 %+.3f (graded %+.3f), place 9 %+.3f (graded %+.3f), R %+.3f (graded %+.3f); galaxies %s kpc apart (graded %s)" % (m[0], G["m"][0], m[8], G["m"][8], m[10], G["m"][10], a["apart"], G["apart"]))
        if a["stray"] >= .05: print("   -> cannot be read (energy strays by 0.05 or more): says nothing; keeps its graded reading '%s'; does not turn" % GRADED[f][hq]); continue
        if on_law(a): k, t = "on", "on the law"
        else:
            k, t = control_reading(f, hq, off(m))
            if k is None: print("   -> misses;", t); ready = False; continue
        tn = k != GRADED[f][hq]; turns += [hq] if tn else []; R[hq] = k
        print("   -> %s: reading '%s', graded '%s'%s" % (hq, k, GRADED[f][hq], ": TURNS" if tn else ": does not turn"), "|", t)
    print("  page's word NO WORD%s" % (", FRAGILE (turned: %s)" % ", ".join(turns) if turns else "" if ready else " (FRAGILE not decided: not all in)"))
    k5 = d1_fifth(f)
    if k5 is None: print("  word after the fact: not all in (D1's finer control at 0.2 of R has not run)"); continue
    R["equal_fifth"] = k5
    if not ready: print("  word after the fact: not all in"); continue
    nr = sum(v != "none" for v in R.values()); no = sum(v == "off" for v in R.values())
    w = "IT DOES NOT" if no >= 2 else "A REAL FALL MAKES THEM ONE" if nr >= 5 and no <= 1 else "NO WORD"
    print("  readings:", ", ".join("%s %s" % (h, v) for h, v in R.items())); print("  word after the fact (D2): readings %d, off the law %d -> %s" % (nr, no, w))
print("== beside the page's NO WORD and D1's word; replaces neither. FRAGILE does not change the word.")
