"""GRH8: the words by the frozen page. python3 -B grh8_grade.py > grh8_grade.out
Each fall: its reading (the half-step run if the full one strays by 0.05 or more); a fall that misses takes its control; a control without a reading,
or one that misses where its fall misses or next to it, leaves the fall with none (GRH7's D3, from the start). Words per footing, never pooled.
Beside, no vote: GRH7's numbers for the same orbits, the energy moved by the cuts and paid from the warmth, OWH10's D7 line at place 9, how far apart the galaxies end.
Information only; adopts nothing; footings never pooled."""
import os, re, grh8_run as g
HERE = os.path.dirname(os.path.abspath(__file__)); GRH7 = os.path.join(HERE, "..", "..", "_external_data", "grh7", "runs")
KNOWN = os.path.join(HERE, "grh8_known.out")
def off(m): return [i + 1 for i, x in enumerate(m) if abs(x) > .10]
def cuts(p):
    c = re.search(r"energy moved by the cuts ([+-]?[0-9.]+) of binding in all, ([0-9.]+) summed without sign(?:; paid from the warmth ([+-]?[0-9.]+), owed ([+-]?[0-9.]+))?", open(p).read())
    return "cuts moved %+.4f, paid from the warmth %s, owed %s" % (float(c.group(1)), c.group(3) or "-", c.group(4) or "-") if c else "cuts: -"
def grh7(n):
    p = os.path.join(GRH7, n); p += ("_half" if os.path.exists(p + "_half.txt") else "") + ".txt"
    if not os.path.exists(p): return "GRH7: -"
    s = open(p).read(); r = s[s.index("\nRUN"):]; m = [float(x) for x in re.search(r"lm=(\S+)", r).group(1).split(",")]; w = max(m, key=abs)
    return "GRH7 (seed 100 lower): worst %+.3f at place %d, galaxies %s kpc apart" % (w, m.index(w) + 1, re.findall(r"apart (\S+)", s)[-1])
known = os.path.exists(KNOWN) and "known answers 1 and 2: PASS" in open(KNOWN).read()
print("GRH8 grade. Known answers 1 and 2:", "PASS" if known else "NOT PASSED (or not in)")
lone_ok = True
for f in g.A0:
    a = g.reading("lone_" + f)
    if a is None: print("  lone_%s not in" % f); lone_ok = False; continue
    m = a["m"]; ok = max(map(abs, m[:10])) <= .05 and abs(m[10]) <= .10 and a["stray"] < .05
    print("  lone_%-10s worst to R/2 %+.3f, at R %+.3f, energy strays %.4f: %s | %s" % (f, max(m[:10], key=abs), m[10], a["stray"], "PASS" if ok else "FAIL", cuts(a["file"]))); lone_ok &= ok
print("Known answer 3 (lone halos):", "PASS" if lone_ok else "NOT PASSED (or not in)")
words = {}
for f in g.A0:
    print("==", f); R = {}; ready = True
    for h, q in g.FALLS:
        n = "fall_%s_%s_%s" % (f, h, q); a = g.reading(n)
        if a is None: print("  %-30s not in" % n); ready = False; continue
        m = a["m"]; tag = os.path.basename(a["file"])[:-4]
        print("  %-34s worst %+.3f, places off %s, smaller mark %.3f, broken %.4f, energy strays %.4f, galaxies %.1f kpc apart | %s | %s" % (tag, max(m, key=abs), off(m) or "none", a["minor"], a["broken"], a["stray"], a["apart"], cuts(a["file"]), grh7(n)))
        if a["stray"] >= .05: R[n] = ("none", "energy strays by 0.05 or more, with half steps too"); print("     -> no reading (energy)"); continue
        if a["on"]: R[n] = ("on", ""); print("     -> on the law"); continue
        cn, _ = g.control(n); c = g.reading(cn)
        if c is None: print("     -> misses; its control %s not in" % cn); ready = False; continue
        fo = off(m); near = sorted({j for i in fo for j in (i - 1, i, i + 1) if 1 <= j <= 11}); hit = sorted(set(off(c["m"])) & set(near)); x9 = c["m"][8]
        d7 = "slow settling under any rule" if abs(x9) >= .08 else "the miss belongs to the rule" if abs(x9) <= .05 else "says nothing"
        print("     control %-30s places off %s, at places %s: %s | energy strays %.4f, broken %.4f, galaxies %.1f kpc apart | %s | beside, OWH10's D7 line at place 9 (%+.3f): %s"
              % (os.path.basename(c["file"])[:-4], off(c["m"]) or "none", near, ", ".join("%+.3f" % c["m"][i - 1] for i in near), c["stray"], c["broken"], c["apart"], cuts(c["file"]), x9, d7))
        if c["stray"] >= .05: R[n] = ("none", "its control has no reading (energy)")
        elif hit: R[n] = ("none", "its control misses at place(s) %s, where the fall misses or next to it" % hit)
        elif c["broken"] > .10: R[n] = ("none", "its control runs away (broken share over 0.10)")
        else: R[n] = ("off", "two halos" if a["minor"] > .05 else "runaway" if a["broken"] > .10 else "")
        print("     ->", {"none": "no reading", "off": "off the law"}[R[n][0]] + (": " + R[n][1] if R[n][1] else ""))
    if not ready: print("  word: not all in"); continue
    nr = sum(v[0] != "none" for v in R.values()); no = sum(v[0] == "off" for v in R.values()); bad = any(v[0] == "off" and v[1] for v in R.values())
    w = "NO WORD (a known answer has not passed)" if not (known and lone_ok) else "IT DOES NOT" if no >= 2 or bad else "A REAL FALL MAKES THEM ONE" if nr >= 5 and no <= 1 else "NO WORD"
    words[f] = w; print("  readings %d, off the law %d%s -> %s" % (nr, no, " (two halos or a runaway among them)" if bad else "", w))
    if not w.startswith("NO WORD"):
        gap = sorted((abs(max(map(abs, g.reading(n)["m"])) - .10), n) for n in R if R[n][0] != "none")
        print("  after the vote, finer (page, section 3): the two falls nearest the line:", ", ".join("%s (gap %.4f)" % (n, d) for d, n in gap[:2]))
print("== words, each footing, never pooled:", "; ".join("%s %s" % kv for kv in words.items()) or "not all in")
