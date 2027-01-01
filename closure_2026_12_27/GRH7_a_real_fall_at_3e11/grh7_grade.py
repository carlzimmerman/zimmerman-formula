"""GRH7: the four controls (one push for all calm charge) of the four falls that missed, and the word each footing gets by the frozen page. python3 -B grh7_grade.py
The runs were made by grh7_run.py (controls.log, 28 and 29 December); this reads their saves only. Information only; adopts nothing; footings never pooled."""
import re, os, grh7_run as g
LINE = .10
def read(p):
    s = open(p).read(); r = s[s.index("\nRUN"):]; f = lambda k: float(re.search(r"\b%s=(\S+)" % k, r).group(1))
    m = [float(x) for x in re.search(r"lm=(\S+)", r).group(1).split(",")]; return dict(m=m, minor=f("minor"), broken=f("broken"), stray=g.stray(p), apart=re.findall(r"apart (\S+)", s)[-1])
def used(n):
    """the run the runner stopped at: full steps if the energy strays by less than 0.05, else half steps"""
    p = os.path.join(g.RUNS, n); a = read(p + ".txt")
    if a["stray"] < .05 or not os.path.exists(p + "_half.txt"): return n, a
    return n + "_half", read(p + "_half.txt")
def off(m): return [i + 1 for i, x in enumerate(m) if abs(x) > LINE]
words = {}
for f in ("canonical", "alt"):
    print("==", f); res = []
    for q in ("tenth", "fifth"):
        fn, fa = used("fall_%s_equal_%s" % (f, q)); cn, ca = used("control_%s_equal_%s" % (f, q))
        for n, a in ((fn, fa), (cn, ca)):
            print("  %-36s places off the law %s | 8 to 11: %s | smaller mark %.3f, broken %.4f, energy strays %.3f, galaxies %s kpc apart" % (n, off(a["m"]) or "none", ", ".join("%+.3f" % x for x in a["m"][7:]), a["minor"], a["broken"], a["stray"], a["apart"]))
        if "_half" in cn and ca["stray"] >= .05:
            k = "control has no reading (energy strays by 0.05 or more with half steps too)"
            p = os.path.join(g.RUNS, "control_%s_equal_%s.txt" % (f, q)); print("      full steps: energy strays %.3f" % read(p)["stray"])
        else:
            near = [i for i in off(ca["m"]) if abs(i - 9) <= 1]; bad = ca["minor"] > .05 or ca["broken"] > .10
            k = ("control misses as well, at place(s) %s: the fall has no reading" % near) if near else ("control misses elsewhere only (%s)" % off(ca["m"]) if off(ca["m"]) else "control on the law") + ": the fall's miss stands as a reading off the law"
            if bad: k += " (control: two halos or a runaway)"
        print("   ->", q, ":", k); res.append(k)
    words[f] = res
print("== words by the page (six falls a footing; four on the law, edge included). The page takes its control from OWH9, whose rules for no reading include the control; OWH10, with the same rule,")
print("   gave its fall at 1e11 Msun (alt, equal halves at 0.2 of R) no reading because its control strayed in energy by 0.053 with half steps too. That is followed here: a fall whose control has no reading has none.")
for f, res in words.items():
    noread = sum("fall has no reading" in k for k in res); unclear = sum("control has no reading" in k for k in res); offl = 2 - noread - unclear
    if unclear:
        n, o = 6 - noread - unclear, offl; w = "IT DOES NOT" if o >= 2 else "A REAL FALL MAKES THEM ONE" if n >= 5 and o <= 1 else "NO WORD"
        n2, o2 = 6 - noread, offl + unclear; w2 = "IT DOES NOT" if o2 >= 2 else "A REAL FALL MAKES THEM ONE" if n2 >= 5 and o2 <= 1 else "NO WORD"
        print("  %s: %d control(s) without a reading; as OWH10, their falls have none: readings %d, off the law %d -> %s | beside, no vote: if a control without a reading left its fall's miss standing, readings %d, off %d -> %s" % (f, unclear, n, o, w, n2, o2, w2))
    else:
        n = 6 - noread; print("  %s: readings %d, off the law %d -> %s" % (f, n, offl, "IT DOES NOT" if offl >= 2 else "A REAL FALL MAKES THEM ONE" if n >= 5 and offl <= 1 else "NO WORD"))
