"""GRH7: where the energy that strays comes from, in every finished run. python3 -B grh7_energy.py
After every word and no part of any: no line was set for it and no reading changes. It reads the program's own books:
the energy at the end against the start (stray), the energy moved each time the cubes are cut anew (summed with and without sign),
and the charge's books (lent, owed), all as shares of the binding. What is left after the cuts is the motion's own stray plus the books.
Information only; adopts nothing; footings never pooled."""
import glob, os, re, grh7_run as g
def row(p):
    s = open(p).read()
    if "\nRUN" not in s: return None
    r = s[s.index("\nRUN"):]; f = lambda k: float(re.search(r"\b%s=(\S+)" % k, r).group(1))
    c = re.search(r"CUBES cut (\d+) times, \d+ points at the end, energy moved by the cuts ([+-]?[0-9.]+) of binding in all, ([0-9.]+)", s)
    return dict(big=g.stray(p), end=f("stray"), lent=f("lent"), owed=f("owed"), cuts=int(c.group(1)), net=float(c.group(2)), abs=float(c.group(3)), brk=int(f("brk")),
                apart=float(re.findall(r"apart (\S+)", s)[-1]))
K = [("lone halos", "lone_"), ("falls", "fall_"), ("controls (one push for all calm charge)", "control_"), ("finer controls (D1)", "fine_control_"), ("finer falls (D2)", "fine_fall_")]
print("shares of the binding | largest stray (the page's line reads this) | stray at the end | moved by the cuts, net | the end less the cuts | cuts summed without sign | lent, owed | breakings | galaxies apart at the end, kpc")
allc = []
for name, pre in K:
    print("==", name)
    for p in sorted(glob.glob(os.path.join(g.RUNS, pre + "*.txt"))):
        a = row(p); n = os.path.basename(p)[:-4]
        if a is None: print("  %-36s not in yet" % n); continue
        left = a["end"] - a["net"]
        print("  %-36s %.4f | %+.4f | %+.4f | %+.4f | %.3f | %+.4f, %+.4f | %3d | %6.1f" % (n, a["big"], a["end"], a["net"], left, a["abs"], a["lent"], a["owed"], a["brk"], a["apart"]))
        if "control" in pre: allc.append((n, a, left))
if allc:
    L = [abs(x[2]) for x in allc]; N = [x[1]["net"] for x in allc]
    print("== the %d controls, coarse, half steps and finer: the end less the cuts at most %.4f in size; moved by the cuts %+.4f to %+.4f, every one %s" % (len(allc), max(L), min(N), max(N), "added (above zero)" if min(N) > 0 else "not all of one sign"))
    print("   the charge's books close in every control (lent and owed %.4f at most in size)" % max(max(abs(x[1]["lent"]), abs(x[1]["owed"])) for x in allc))
