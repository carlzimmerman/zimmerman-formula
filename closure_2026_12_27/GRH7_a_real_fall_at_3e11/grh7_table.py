"""GRH7: the numbers of the lone halos and the falls, without the word (the controls have not run). Information only; adopts nothing; footings never pooled."""
import re, grh7_run as g, os
for n in [k for k in g.J if k.startswith("lone") or k.startswith("fall")]:
    p = os.path.join(g.RUNS, n); q = "_half" if os.path.exists(p + "_half.txt") else ""; p += q + ".txt"; s = open(p).read(); r = s[s.index("\nRUN"):]
    f = lambda k: float(re.search(r"\b%s=(\S+)" % k, r).group(1)); m = [float(x) for x in re.search(r"lm=(\S+)", r).group(1).split(",")]; w = max(m, key=abs)
    apart = re.findall(r"apart (\S+)", s)[-1]
    print("%-34s worst %+.3f at place %2d of 11 (11 is R), edge %+.3f, smaller mark %.3f, broken %.4f, energy strays at most %.3f, galaxies %s kpc apart: %s" % (n + q, w, m.index(w) + 1, m[10], f("minor"), f("broken"), g.stray(p), apart, "within the lines" if max(map(abs, m)) <= .10 and f("minor") <= .05 and f("broken") <= .10 and g.stray(p) < .05 else "MISS: control owed" if g.stray(p) < .05 else "energy"))
