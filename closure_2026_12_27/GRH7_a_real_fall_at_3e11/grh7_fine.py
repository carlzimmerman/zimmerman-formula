"""GRH7, D1: the four finer controls read by the rules fixed before they ran (DEPARTURES.md), with D1's places set right to the page's words by D3. python3 -B grh7_fine.py
A word after the fact, beside the page's NO WORD, never replacing it. Information only; adopts nothing; footings never pooled."""
import os, re, grh7_run as g
LINE = .10
def read(p):
    """as grh7_grade.py: the last RUN line's misses at 11 places, smaller mark, broken share, largest energy stray, last distance between the galaxies"""
    s = open(p).read(); r = s[s.index("\nRUN"):]; f = lambda k: float(re.search(r"\b%s=(\S+)" % k, r).group(1))
    m = [float(x) for x in re.search(r"lm=(\S+)", r).group(1).split(",")]; return dict(m=m, minor=f("minor"), broken=f("broken"), stray=g.stray(p), apart=re.findall(r"apart (\S+)", s)[-1])
def off(m): return [i + 1 for i, x in enumerate(m) if abs(x) > LINE]
def near_off(m): return [i for i in off(m) if abs(i - 9) <= 1]   # D1's list, places 8 to 10: printed beside (D3)
def fall_off(f, q): p = os.path.join(g.RUNS, "fall_%s_equal_%s" % (f, q)); return off(read(p + ("_half" if os.path.exists(p + "_half.txt") else "") + ".txt")["m"])
def near_page(m, fo): near = {j for i in fo for j in (i - 1, i, i + 1) if 1 <= j <= 11}; return sorted(set(off(m)) & near)   # D3: the page's words, where the fall misses or next to it: governs
out = {}; side = {}
for f in ("canonical", "alt"):
    print("==", f); res = []; res1 = []
    for q in ("tenth", "fifth"):
        n = "fine_control_%s_equal_%s" % (f, q); p = os.path.join(g.RUNS, n + ".txt")
        if not (os.path.exists(p) and "\nRUN" in open(p).read()): print("  %-34s not in" % n); res.append("not in"); res1.append("not in"); continue
        a = read(p); m = a["m"]; x9 = m[8]
        d7 = "slow settling under any rule" if abs(x9) >= .08 else "the miss belongs to the rule" if abs(x9) <= .05 else "says nothing"
        print("  %-34s places off the law %s | 8 to 11: %s | smaller mark %.3f, broken %.4f, energy strays %.3f, galaxies %s kpc apart" % (n, off(m) or "none", ", ".join("%+.3f" % v for v in m[7:]), a["minor"], a["broken"], a["stray"], a["apart"]))
        print("      beside, no vote (OWH10's D7 lines at place 9, %+.3f): %s" % (x9, d7))
        fo = fall_off(f, q); nb = sorted({j for i in fo for j in (i - 1, i, i + 1) if 1 <= j <= 11}); tail = " (control: two halos or a runaway)" if a["minor"] > .05 or a["broken"] > .10 else ""
        if a["stray"] >= .05: k = k1 = "no reading (energy strays by 0.05 or more): its fall has none"
        else:
            k = "misses at place(s) %s, where its fall misses (%s) or next to it: its fall has no reading" % (near_page(m, fo), fo) if near_page(m, fo) else "on the law at places %s: its fall's miss stands off the law" % nb + tail
            k1 = "misses at place(s) %s: its fall has no reading" % near_off(m) if near_off(m) else "on the law at places 8 to 10: its fall's miss stands off the law" + tail
        print("   ->", q, "(D3, the page's words, governs):", k); print("      beside, D1's list of places 8 to 10:", k1); res.append(k); res1.append(k1)
    out[f] = res; side[f] = res1
def word(res): noread = sum("has none" in k or "has no reading" in k for k in res); offl = sum("stands off" in k for k in res); n = 6 - noread; return "readings %d, off the law %d -> %s" % (n, offl, "IT DOES NOT" if offl >= 2 else "A REAL FALL MAKES THEM ONE" if n >= 5 and offl <= 1 else "NO WORD")
print("== words after the fact (D1 with D3), beside the page's NO WORD; six falls a footing, four already on the law")
for f in out:
    if "not in" in out[f]: print("  %s: not all in" % f); continue
    print("  %s: %s   | beside, by D1's list of places 8 to 10: %s" % (f, word(out[f]), word(side[f])))
