"""OPR7 G5: CLF3's own programs run on this lane's mu_L (source read-only, output redirected), all three counts.
python3 -B opr7_curves.py halo <theta> | sparc <theta> | curves <theta> <footing> | join.  Scratch: OPR7_SCRATCH."""
import os, sys, json, re; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.abspath(os.path.join(HERE, "..", "CLF3_soft_where_held")); SC = os.environ["OPR7_SCRATCH"]; os.environ["CLF3_SCRATCH"] = SC; sys.path.insert(0, D)
MUL = (1, 2, 3, 4, 5, 6.3, 8, 10); what = sys.argv[1]
def run(name, args, subs):
    s = open(f"{D}/{name}").read()
    for a, b in subs: assert a in s, a; s = s.replace(a, b)
    sys.argv = [f"{D}/{name}"] + args; exec(compile(s, f"{D}/{name}", "exec"), {"__file__": f"{D}/{name}", "__name__": "__main__"})
if what == "halo": run("clf3_halo.py", ["table", sys.argv[2]], [('open(f"{HERE}/', 'open(f"{SC}/'), ("MU = (6.3, 10, 16, 25, 40)", f"MU = {MUL}")])
if what == "sparc": run("clf3_sparc.py", sys.argv[2:3], [('open(f"{HERE}/', 'open(f"{SC}/'), ("MU = (6.3, 10, 16, 25, 40)", f"MU = {MUL}")])
if what == "curves": run("clf3_curves.py", sys.argv[2:4], [('open(f"{HERE}/', f'open(f"{SC}/'), ("MU = (2, 4, 6.3, 10, 16, 25, 40)", f"MU = {MUL}")])
if what == "join":
    L = []; R = {}; bad = 0
    def rd(f): return open(f).read()
    for th in (0.5, 0.8, 0.95):
        sp_ = rd(f"{SC}/clf3_sparc_{th:g}.out")
        for f in ("canonical", "alt"):
            cu = rd(f"{SC}/clf3_curves_{th:g}_{f}.out")
            for m in MUL:
                a = re.search(rf"{f}\s+mu\s+{m:g}: \(a\) beyond the edge\s+(\d+) \(\s*([\d.]+).*?own pull:\s+(\d+) galaxies \(\s*([\d.]+)", sp_); c = re.search(rf"{f}\s+mu\s+{m:g}: \(c\)\s+(\d+) galaxies fail \(\s*([\d.]+)", cu); v = [float(a[2]), float(a[4]), float(c[2])]
                R[f"{f}|{th:g}|{m:g}"] = dict(a=v[0], b=v[1], c=v[2], PASS=v[0] <= 5 and v[2] <= 5, strict=max(v) <= 5)
                for nm, val in ((f"{D}/clf3_sparc_{th:g}.out", v[:2]), (f"{D}/clf3_curves_{th:g}_{f}.out", v[2:])):                      # control 1: CLF3's stored counts
                    if os.path.exists(nm):
                        s = rd(nm); q = re.search(rf"{f}\s+mu\s+{m:g}: \(a\) beyond the edge\s+\d+ \(\s*([\d.]+).*?own pull:\s+\d+ galaxies \(\s*([\d.]+)", s) if "sparc" in nm else re.search(rf"{f}\s+mu\s+{m:g}: \(c\)\s+\d+ galaxies fail \(\s*([\d.]+)", s)
                        if q: ok = [float(x) for x in q.groups()] == val; bad += not ok; R["n_check"] = R.get("n_check", 0) + 1
    n = R.pop("n_check"); L.append(f"{'PASS' if not bad else 'FAIL'} CLF3's stored counts come back exactly in {n-bad} of {n} rows"); L.append("share of 153 SPARC galaxies that fail, per cent: (a) last point beyond the edge / (b) any point the law cannot hold / (c) pull low at 3 points. PASS = (a) and (c) at most 5; + = (b) too")
    for f in ("canonical", "alt"):
        for th in (0.5, 0.8, 0.95): L.append(f"{f:9s} theta {th:4g}: " + "  ".join(f"mu {m:g}: {r['a']:.1f}/{r['b']:.1f}/{r['c']:.1f} {'PASS' if r['PASS'] else 'FAIL'}{'+' if r['strict'] else ''}" for m in MUL for r in [R[f'{f}|{th:g}|{m:g}']]))
    print("\n".join(L)); json.dump(R, open(f"{HERE}/opr7_curves.json", "w"), indent=1); open(f"{HERE}/opr7_curves.out", "w").write("\n".join(L) + "\n")
