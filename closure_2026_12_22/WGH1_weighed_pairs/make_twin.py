"""Writes WGH1_MUTATE.lean: every theorem of WGH1.lean with one thing in its statement made false and the proof left alone. All must fail to compile. python3 -B make_twin.py ; python3 -B make_twin.py check"""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/WGH1.lean").read()
SW = [("returns", "alpha s w T (fun i => a * T i) = a := by", "alpha s w T (fun i => a * T i) = a + 1 := by"), ("offset", "= alpha s w T y + alpha s w T d := by", "= alpha s w T y - alpha s w T d := by"),
      ("deficit", "S / R < S / W := by", "S / W < S / R := by"), ("half_log", "= 1 / 2 * Real.log a := by", "= 2 * Real.log a := by"),
      ("recentre", "= (∑ i ∈ s, w i * ((x i - m) - (A - m)) ^ 2) + c * (A - m) ^ 2 := by", "= (∑ i ∈ s, w i * ((x i - m) - (A + m)) ^ 2) + c * (A - m) ^ 2 := by"), ("away_costs", "c * (A - m) ^ 2 < c * (B - m) ^ 2 := by", "c * (B - m) ^ 2 < c * (A - m) ^ 2 := by")]
if len(sys.argv) > 1:
    c = open(HERE + "/compile_WGH1.txt").read(); ok = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c; ax = re.findall(r"'WGH1\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); good = all(set(x.strip() for x in a.replace("\n", " ").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for _, a in ax)
    m = open(HERE + "/compile_WGH1_MUTATE.txt").read(); L = open(HERE + "/WGH1_MUTATE.lean").read().split("\n"); st = [(i + 1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]; er = [int(x) for x in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]
    out = [f"certificate: exit 0, no error, no sorry: {ok}; {len(ax)} theorems printed, standard axioms only: {good}"]; bad = 0
    for (a, n), b in zip(st, [x for x, _ in st[1:]] + [len(L) + 1]): f = any(a <= e < b for e in er); bad += not f; out.append(f"  {n:16s} {'fails, as it must' if f else 'COMPILES'}")
    out.append(f"twin: {len(st) - bad} of {len(st)} false statements fail"); print("\n".join(out)); open(HERE + "/check_lean.out", "w").write("\n".join(out) + "\n"); sys.exit(not (ok and good and bad == 0))
s = s[:s.index("#print axioms")]
for n, a, b in SW: assert s.count(a) == 1, (n, s.count(a)); s = s.replace(a, b)
names = [n for n, _, _ in SW]; assert re.findall(r"^theorem (\w+)", s, re.M) == names, re.findall(r"^theorem (\w+)", s, re.M)
for n in names: s = re.sub(rf"^theorem {n}\b", f"theorem {n}_WRONG", s, flags=re.M)
s = s.replace("# WGH1:", "# WGH1, WRONG TWIN (every statement below is false):").replace("namespace WGH1", "namespace WGH1M").replace("end WGH1", "end WGH1M"); open(HERE + "/WGH1_MUTATE.lean", "w").write(s); print(len(names), "false statements written")
