"""Writes CLF5_MUTATE.lean: every theorem of CLF5.lean with one thing in its statement made false and the proof left alone. All must fail to compile. python3 -B make_twin.py ; python3 -B make_twin.py check"""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/CLF5.lean").read()
SW = [("edge", ": t = (1 + X) * (X - c) / (1 + c) := by", ": t = (1 + X) * (X + c) / (1 + c) := by"), ("edge_soft", ": t = X * (1 + X) := by", ": t = X * X := by"), ("shrinks", "(1 + X) * (X - d) / (1 + d) < (1 + X) * (X - c) / (1 + c) := by", "(1 + X) * (X - c) / (1 + c) < (1 + X) * (X - d) / (1 + d) := by"),
      ("spare_charge", ": c < X := by", ": X < c := by"), ("more_pull", ": law m ≤ law n := by", ": law n ≤ law m := by"), ("stiff_mass", "k * (f R * R ^ 3 / 3) ≤ k *", "k * (f R * R ^ 3 / 2) ≤ k *"), ("joint", "L ≤ sqrt (a ^ 2 + b ^ 2) := by", "L ≤ sqrt (a ^ 2 - b ^ 2) := by")]
if len(sys.argv) > 1:
    c = open(HERE + "/compile_CLF5.txt").read(); ok = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c; ax = re.findall(r"'CLF5\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); good = len(ax) == len(SW) and all(set(x.strip() for x in a.replace("\n", " ").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for _, a in ax)
    m = open(HERE + "/compile_CLF5_MUTATE.txt").read(); L = open(HERE + "/CLF5_MUTATE.lean").read().split("\n"); st = [(i + 1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]; er = [int(x) for x in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]
    out = [f"certificate: exit 0, no error, no sorry: {ok}; {len(ax)} theorems printed, standard axioms only: {good}"]; bad = 0
    for (a, n), b in zip(st, [x for x, _ in st[1:]] + [len(L) + 1]): f = any(a <= e < b for e in er); bad += not f; out.append(f"  {n:16s} {'fails, as it must' if f else 'COMPILES'}")
    out.append(f"twin: {len(st) - bad} of {len(st)} false statements fail"); print("\n".join(out)); open(HERE + "/check_lean.out", "w").write("\n".join(out) + "\n"); sys.exit(not (ok and good and bad == 0))
s = s[:s.index("#print axioms")]
for n, a, b in SW: assert s.count(a) == 1, (n, s.count(a)); s = s.replace(a, b)
names = [n for n, _, _ in SW]; assert re.findall(r"^theorem (\w+)", s, re.M) == names, re.findall(r"^theorem (\w+)", s, re.M)
for n in names: s = re.sub(rf"^theorem {n}\b", f"theorem {n}_WRONG", s, flags=re.M)
s = re.sub(r"\bedge hX\b", "edge_WRONG hX", s)
s = s.replace("# CLF5:", "# CLF5, WRONG TWIN (every statement below is false):").replace("namespace CLF5", "namespace CLF5M").replace("end CLF5", "end CLF5M"); open(HERE + "/CLF5_MUTATE.lean", "w").write(s); print(len(names), "false statements written")
