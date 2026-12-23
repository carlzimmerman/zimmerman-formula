"""Writes CLF6_COLD_MUTATE.lean: every theorem of CLF6_COLD.lean with one thing in its statement made false and the proof left alone. All must fail to compile. python3 -B make_twin_cold.py ; python3 -B make_twin_cold.py check"""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/CLF6_COLD.lean").read()
SW = [("pushes_apart", "∧ 0 ≤ a * X ^ 2 / (1 - X) := by", "∧ a * X ^ 2 / (1 - X) < 0 := by"), ("held_by_matter", "    k ≤ b := by", "    b < k := by"), ("cold_rule", ": Law a (b - k) (b + a * X - k) := by", ": Law a (b - k) (b + a * X + k) := by"), ("at_rest", ": Law a b (b + a * X) := by", ": Law a b (b - a * X) := by"),
      ("below_law", "(hL : Law a b L) : g < L := by", "(hL : Law a b L) : L < g := by"), ("far_bound", ": k ≤ (1 - c ^ 2) * b := by", ": k ≤ (1 - 2 * c ^ 2) * b := by"), ("thirty_seven", "(1 - 0.37 : ℝ) ^ 5", "(1 - 0.36 : ℝ) ^ 5"),
      ("cold_rule_general", ": Law a (b - k - a * e) (b + a * X - k) := by", ": Law a (b - k + a * e) (b + a * X - k) := by"), ("below_law_general", "(hL : Law a b L) :\n    g < L := by", "(hL : Law a b L) :\n    L < g := by")]
if len(sys.argv) > 1:
    c = open(HERE + "/compile_CLF6_COLD.txt").read(); ok = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c; ax = re.findall(r"'CLF6Cold\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); good = len(ax) == len(SW) and all(set(x.strip() for x in a.replace("\n", " ").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for _, a in ax)
    m = open(HERE + "/compile_CLF6_COLD_MUTATE.txt").read(); L = open(HERE + "/CLF6_COLD_MUTATE.lean").read().split("\n"); st = [(i + 1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]; er = [int(x) for x in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]
    out = [f"certificate: exit 0, no error, no sorry: {ok}; {len(ax)} theorems printed, standard axioms only: {good}"]; bad = 0
    for (a, n), b in zip(st, [x for x, _ in st[1:]] + [len(L) + 1]): f = any(a <= e < b for e in er); bad += not f; out.append(f"  {n:16s} {'fails, as it must' if f else 'COMPILES'}")
    out.append(f"twin: {len(st) - bad} of {len(st)} false statements fail"); print("\n".join(out)); open(HERE + "/check_lean_cold.out", "w").write("\n".join(out) + "\n"); sys.exit(not (ok and good and bad == 0))
s = s[:s.index("#print axioms")]
for n, a, b in SW: assert s.count(a) == 1, (n, s.count(a)); s = s.replace(a, b)
names = [n for n, _, _ in SW]; assert re.findall(r"^theorem (\w+)", s, re.M) == names, re.findall(r"^theorem (\w+)", s, re.M)
for n in names: s = re.sub(rf"^theorem {n}\b", f"theorem {n}_WRONG", s, flags=re.M)
s = s.replace("# CLF6 addendum A2:", "# CLF6 addendum A2, WRONG TWIN (every statement below is false):").replace("namespace CLF6Cold", "namespace CLF6ColdM").replace("end CLF6Cold", "end CLF6ColdM"); open(HERE + "/CLF6_COLD_MUTATE.lean", "w").write(s); print(len(names), "false statements written")
