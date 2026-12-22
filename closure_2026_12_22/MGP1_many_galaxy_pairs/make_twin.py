"""Writes MGP1_MUTATE.lean: every theorem of MGP1.lean with one thing in its statement made false and the proof left alone. All must fail to compile. python3 -B make_twin.py ; python3 -B make_twin.py check"""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/MGP1.lean").read()
SW = [("pull_floor", "b1 + b2 ≤ pull h b1 b2 Q1 Q2 q1 q2 := by", "2 * (b1 + b2) ≤ pull h b1 b2 Q1 Q2 q1 q2 := by"), ("pull_le", "pull h b1 b2 Q1 Q2 q1 q2 ≤ (b1 + Q1) + (b2 + Q2) := by", "pull h b1 b2 Q1 Q2 q1 q2 ≤ b1 + b2 := by"),
      ("softer_slower", "pull k b1 b2 Q1 Q2 q1 q2 ≤ pull h b1 b2 Q1 Q2 q1 q2 := by", "pull h b1 b2 Q1 Q2 q1 q2 ≤ pull k b1 b2 Q1 Q2 q1 q2 := by"), ("more_held_slower", "pull h b1 b2 Q1 Q2 r1 r2 ≤ pull h b1 b2 Q1 Q2 q1 q2 := by", "pull h b1 b2 Q1 Q2 q1 q2 ≤ pull h b1 b2 Q1 Q2 r1 r2 := by"),
      ("score", "+ ((∑ i ∈ s, w i) + c) * (A - (∑ i ∈ s, w i * x i) / ((∑ i ∈ s, w i) + c)) ^ 2 := by", "+ ((∑ i ∈ s, w i) - c) * (A - (∑ i ∈ s, w i * x i) / ((∑ i ∈ s, w i) + c)) ^ 2 := by"),
      ("score_min", "/ ((∑ i ∈ s, w i) + c) ≤ (∑ i ∈ s, w i * (x i - A) ^ 2) + c * A ^ 2 := by", "/ ((∑ i ∈ s, w i) + c) + 1 ≤ (∑ i ∈ s, w i * (x i - A) ^ 2) + c * A ^ 2 := by")]
if len(sys.argv) > 1:
    c = open(HERE + "/compile_MGP1.txt").read(); ok = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c; ax = re.findall(r"'MGP1\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); good = all(set(x.strip() for x in a.replace("\n", " ").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for _, a in ax)
    m = open(HERE + "/compile_MGP1_MUTATE.txt").read(); L = open(HERE + "/MGP1_MUTATE.lean").read().split("\n"); st = [(i + 1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]; er = [int(x) for x in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]
    out = [f"certificate: exit 0, no error, no sorry: {ok}; {len(ax)} theorems printed, standard axioms only: {good}"]; bad = 0
    for (a, n), b in zip(st, [x for x, _ in st[1:]] + [len(L) + 1]): f = any(a <= e < b for e in er); bad += not f; out.append(f"  {n:16s} {'fails, as it must' if f else 'COMPILES'}")
    out.append(f"twin: {len(st) - bad} of {len(st)} false statements fail"); print("\n".join(out)); open(HERE + "/check_lean.out", "w").write("\n".join(out) + "\n"); sys.exit(not (ok and good and bad == 0))
s = s[:s.index("#print axioms")]
for n, a, b in SW: assert s.count(a) == 1, (n, s.count(a)); s = s.replace(a, b)
names = [n for n, _, _ in SW]; assert re.findall(r"^theorem (\w+)", s, re.M) == names, re.findall(r"^theorem (\w+)", s, re.M)
for n in names: s = re.sub(rf"^theorem {n}\b", f"theorem {n}_WRONG", s, flags=re.M)
s = s.replace("# MGP1:", "# MGP1, WRONG TWIN (every statement below is false):").replace("namespace MGP1", "namespace MGP1M").replace("end MGP1", "end MGP1M"); open(HERE + "/MGP1_MUTATE.lean", "w").write(s); print(len(names), "false statements written")
