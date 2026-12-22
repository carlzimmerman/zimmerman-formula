"""Writes CLF2_MUTATE.lean: every theorem of CLF2.lean with one thing in its statement made false and the proof left alone. All must fail to compile. python3 -B make_twin.py ; python3 -B make_twin.py check"""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/CLF2.lean").read()
SW = [("tail_first", "(-(m * exp (-(m * r)))) r := by", "(m * exp (-(m * r))) r := by"), ("tail_second", "(m ^ 2 * exp (-(m * r))) r := by", "(-(m ^ 2 * exp (-(m * r)))) r := by"),
      ("tail_pull", "((1 + m * r) * exp (-(m * r)) / r ^ 2) r := by", "((1 - m * r) * exp (-(m * r)) / r ^ 2) r := by"), ("share_deriv", "(-(x * exp (-x))) x := by", "(-((1 + x) * exp (-x))) x := by"),
      ("share_anti", "StrictAntiOn (fun x : ℝ => (1 + x) * exp (-x)) (Set.Ici 0) := by", "StrictMonoOn (fun x : ℝ => (1 + x) * exp (-x)) (Set.Ici 0) := by"), ("share_le_one", "(1 + x) * exp (-x) ≤ 1 := by", "(1 + x) * exp (-x) ≤ 1 / 2 := by"),
      ("share_distance", "(1 + m * d₂) * exp (-(m * d₂)) < (1 + m * d₁) * exp (-(m * d₁)) :=", "(1 + m * d₁) * exp (-(m * d₁)) < (1 + m * d₂) * exp (-(m * d₂)) :="), ("share_stiffness", "(1 + m₂ * d) * exp (-(m₂ * d)) < (1 + m₁ * d) * exp (-(m₁ * d)) :=", "(1 + m₁ * d) * exp (-(m₁ * d)) < (1 + m₂ * d) * exp (-(m₂ * d)) :="),
      ("extra_pull", "F ≤ F - m ^ 2 * X * V := by", "F ≤ F + m ^ 2 * X * V := by"), ("deep_uniform", "2 * p ^ 2 - 2 = 0 ↔ p = 1 ∨ p = -1 := by", "2 * p ^ 2 - 2 = 0 ↔ p = 1 := by"),
      ("no_single", "(h : U ≤ a) :", "(h : a ≤ U) :"), ("today", "(¬ ∃ m : ℝ, m ≤ 3.52 ∧ 6.3 < m) ∧", "(¬ ∃ m : ℝ, m ≤ 6.52 ∧ 6.3 < m) ∧")]
if len(sys.argv) > 1:
    c = open(HERE + "/compile_CLF2.txt").read(); ok = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c; ax = re.findall(r"'CLF2\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); good = all(set(x.strip() for x in a.replace("\n", " ").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for _, a in ax)
    m = open(HERE + "/compile_CLF2_MUTATE.txt").read(); L = open(HERE + "/CLF2_MUTATE.lean").read().split("\n"); st = [(i + 1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]; er = [int(x) for x in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]
    out = [f"certificate: exit 0, no error, no sorry: {ok}; {len(ax)} theorems printed, standard axioms only: {good}"]; bad = 0
    for (a, n), b in zip(st, [x for x, _ in st[1:]] + [len(L) + 1]): f = any(a <= e < b for e in er); bad += not f; out.append(f"  {n:16s} {'fails, as it must' if f else 'COMPILES'}")
    out.append(f"twin: {len(st) - bad} of {len(st)} false statements fail"); print("\n".join(out)); open(HERE + "/check_lean.out", "w").write("\n".join(out) + "\n"); sys.exit(not (ok and good and bad == 0))
s = s[:s.index("#print axioms")]
for n, a, b in SW: assert s.count(a) == 1, (n, s.count(a)); s = s.replace(a, b)
names = [n for n, _, _ in SW]; assert re.findall(r"^theorem (\w+)", s, re.M) == names, re.findall(r"^theorem (\w+)", s, re.M)
for n in names: s = re.sub(rf"^theorem {n}\b", f"theorem {n}_WRONG", s, flags=re.M)
s = s.replace("# CLF2:", "# CLF2, WRONG TWIN (every statement below is false):").replace("namespace CLF2", "namespace CLF2M").replace("end CLF2", "end CLF2M"); open(HERE + "/CLF2_MUTATE.lean", "w").write(s); print(len(names), "false statements written")
