"""Writes CLF1_MUTATE.lean: every theorem of CLF1.lean with one thing in its statement made false and the proof left alone. All must fail to compile. python3 -B make_twin.py ; python3 -B make_twin.py check"""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/CLF1.lean").read()
SW = [("sigma_time", "(σt + ⟪s, v⟫ + ⟪a, y⟫ + h1) t := by", "(σt + ⟪a, y⟫ + h1) t := by"), ("sigma_space", "(innerSL ℝ (s + b' t)) y := by", "(innerSL ℝ s) y := by"),
      ("xi_frame", "+ (f - h1 + ‖v‖ ^ 2 / 2) := by", "+ (f - h1 - ‖v‖ ^ 2 / 2) := by"), ("xi_frame_same", "(f + ‖v‖ ^ 2 / 2)) + ‖s + v‖", "(f - ‖v‖ ^ 2 / 2)) + ‖s + v‖"),
      ("grad_untouched", "HasFDerivAt Xi L (y + b)) :", "HasFDerivAt Xi L y) :"), ("falls_iff", "acc = -gφ ↔ gX = 0", "acc = -gφ ↔ gX = gφ"), ("share", "gX = -(s • g) := by", "gX = s • g := by"),
      ("tide_ratio", "= (R / d) ^ 2 := by", "= R / d := by"), ("uneven", "V ^ 2 / d * (r / d) ^ 2 := by\n  have h1", "V ^ 2 / d * (r / d) ^ 3 := by\n  have h1"),
      ("same_law", "g - g / (1 + g) = g ^ 2 / (1 + g) := by", "g - g / (1 + g) = g / (1 + g) := by"), ("stiff_across", "1 - lam ≤ 1 / (1 - p) - lam := by", "2 - lam ≤ 1 / (1 - p) - lam := by"),
      ("stiff_radial", "1 - lam ≤ 1 / (1 - p) ^ 2 - lam := by", "2 - lam ≤ 1 / (1 - p) ^ 2 - lam := by"), ("empty_unstable", "(h : 1 < lam)", "(h : 1 ≤ lam)"), ("enters", "= g * (1 - lam / (1 + g)) := by", "= g * (1 - lam) := by"),
      ("enters_le", "≤ g ^ 2 := by\n  have : g ^ 2 / (1 + g) ≤ g ^ 2", "≤ g ^ 3 := by\n  have : g ^ 2 / (1 + g) ≤ g ^ 2"), ("kinetic_ge", "    1 - (w₁ * m₁ + w₂ * m₂) ≤\n      1 -", "    1 - (w₁ * m₁ + w₂ * m₂) / 2 ≤\n      1 -"), ("not_standing", "x ≤ 1 / 1.8 := by", "x ≤ 1 / 2 := by")]
if len(sys.argv) > 1:
    c = open(HERE + "/compile_CLF1.txt").read(); ok = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c; ax = re.findall(r"'CLF1\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); good = all(set(x.strip() for x in a.replace("\n", " ").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for _, a in ax)
    m = open(HERE + "/compile_CLF1_MUTATE.txt").read(); L = open(HERE + "/CLF1_MUTATE.lean").read().split("\n"); st = [(i + 1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]; er = [int(x) for x in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]
    out = [f"certificate: exit 0, no error, no sorry: {ok}; {len(ax)} theorems printed, standard axioms only: {good}"]; bad = 0
    for (a, n), b in zip(st, [x for x, _ in st[1:]] + [len(L) + 1]): f = any(a <= e < b for e in er); bad += not f; out.append(f"  {n:16s} {'fails, as it must' if f else 'COMPILES'}")
    out.append(f"twin: {len(st) - bad} of {len(st)} false statements fail"); print("\n".join(out)); open(HERE + "/check_lean.out", "w").write("\n".join(out) + "\n"); sys.exit(not (ok and good and bad == 0))
s = s[:s.index("#print axioms")]
for n, a, b in SW: assert s.count(a) == 1, (n, s.count(a)); s = s.replace(a, b)
names = [n for n, _, _ in SW]; assert re.findall(r"^theorem (\w+)", s, re.M) == names, re.findall(r"^theorem (\w+)", s, re.M)
for n in names: s = re.sub(rf"^theorem {n}\b", f"theorem {n}_WRONG", s, flags=re.M)
s = s.replace("# CLF1:", "# CLF1, WRONG TWIN (every statement below is false):").replace("namespace CLF1", "namespace CLF1M").replace("end CLF1", "end CLF1M"); open(HERE + "/CLF1_MUTATE.lean", "w").write(s); print(len(names), "false statements written")
