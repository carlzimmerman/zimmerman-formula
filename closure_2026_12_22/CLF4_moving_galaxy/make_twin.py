"""Writes CLF4_MUTATE.lean: every theorem of CLF4.lean with one thing in its statement made false and the proof left alone. All must fail to compile. python3 -B make_twin.py ; python3 -B make_twin.py check"""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/CLF4.lean").read()
SW = [("fall", "a = g - p * (Mt / (Mb + Mt)) := by", "a = g - p * (Mb / (Mb + Mt)) := by"), ("fall_held", "a = g / (1 + Mt / Mb) := by", "a = g / (1 + Mb / Mt) := by"), ("half_at_most", "g - g * (m / (1 + m)) ≤ g / 2 := by", "g - g * (m / (1 + m)) ≤ g / 3 := by"),
      ("pinned", "Mb * g + F = Mb * g := by linarith", "Mb * g + F = Mb * g / 2 := by linarith"), ("two_galaxies", "< 2 * (K * Mb) := by", "< 1 * (K * Mb) := by"), ("grow", "= 1 / (1 + k * T ^ 2) ∨ X = 0 := by", "= 1 / (1 + k * T) ∨ X = 0 := by"),
      ("slow", "Tendsto (fun T : ℝ => 1 / (1 + k * T ^ 2)) atTop (𝓝 0) := by", "Tendsto (fun T : ℝ => 1 / (1 + k * T ^ 2)) atTop (𝓝 1) := by"), ("fast", "(𝓝 0) (𝓝 1) := by", "(𝓝 0) (𝓝 0) := by"), ("outside", "(1 + Q / (r ^ 2 - Q)) = Q / r ^ 2 := by", "(1 + Q / (r ^ 2 - Q)) = Q / (r ^ 2 + Q) := by"),
      ("deep_in", "(2 * (k / r) * r) r := by", "(3 * (k / r) * r) r := by"), ("deep_out", "(2 * (k / r) * (1 / r)) r := by", "(-2 * (k / r) * (1 / r)) r := by"), ("cos_mean", "x ^ 2 = 1 / 3 := by", "x ^ 2 = 1 / 2 := by"), ("match_edge", "A = 3 / 4 ∧", "A = 1 / 2 ∧"), ("light", "sqrt (M / Q ^ 2) = Q := by", "sqrt (M / Q ^ 2) = Q ^ 2 := by")]
if len(sys.argv) > 1:
    c = open(HERE + "/compile_CLF4.txt").read(); ok = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c; ax = re.findall(r"'CLF4\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); good = all(set(x.strip() for x in a.replace("\n", " ").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for _, a in ax)
    m = open(HERE + "/compile_CLF4_MUTATE.txt").read(); L = open(HERE + "/CLF4_MUTATE.lean").read().split("\n"); st = [(i + 1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]; er = [int(x) for x in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]
    out = [f"certificate: exit 0, no error, no sorry: {ok}; {len(ax)} theorems printed, standard axioms only: {good}"]; bad = 0
    for (a, n), b in zip(st, [x for x, _ in st[1:]] + [len(L) + 1]): f = any(a <= e < b for e in er); bad += not f; out.append(f"  {n:16s} {'fails, as it must' if f else 'COMPILES'}")
    out.append(f"twin: {len(st) - bad} of {len(st)} false statements fail"); print("\n".join(out)); open(HERE + "/check_lean.out", "w").write("\n".join(out) + "\n"); sys.exit(not (ok and good and bad == 0))
s = s[:s.index("#print axioms")]
for n, a, b in SW: assert s.count(a) == 1, (n, s.count(a)); s = s.replace(a, b)
names = [n for n, _, _ in SW]; assert re.findall(r"^theorem (\w+)", s, re.M) == names, re.findall(r"^theorem (\w+)", s, re.M)
for n in names: s = re.sub(rf"^theorem {n}\b", f"theorem {n}_WRONG", s, flags=re.M)
s = s.replace("# CLF4:", "# CLF4, WRONG TWIN (every statement below is false):").replace("namespace CLF4", "namespace CLF4M").replace("end CLF4", "end CLF4M"); open(HERE + "/CLF4_MUTATE.lean", "w").write(s); print(len(names), "false statements written")
