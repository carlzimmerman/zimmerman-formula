"""Writes CLF3_MUTATE.lean: every theorem of CLF3.lean with one thing in its statement made false and the proof left alone. All must fail to compile. python3 -B make_twin.py ; python3 -B make_twin.py check"""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/CLF3.lean").read()
SW = [("law_slope", "(1 - 1 / (1 + u) ^ 2) u := by", "(1 + 1 / (1 + u) ^ 2) u := by"), ("weak_ratio", "(hu : 0 < u) (h0 : 0 < θ) (h1 : θ < 1) :\n    0 < (u ^ 2 / (1 + u) + θ * (u / (1 + u))) / u ∧", "(hu : 0 < u) (h0 : 0 < θ) (h1 : θ < 3) :\n    0 < (u ^ 2 / (1 + u) + θ * (u / (1 + u))) / u ∧"),
      ("weak_slope", "(hu : 0 ≤ u) (h0 : 0 < θ) (h1 : θ < 1) :\n    0 < 1 - (1 - θ) / (1 + u) ^ 2 ∧", "(hu : 0 ≤ u) (h0 : 0 < θ) (h1 : θ < 3) :\n    0 < 1 - (1 - θ) / (1 + u) ^ 2 ∧"), ("strong_slope", "0 < (1 - θ) * (1 - 1 / (1 + u) ^ 2) ∧ (1 - θ) * (1 - 1 / (1 + u) ^ 2) < 1 := by", "0 < (1 - θ) * (1 - 1 / (1 + u) ^ 2) ∧ (1 - θ) * (1 - 1 / (1 + u) ^ 2) < 1 / 4 := by"),
      ("strong_ratio", "(hs : s ≤ θ * (u / (1 + u))) :", "(hs : s ≤ θ * (2 * u / (1 + u))) :"), ("ghost", "(h1 : 1 < θ) : 1 < 1 - (1 - θ) / (1 + u) ^ 2 := by", "(h1 : 1 < θ) : 1 - (1 - θ) / (1 + u) ^ 2 < 1 := by"),
      ("charge", "(u ^ 2 / (1 + u)) = 1 / u := by", "(u ^ 2 / (1 + u)) = 1 / (1 + u) := by"), ("edge", "R ^ 2 = q * (q + m) / m := by", "R ^ 2 = q * (q - m) / m := by"),
      ("cap_weak", "(health : Hu < u) : s < u / (1 + u) := by", "(health : Hu < u) : s < u ^ 2 / (1 + u) := by"), ("cap_strong", "(health : Monotone Hu)", "(health : Antitone Hu)"),
      ("area_weak", "(fun v => v - log (1 + v)) (u / (1 + u)) u := by", "(fun v => v - log (1 + v)) (1 / (1 + u)) u := by"), ("area_strong", "(c - u ^ 2 / (1 + u)) u := by", "(c + u ^ 2 / (1 + u)) u := by"),
      ("ceiling", "= a - log (1 + a) - a ^ 2 / (2 * (1 + a) ^ 2) := by", "= a - log (1 + a) - a ^ 2 / (1 + a) ^ 2 := by"), ("far_tail", "(fun y => -exp (-y)) (exp (-x)) x := by", "(fun y => -exp (-y)) (-exp (-x)) x := by")]
if len(sys.argv) > 1:
    c = open(HERE + "/compile_CLF3.txt").read(); ok = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c; ax = re.findall(r"'CLF3\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); good = all(set(x.strip() for x in a.replace("\n", " ").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for _, a in ax)
    m = open(HERE + "/compile_CLF3_MUTATE.txt").read(); L = open(HERE + "/CLF3_MUTATE.lean").read().split("\n"); st = [(i + 1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]; er = [int(x) for x in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]
    out = [f"certificate: exit 0, no error, no sorry: {ok}; {len(ax)} theorems printed, standard axioms only: {good}"]; bad = 0
    for (a, n), b in zip(st, [x for x, _ in st[1:]] + [len(L) + 1]): f = any(a <= e < b for e in er); bad += not f; out.append(f"  {n:16s} {'fails, as it must' if f else 'COMPILES'}")
    out.append(f"twin: {len(st) - bad} of {len(st)} false statements fail"); print("\n".join(out)); open(HERE + "/check_lean.out", "w").write("\n".join(out) + "\n"); sys.exit(not (ok and good and bad == 0))
s = s[:s.index("#print axioms")]
for n, a, b in SW: assert s.count(a) == 1, (n, s.count(a)); s = s.replace(a, b)
names = [n for n, _, _ in SW]; assert re.findall(r"^theorem (\w+)", s, re.M) == names, re.findall(r"^theorem (\w+)", s, re.M)
for n in names: s = re.sub(rf"^theorem {n}\b", f"theorem {n}_WRONG", s, flags=re.M)
s = s.replace("# CLF3:", "# CLF3, WRONG TWIN (every statement below is false):").replace("namespace CLF3", "namespace CLF3M").replace("end CLF3", "end CLF3M"); open(HERE + "/CLF3_MUTATE.lean", "w").write(s); print(len(names), "false statements written")
