"""Writes CLF6_MUTATE.lean: every theorem of CLF6.lean with one thing in its statement made false and the proof left alone. All must fail to compile. python3 -B make_twin.py ; python3 -B make_twin.py check"""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/CLF6.lean").read()
SW = [("never_rests", "(h : Wg < E) (t : ℝ) :", "(h : Wg ≤ E) (t : ℝ) :"), ("excess_kept", "K t + (W t - Wg) = K s + (W s - Wg) := by", "K t - (W t - Wg) = K s - (W s - Wg) := by"), ("bill", "L = K0 + (W0 - Wg) := by", "L = K0 - (W0 - Wg) := by"),
      ("spread_costs", "0 ≤ ∑ i ∈ range m, f i * (n i - g i) := by", "∑ i ∈ range m, f i * (n i - g i) ≤ 0 := by"), ("early", "(8.89e6 : ℝ) < 8 * (1 + 4.26e8) ^ 2 := by", "(8.89e6 : ℝ) < 8 * (1 + 4.26) ^ 2 := by"), ("gentle", "m0 * x ^ p < m0 * y ^ p :=", "m0 * y ^ p < m0 * x ^ p :="), ("forest_past", ": a * y ^ p ≤ b * y ^ q := by", ": b * y ^ q ≤ a * y ^ p := by")]
if len(sys.argv) > 1:
    c = open(HERE + "/compile_CLF6.txt").read(); ok = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c; ax = re.findall(r"'CLF6\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); good = len(ax) == len(SW) and all(set(x.strip() for x in a.replace("\n", " ").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for _, a in ax)
    m = open(HERE + "/compile_CLF6_MUTATE.txt").read(); L = open(HERE + "/CLF6_MUTATE.lean").read().split("\n"); st = [(i + 1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]; er = [int(x) for x in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]
    out = [f"certificate: exit 0, no error, no sorry: {ok}; {len(ax)} theorems printed, standard axioms only: {good}"]; bad = 0
    for (a, n), b in zip(st, [x for x, _ in st[1:]] + [len(L) + 1]): f = any(a <= e < b for e in er); bad += not f; out.append(f"  {n:16s} {'fails, as it must' if f else 'COMPILES'}")
    out.append(f"twin: {len(st) - bad} of {len(st)} false statements fail"); print("\n".join(out)); open(HERE + "/check_lean.out", "w").write("\n".join(out) + "\n"); sys.exit(not (ok and good and bad == 0))
s = s[:s.index("#print axioms")]
for n, a, b in SW: assert s.count(a) == 1, (n, s.count(a)); s = s.replace(a, b)
names = [n for n, _, _ in SW]; assert re.findall(r"^theorem (\w+)", s, re.M) == names, re.findall(r"^theorem (\w+)", s, re.M)
for n in names: s = re.sub(rf"^theorem {n}\b", f"theorem {n}_WRONG", s, flags=re.M)
s = s.replace("# CLF6:", "# CLF6, WRONG TWIN (every statement below is false):").replace("namespace CLF6", "namespace CLF6M").replace("end CLF6", "end CLF6M"); open(HERE + "/CLF6_MUTATE.lean", "w").write(s); print(len(names), "false statements written")
