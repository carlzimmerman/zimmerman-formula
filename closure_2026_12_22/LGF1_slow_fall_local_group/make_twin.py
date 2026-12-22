"""Writes LGF1_MUTATE.lean: every theorem of LGF1.lean with one thing in its statement made false and the proof left alone. All must fail to compile. python3 -B make_twin.py ; python3 -B make_twin.py check"""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/LGF1.lean").read()
SW = [("action_reaction", "- Q2 * (N * h * Q1)) = 0 := by ring", "- Q2 * (N * Q1)) = 0 := by ring"), ("closing", "(1 - h * (Q1 * Q2 / (M1 * M2))) := by", "(1 + h * (Q1 * Q2 / (M1 * M2))) := by"), ("closing_soft", "= b1 * (1 + m1 / (1 + m2)) + b2 * (1 + m2 / (1 + m1)) := by", "= b1 * (1 + m1) + b2 * (1 + m2) := by"),
      ("twice", "< 2 * (b1 + b2) := by", "< 1 * (b1 + b2) := by"), ("more_halo", "1 + m / (1 + m) < 1 + n / (1 + n) := by", "1 + n / (1 + n) < 1 + m / (1 + m) := by"), ("h_le_one", "(1 + x) * exp (-x) ≤ 1 := by", "(1 + x) * exp (-x) ≤ 1 / 2 := by"),
      ("h_falls", "(1 + y) * exp (-y) ≤ (1 + x) * exp (-x) := by", "(1 + x) * exp (-x) ≤ (1 + y) * exp (-y) := by"), ("edge", "0 < 1 - h * q * s := by", "1 / 2 < 1 - h * q * s := by")]
if len(sys.argv) > 1:
    c = open(HERE + "/compile_LGF1.txt").read(); ok = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c; ax = re.findall(r"'LGF1\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); good = all(set(x.strip() for x in a.replace("\n", " ").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for _, a in ax)
    m = open(HERE + "/compile_LGF1_MUTATE.txt").read(); L = open(HERE + "/LGF1_MUTATE.lean").read().split("\n"); st = [(i + 1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]; er = [int(x) for x in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]
    out = [f"certificate: exit 0, no error, no sorry: {ok}; {len(ax)} theorems printed, standard axioms only: {good}"]; bad = 0
    for (a, n), b in zip(st, [x for x, _ in st[1:]] + [len(L) + 1]): f = any(a <= e < b for e in er); bad += not f; out.append(f"  {n:16s} {'fails, as it must' if f else 'COMPILES'}")
    out.append(f"twin: {len(st) - bad} of {len(st)} false statements fail"); print("\n".join(out)); open(HERE + "/check_lean.out", "w").write("\n".join(out) + "\n"); sys.exit(not (ok and good and bad == 0))
s = s[:s.index("#print axioms")]
for n, a, b in SW: assert s.count(a) == 1, (n, s.count(a)); s = s.replace(a, b)
names = [n for n, _, _ in SW]; assert re.findall(r"^theorem (\w+)", s, re.M) == names, re.findall(r"^theorem (\w+)", s, re.M)
for n in names: s = re.sub(rf"^theorem {n}\b", f"theorem {n}_WRONG", s, flags=re.M)
s = s.replace("# LGF1:", "# LGF1, WRONG TWIN (every statement below is false):").replace("namespace LGF1", "namespace LGF1M").replace("end LGF1", "end LGF1M"); open(HERE + "/LGF1_MUTATE.lean", "w").write(s); print(len(names), "false statements written")
