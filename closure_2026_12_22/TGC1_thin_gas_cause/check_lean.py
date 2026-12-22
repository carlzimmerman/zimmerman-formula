#!/usr/bin/env python3
"""every theorem of TGC1.lean compiles on standard axioms, and every twin has an error inside its own statement or proof -> check_lean.out"""
import re, os, sys
H = os.path.dirname(os.path.abspath(__file__)); R = lambda n: open(os.path.join(H, n)).read(); L = R("TGC1_MUTATE.lean").split("\n"); c = R("compile.txt"); m = R("compile_MUTATE.txt"); names = re.findall(r"^theorem (\w+)", R("TGC1.lean"), re.M)
th = [(i + 1, l.split()[1]) for i, l in enumerate(L) if l.startswith("theorem")]; er = [int(q) for q in re.findall(r"MUTATE\.lean:(\d+):\d+: error", m)]; ends = [t[0] for t in th[1:]] + [10 ** 9]; fails = [any(i <= e < j for e in er) for (i, _), j in zip(th, ends)]
good = "error" not in c and "sorry" not in c and c.strip().endswith("exit 0") and all(f"'TGC1.{n}' depends on axioms: [propext, Classical.choice, Quot.sound]" in c for n in names); same = [n for _, n in th] == names; ok = good and same and all(fails) and m.strip().endswith("exit 1")
s = f"certificate: {len(names)} theorems, standard axioms only: {good}\n" + "".join(f"   {n:20s} twin {'fails' if q else 'COMPILES'}\n" for (_, n), q in zip(th, fails)) + f"exit {0 if ok else 1}\n"; print(s, end=""); open(os.path.join(H, "check_lean.out"), "w").write(s); sys.exit(0 if ok else 1)
