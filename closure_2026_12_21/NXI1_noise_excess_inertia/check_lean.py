"""Reads compile.txt and compile_MUTATE.txt: certificate clean, every wrong twin fails inside its own lines, nothing else fails."""
import re, sys
bad = []
c = open("compile.txt").read(); ax = re.findall(r"'NXI1\.(\w+)' depends on axioms: \[(.*?)\]", c)
if "error" in c or "sorry" in c or not c.strip().endswith("exit 0"): bad.append("certificate")
if any(a != "propext, Classical.choice, Quot.sound" for _, a in ax): bad.append("axioms")
src = open("NXI1.lean").read(); names = re.findall(r"#print axioms NXI1\.(\w+)", src)
if [n for n, _ in ax] != names: bad.append("axiom list")
for w in ("sorry", "axiom ", "native_decide", "admit", "unsafe"):
    if re.search(r"\b" + re.escape(w.strip()) + r"\b(?! NXI1| depends)", re.sub(r"#print axioms.*", "", src)): bad.append("word " + w)
print(f"certificate: {len(ax)} main theorems, standard axioms only: {not bad}")
L = open("NXI1_MUTATE.lean").read().split("\n"); st = [(i+1, re.search(r"theorem (\w+_WRONG)", l).group(1)) for i, l in enumerate(L) if re.search(r"theorem \w+_WRONG", l)]
end = [s for s, _ in st[1:]] + [len(L)]
err = [(int(m.group(1)), m.group(2)) for m in re.finditer(r"NXI1_MUTATE\.lean:(\d+):\d+: error: (.*)", open("compile_MUTATE.txt").read())]
n = 0
for (s, nm), e in zip(st, end):
    mine = [t for l, t in err if s <= l < e]
    if mine: n += 1
    else: bad.append(nm)
    print(f"  {nm:32s} {'fails' if mine else 'COMPILES'}   {mine[0][:110] if mine else ''}")
if any(l < st[0][0] for l, _ in err): bad.append("true part fails in the twin file")
print(f"twins: {n} of {len(st)} fail"); print("exit", 1 if bad else 0, bad); sys.exit(1 if bad else 0)
