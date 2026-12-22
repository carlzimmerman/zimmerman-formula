"""Reads compile.txt, compile_TWINS_FALSE.txt and compile_MUTATE.txt. Certificate and refutations clean with standard axioms; every wrong twin fails inside
its own lines; nothing else fails, so each refutation (last section of OVL1_MUTATE.lean) refutes exactly its twin."""
import re, sys
bad = []; STD = "propext, Classical.choice, Quot.sound"
def clean(log, lean, tag):
    c = open(log).read(); ax = re.findall(r"'OVL1\.(\w+)' depends on axioms: \[(.*?)\]", c, re.S); src = open(lean).read(); names = re.findall(r"#print axioms OVL1\.(\w+)", src)
    if "error" in c or "sorry" in c or not c.strip().endswith("exit 0"): bad.append(tag)
    if [n for n, _ in ax] != names or any(" ".join(a.split()) != STD for _, a in ax): bad.append(tag + ": axioms")
    for w in ("sorry", "axiom", "native_decide", "admit", "unsafe"):
        if re.search(r"\b" + w + r"\b", re.sub(r"#print axioms.*", "", src)): bad.append(tag + ": word " + w)
    print(f"{tag}: {len(ax)} theorems, standard axioms only: {not bad}"); return names
main = clean("compile.txt", "OVL1.lean", "certificate"); neg = clean("compile_TWINS_FALSE.txt", "OVL1_TWINS_FALSE.lean", "refutations")
if neg != [m + "_false" for m in main]: bad.append("refutation list")
L = open("OVL1_MUTATE.lean").read().split("\n"); st = [(i+1, re.match(r"theorem (\w+)_WRONG", l).group(1)) for i, l in enumerate(L) if re.match(r"theorem \w+_WRONG", l)]
last = next(i+1 for i, l in enumerate(L) if "Each refutation refutes exactly its twin" in l); end = [s for s, _ in st[1:]] + [last]
if [n for _, n in st] != main: bad.append("twin list")
if re.findall(r"^example : ¬ type_of% @(\w+)_WRONG(?:\.\{[0,]+\})? := (\w+)_false$", "\n".join(L), re.M) != [(m, m) for m in main]: bad.append("match list")
err = [(int(m.group(1)), m.group(2)) for m in re.finditer(r"OVL1_MUTATE\.lean:(\d+):\d+: error(?:\([\w.]+\))?: (.*)", open("compile_MUTATE.txt").read())]; n = 0
for (s, nm), e in zip(st, end):
    mine = [t for l, t in err if s <= l < e]
    if mine: n += 1
    else: bad.append(nm + " compiles")
    print(f"  {nm:22s} {'fails' if mine else 'COMPILES'}   {mine[0][:110] if mine else ''}")
if any(l < st[0][0] or l >= last for l, _ in err): bad.append("something other than a twin fails")
print(f"twins: {n} of {len(st)} fail; refutations matched to their twins by Lean: {'no error after the twins' if not any(l >= last for l, _ in err) else 'ERROR'}")
print("exit", 1 if bad else 0, bad); sys.exit(1 if bad else 0)
