#!/usr/bin/env python3
"""DRV1 addendum A8 MUTATE twins (FROZEN_CRITERIA_A8.md section 5; predictions written here before the first run).

Same harness as drv1_a7_mutate.py: DRV1/Lattice.lean copied with namespace DRV1.LAT -> DRV1M.LAT, exact string
replacements; a theorem FAILS on an error inside it or a sorryAx dependence.

  C-Lattice  control                                               -> none
  M1  non-convex profile: uniqueness without strict convexity      -> latE_unique, formB_lattice_existsUnique
  M2  uniqueness without strict monotonicity                       -> latE_unique, formB_lattice_existsUnique
  (existence, latE_exists, and the EL theorem must survive both)

    python3 drv1_a8_mutate.py   (from this folder; writes drv1_a8_mutate.out)
"""
import os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.abspath(os.path.join(HERE, "..", "..", "fable_independent_2026", "lean_2026"))

TWINS = [
    ("C-Lattice", "Lattice", [], set()),
    ("M1", "Lattice",
     [("theorem latE_unique {h : ℝ → ℝ} (hc : StrictConvexOn ℝ (Ici 0) h) (hm : StrictMonoOn h (Ici 0))",
       "theorem latE_unique {h : ℝ → ℝ} (hm : StrictMonoOn h (Ici 0))")],
     {"latE_unique", "formB_lattice_existsUnique"}),
    ("M2", "Lattice",
     [("theorem latE_unique {h : ℝ → ℝ} (hc : StrictConvexOn ℝ (Ici 0) h) (hm : StrictMonoOn h (Ici 0))",
       "theorem latE_unique {h : ℝ → ℝ} (hc : StrictConvexOn ℝ (Ici 0) h)")],
     {"latE_unique", "formB_lattice_existsUnique"}),
]

out = []
def P(s=""):
    print(s, flush=True); out.append(s)


def scan(lines):
    """(theorem full names relative to the outer namespace, decl name per line)"""
    ns, thms, owner, cur = [], [], [], None
    for ln in lines:
        m = re.match(r"^namespace\s+(\S+)", ln)
        if m:
            ns.append(m.group(1))
        m = re.match(r"^end\s+(\S+)", ln)
        if m and ns and ns[-1] == m.group(1):
            ns.pop()
        m = re.match(r"^\s*(?:noncomputable )?(theorem|def|structure|inductive|lemma)\s+([^\s({:]+)", ln)
        if m:
            cur = ".".join(ns[1:] + [m.group(2)])
            if m.group(1) in ("theorem", "lemma"):
                thms.append((".".join(ns), cur))
        owner.append(cur)
    return thms, owner


ok_all = True
for tag, mod, muts, pred in TWINS:
    src = open(os.path.join(LEAN, "DRV1", mod + ".lean")).read()
    if mod == "Lattice":
        src = src.replace("namespace DRV1.LAT\n", "namespace DRV1M.LAT\n", 1)
        src = re.sub(r"\nend DRV1\.LAT\s*$", "\nend DRV1M.LAT\n", src)
    elif mod == "G8bChain":
        src = src.replace("namespace DRV1.G8b\n", "open DRV1\n\nnamespace DRV1M.G8b\n", 1)
        src = re.sub(r"\nend DRV1\.G8b\s*$", "\nend DRV1M.G8b\n", src)
    else:
        src = src.replace("namespace DRV1\n", "open DRV1\n\nnamespace DRV1M\n", 1)
        src = re.sub(r"\nend DRV1\s*$", "\nend DRV1M\n", src)
    for old, new in muts:
        assert src.count(old) == 1, (tag, old)
        src = src.replace(old, new)
    thms, _ = scan(src.splitlines())
    src += "\n" + "".join(f"#print axioms {full}.{t.split('.')[-1]}\n" for full, t in thms)
    fname = f"DRV1_A8_MUTATE_{tag.replace('-', '_')}.lean"
    path = os.path.join(LEAN, fname)
    open(path, "w").write(src)
    lines = src.splitlines()
    _, owner = scan(lines)
    r = subprocess.run(["lake", "env", "lean", fname], cwd=LEAN, capture_output=True, text=True,
                       env={**os.environ, "LEAN_NUM_THREADS": "2"})
    text = r.stdout + r.stderr
    open(os.path.join(HERE, f"drv1_a8_mutate_{tag}_lean.out"), "w").write(text)
    direct = {owner[int(m.group(1)) - 1]
              for m in re.finditer(r"%s:(\d+):\d+: error" % re.escape(fname), text)}
    pre = "DRV1M.G8b." if mod == "G8bChain" else ("DRV1M.LAT." if mod == "Lattice" else "DRV1M.")
    sorry = set(re.findall(r"'%s([^']+)' depends on axioms: \[[^\]]*sorryAx" % re.escape(pre), text))
    failed = direct | sorry
    names = {t for _, t in thms}
    ok = failed == pred
    ok_all &= ok
    P(f"[{tag}] module DRV1/{mod}.lean; mutation: {muts or 'none (control)'}")
    P(f"[{tag}] lean exit {r.returncode}; theorems {len(names)}; failed {len(failed)}; still checked {len(names - failed)}")
    P(f"[{tag}] error inside : {sorted(x for x in direct if x)}")
    P(f"[{tag}] via sorryAx  : {sorted(sorry - direct)}")
    P(f"[{tag}] predicted    : {sorted(pred)}")
    P(f"[{tag}] {'MATCH' if ok else 'MISMATCH'}")
    P()
    os.remove(path)

P(f"A8 MUTATE VERDICT: {'every twin fails exactly its predicted theorems' if ok_all else 'MISMATCH (see above)'}")
open(os.path.join(HERE, "drv1_a8_mutate.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
