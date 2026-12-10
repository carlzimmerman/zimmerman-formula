#!/usr/bin/env python3
"""DRV1 addendum A5 MUTATE twins (FROZEN_CRITERIA_A5.md section 4; predictions written here before the first run).

Same harness as drv1_a4_mutate.py: DRV1/Solve2.lean copied with namespace DRV1 -> DRV1M (`open DRV1`), ONE exact
string replacement; a theorem FAILS on an error inside it or a sorryAx dependence.

  C-Solve2  control                                                   -> none
  M1        drop the zero-monopole hypothesis in Z2 (nonzero monopole) -> newtonPot_zero_monopole
  M2        Z1 with the linear field -c x in place of V(-c x)          -> null_no_go

    python3 drv1_a5_mutate.py   (from this folder; writes drv1_a5_mutate.out)
"""
import os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.abspath(os.path.join(HERE, "..", "..", "fable_independent_2026", "lean_2026"))

TWINS = [
    ("C-Solve2", "Solve2", [], set()),
    ("M1", "Solve2",
     [("    (hzero : ∫ y, rho y = 0) :", "    :")],
     {"newtonPot_zero_monopole"}),
    ("M2", "Solve2",
     [("    (hgrad : ∀ x : E3, x ≠ 0 → ∀ v : E3, fderiv ℝ Phi x v = -inner ℝ (phantomV a0 (-(c • x))) v) :",
       "    (hgrad : ∀ x : E3, x ≠ 0 → ∀ v : E3, fderiv ℝ Phi x v = -inner ℝ (-(c • x)) v) :")],
     {"null_no_go"}),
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
    if mod == "G8bChain":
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
    fname = f"DRV1_A5_MUTATE_{tag.replace('-', '_')}.lean"
    path = os.path.join(LEAN, fname)
    open(path, "w").write(src)
    lines = src.splitlines()
    _, owner = scan(lines)
    r = subprocess.run(["lake", "env", "lean", fname], cwd=LEAN, capture_output=True, text=True,
                       env={**os.environ, "LEAN_NUM_THREADS": "2"})
    text = r.stdout + r.stderr
    open(os.path.join(HERE, f"drv1_a5_mutate_{tag}_lean.out"), "w").write(text)
    direct = {owner[int(m.group(1)) - 1]
              for m in re.finditer(r"%s:(\d+):\d+: error" % re.escape(fname), text)}
    pre = "DRV1M.G8b." if mod == "G8bChain" else "DRV1M."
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

P(f"A5 MUTATE VERDICT: {'every twin fails exactly its predicted theorems' if ok_all else 'MISMATCH (see above)'}")
open(os.path.join(HERE, "drv1_a5_mutate.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
