#!/usr/bin/env python3
"""POST-HOC (written after drv1_a7_mutate.out showed M2 MISMATCH; not a pre-registered twin).
M2b = M2 plus the one proof-term edit M2 missed: varPsi's continuity proof for its constant part (`.sub` -> `.add`).
Question: with that artifact removed, does varPsi (the psi-variation, which does not see the source) survive?

DRV1 addendum A7 MUTATE twins (FROZEN_CRITERIA_A7.md section 5; predictions written here before the first run).

Same harness as drv1_a6_mutate.py: DRV1/BiPotential.lean copied with namespace DRV1.BP -> DRV1M.BP, exact string
replacements; a theorem FAILS on an error inside it or a sorryAx dependence.

  C-BiPotential  control                                              -> none
  M1  cross term without its factor 2 (grad Phi . grad psi)           -> varPhi, varPsi, statPhi_iff, statPsi_iff,
                                                                         bipotential_EL, qumond_EL
  M2  source sign + rho Phi (in biL and in varPsi's constant part;    -> varPhi, statPhi_iff, bipotential_EL,
      the psi-variation does not see the source, so it must survive)     qumond_EL

    python3 drv1_a7_mutate.py   (from this folder; writes drv1_a7_mutate.out)
"""
import os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.abspath(os.path.join(HERE, "..", "..", "fable_independent_2026", "lean_2026"))

TWINS = [
    ("M2b", "BiPotential",
     [("  -(1 / (8 * Real.pi * G)) * (2 * ∑ i, pdi Φ i x * pdi ψ i x - a0 ^ 2 * Q (gsq ψ x / a0 ^ 2)) - ρ x * Φ x",
       "  -(1 / (8 * Real.pi * G)) * (2 * ∑ i, pdi Φ i x * pdi ψ i x - a0 ^ 2 * Q (gsq ψ x / a0 ^ 2)) + ρ x * Φ x"),
      ("    -(1 / (4 * Real.pi * G)) * ∑ i, pdi Φ i x * pdi ψ i x - ρ x * Φ x with hA",
       "    -(1 / (4 * Real.pi * G)) * ∑ i, pdi Φ i x * pdi ψ i x + ρ x * Φ x with hA"),
      (".continuousOn.sub\n      (hρ.mul hΦ.continuous.continuousOn))",
       ".continuousOn.add\n      (hρ.mul hΦ.continuous.continuousOn))")],
     {"varPhi", "statPhi_iff", "bipotential_EL", "qumond_EL"}),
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
    if mod == "BiPotential":
        src = src.replace("namespace DRV1.BP\n", "namespace DRV1M.BP\n", 1)
        src = re.sub(r"\nend DRV1\.BP\s*$", "\nend DRV1M.BP\n", src)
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
    fname = f"DRV1_A7_MUTATE_POSTHOC_{tag.replace('-', '_')}.lean"
    path = os.path.join(LEAN, fname)
    open(path, "w").write(src)
    lines = src.splitlines()
    _, owner = scan(lines)
    r = subprocess.run(["lake", "env", "lean", fname], cwd=LEAN, capture_output=True, text=True,
                       env={**os.environ, "LEAN_NUM_THREADS": "2"})
    text = r.stdout + r.stderr
    open(os.path.join(HERE, f"drv1_a7_mutate_posthoc_{tag}_lean.out"), "w").write(text)
    direct = {owner[int(m.group(1)) - 1]
              for m in re.finditer(r"%s:(\d+):\d+: error" % re.escape(fname), text)}
    pre = "DRV1M.G8b." if mod == "G8bChain" else ("DRV1M.BP." if mod == "BiPotential" else "DRV1M.")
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

P(f"A7 POST-HOC MUTATE VERDICT: {'every twin fails exactly its predicted theorems' if ok_all else 'MISMATCH (see above)'}")
open(os.path.join(HERE, "drv1_a7_mutate_posthoc.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
