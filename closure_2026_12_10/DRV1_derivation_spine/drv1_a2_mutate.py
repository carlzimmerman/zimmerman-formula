#!/usr/bin/env python3
"""DRV1 addendum A2 MUTATE twins (FROZEN_CRITERIA_A2.md; one MUTATE per new module; predictions written here
before the first run).

Each twin is one A2 module copied with its namespace renamed (DRV1 -> DRV1M, DRV1.G8b -> DRV1M.G8b, with
`open DRV1`) and ONE exact string replacement (two lines for one twin, same mutation). A theorem FAILS if Lean
reports an error inside it, or if its `#print axioms` lists sorryAx. Every twin must fail EXACTLY its predicted set.

  C-*     controls: namespace renamed only                                        -> none
  S12d-R  R3's |grad zeta|^2 coefficient 2 -> 3 in the Ricci trace               -> ricci_trace, R3_conformal
  S12d-L  L1's cross term 4 n' zeta' -> 3 n' zeta'                                -> ibp_radial, EL_n_formula, EL_z_formula
  S14b    KM1 matrix entry M11 = -2 eps k^2 -> +2 eps k^2                          -> km1_rows, reduced_scalar
  S14b-e  (added after the first run, predicted here before its own run; A2-D1) the criteria's twin: health
          hypothesis eps > 0 -> eps < 0                                           -> scalar_healthy
  S16     the joint dropped: outer branch loses its M_ph(R_3) offset              -> join, continuous_at_R3,
                                                                                     monotone_slow, total_slow
  S13d    clock velocity parameter v = 0 -> 1/10                                  -> cold_moments_frozen,
                                                                                     cold_moments_stay_zero, cold_reduction
  G8bChain: control only (H2N5 carries its own MUTATE twins).

    python3 drv1_a2_mutate.py   (from this folder; writes drv1_a2_mutate.out)
"""
import os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.abspath(os.path.join(HERE, "..", "..", "fable_independent_2026", "lean_2026"))

TWINS = [
    ("C-PNDerive", "PNDerive", [], set()),
    ("C-Scalar", "Scalar", [], set()),
    ("C-G8bChain", "G8bChain", [], set()),
    ("C-Rules", "Rules", [], set()),
    ("C-Hierarchy", "Hierarchy", [], set()),
    ("S12d-R", "PNDerive",
     [("      = -(4 * (H 0 0 + H 1 1 + H 2 2) + 2 * (z 0 ^ 2",
       "      = -(4 * (H 0 0 + H 1 1 + H 2 2) + 3 * (z 0 ^ 2")],
     {"ricci_trace", "R3_conformal"}),
    ("S12d-L", "PNDerive",
     [("r ^ 2 * Real.exp (n + zeta) * (4 * N1 * Z1 + 2 * Z1 ^ 2 + alpha * N1 ^ 2)",
       "r ^ 2 * Real.exp (n + zeta) * (3 * N1 * Z1 + 2 * Z1 ^ 2 + alpha * N1 ^ 2)")],
     {"ibp_radial", "EL_n_formula", "EL_z_formula"}),
    ("S14b", "Scalar", [("  | 1, 1 => -2 * eps * k ^ 2", "  | 1, 1 => 2 * eps * k ^ 2")],
     {"km1_rows", "reduced_scalar"}),
    ("S14b-e", "Scalar", [("(he : 0 < eps) (ha : 0 < alpha)", "(he : eps < 0) (ha : 0 < alpha)")],
     {"scalar_healthy"}),
    ("S16", "Rules",
     [("  Mph J.R3 + (XMb - Mph J.R3) * (J.S r - J.S J.R3) / (1 - J.S J.R3)\n",
       "  (XMb - Mph J.R3) * (J.S r - J.S J.R3) / (1 - J.S J.R3)\n")],
     {"P16Joint.join", "P16Joint.continuous_at_R3", "P16Joint.monotone_slow", "P16Joint.total_slow"}),
    ("S13d", "Hierarchy", [("noncomputable def vClock : ℝ := 0", "noncomputable def vClock : ℝ := 1 / 10")],
     {"cold_moments_frozen", "cold_moments_stay_zero", "cold_reduction"}),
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
    fname = f"DRV1_A2_MUTATE_{tag.replace('-', '_')}.lean"
    path = os.path.join(LEAN, fname)
    open(path, "w").write(src)
    lines = src.splitlines()
    _, owner = scan(lines)
    r = subprocess.run(["lake", "env", "lean", fname], cwd=LEAN, capture_output=True, text=True,
                       env={**os.environ, "LEAN_NUM_THREADS": "2"})
    text = r.stdout + r.stderr
    open(os.path.join(HERE, f"drv1_a2_mutate_{tag}_lean.out"), "w").write(text)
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

P(f"A2 MUTATE VERDICT: {'every twin fails exactly its predicted theorems' if ok_all else 'MISMATCH (see above)'}")
open(os.path.join(HERE, "drv1_a2_mutate.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
