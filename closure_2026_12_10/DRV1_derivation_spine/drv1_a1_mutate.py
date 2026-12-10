#!/usr/bin/env python3
"""DRV1 addendum A1 MUTATE twins (FROZEN_CRITERIA_A1.md, section 2, one MUTATE per step).

Each twin is one A1 module (DRV1/Health.lean, PPN.lean, Disc.lean, Perturb.lean) copied with its namespace renamed
(DRV1 -> DRV1M, with `open DRV1` so the lower modules are reused unchanged) and ONE exact string replacement. Proofs
are copied verbatim. A theorem FAILS in a twin if Lean reports an error inside it, or if it compiles only by leaning
on a failed theorem (its `#print axioms` then lists sorryAx). Every twin must fail EXACTLY its predicted set.

  C-*   controls: namespace renamed only                             -> none
  S14b  K(Q) sign flipped: K = -mu^2 (Q-1)^2, so K'' = -2 mu^2        -> the theorems that use the sign of K''
  S12d  exterior gamma = 2 in place of 1 (gammaExt)                  -> the beta = 1 theorems
  S10c  slab's symmetric boundary condition dropped                   -> the slab theorem
  S13d  clock sound speed c_s^2 = 1/3 in place of 0 (csClock)        -> the CDM-reduction theorem

    python3 drv1_a1_mutate.py   (from this folder; writes drv1_a1_mutate.out)
"""
import os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.abspath(os.path.join(HERE, "..", "..", "fable_independent_2026", "lean_2026"))

TWINS = [
    # tag, module, mutations, predicted failures
    ("C-Health", "Health", [], set()),
    ("C-PPN", "PPN", [], set()),
    ("C-Disc", "Disc", [], set()),
    ("C-Perturb", "Perturb", [], set()),
    ("S14b", "Health",
     [("def KQ (mu Q : ℝ) : ℝ := mu ^ 2 * (Q - 1) ^ 2", "def KQ (mu Q : ℝ) : ℝ := -(mu ^ 2 * (Q - 1) ^ 2)"),
      ("def KQ2 (mu : ℝ) : ℝ := 2 * mu ^ 2", "def KQ2 (mu : ℝ) : ℝ := -(2 * mu ^ 2)")],
     {"KQ2_nonneg", "kin_entries", "sigma_eliminated"}),
    ("S12d", "PPN", [("def gammaExt : ℝ := 1", "def gammaExt : ℝ := 2")], {"beta_one", "beta_value"}),
    ("S10c", "Disc", [(" (hbc : g 0 = 0 ∧ gN 0 = 0)", "")], {"slab_exact"}),
    ("S13d", "Perturb", [("def csClock : ℝ := 0", "def csClock : ℝ := 1 / 3")], {"cdm_reduction"}),
]

out = []
def P(s=""):
    print(s, flush=True); out.append(s)


def theorems(lines):
    res = []
    for ln in lines:
        m = re.match(r"^\s*theorem\s+([^\s({:]+)", ln)
        if m:
            res.append(m.group(1))
    return res


def decl_at(lines, lineno):
    name = None
    for ln in lines[:lineno]:
        m = re.match(r"^\s*(?:noncomputable )?(?:theorem|def|structure|inductive)\s+([^\s({:]+)", ln)
        if m:
            name = m.group(1)
    return name


ok_all = True
for tag, mod, muts, pred in TWINS:
    src = open(os.path.join(LEAN, "DRV1", mod + ".lean")).read()
    src = src.replace("namespace DRV1\n", "open DRV1\n\nnamespace DRV1M\n", 1)
    src = re.sub(r"\nend DRV1\s*$", "\nend DRV1M\n", src)
    for old, new in muts:
        assert src.count(old) == 1, (tag, old)
        src = src.replace(old, new)
    thms = theorems(src.splitlines())
    src += "\n" + "".join(f"#print axioms DRV1M.{t}\n" for t in thms)
    fname = f"DRV1_A1_MUTATE_{tag.replace('-', '_')}.lean"
    path = os.path.join(LEAN, fname)
    open(path, "w").write(src)
    lines = src.splitlines()
    r = subprocess.run(["lake", "env", "lean", fname], cwd=LEAN, capture_output=True, text=True,
                       env={**os.environ, "LEAN_NUM_THREADS": "2"})
    text = r.stdout + r.stderr
    open(os.path.join(HERE, f"drv1_a1_mutate_{tag}_lean.out"), "w").write(text)
    direct = {decl_at(lines, int(m.group(1)))
              for m in re.finditer(r"%s:(\d+):\d+: error" % re.escape(fname), text)}
    sorry = set(re.findall(r"'DRV1M\.([^']+)' depends on axioms: \[[^\]]*sorryAx", text))
    failed = direct | sorry
    ok = failed == pred
    ok_all &= ok
    P(f"[{tag}] module DRV1/{mod}.lean; mutation: {muts or 'none (control)'}")
    P(f"[{tag}] lean exit {r.returncode}; theorems {len(thms)}; failed {len(failed)}; still checked {len(thms) - len(failed & set(thms))}")
    P(f"[{tag}] error inside : {sorted(direct)}")
    P(f"[{tag}] via sorryAx  : {sorted(sorry - direct)}")
    P(f"[{tag}] predicted    : {sorted(pred)}")
    P(f"[{tag}] {'MATCH' if ok else 'MISMATCH'}")
    P()
    os.remove(path)

P(f"A1 MUTATE VERDICT: {'every twin fails exactly its predicted theorems' if ok_all else 'MISMATCH (see above)'}")
open(os.path.join(HERE, "drv1_a1_mutate.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
