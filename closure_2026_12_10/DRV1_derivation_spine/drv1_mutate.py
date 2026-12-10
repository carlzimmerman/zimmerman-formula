#!/usr/bin/env python3
"""DRV1 MUTATE twins (FROZEN_CRITERIA.md section 5).

Each twin is DRV1/Spine.lean copied with ONE postulate changed and its namespace renamed (DRV1 -> DRV1M, with
`open DRV1` so the lower modules' theorems are reused unchanged). Proofs are copied verbatim. A twin must fail
EXACTLY the predicted theorems; every other theorem must still check.

  K0  control: namespace renamed only            -> predicted failures: none
  K   P-kappa: kappa = 1/2 -> 1/3                 -> predicted: the theorems that use kappa's VALUE
  X   P-share: X = 541/100 -> 6                    -> predicted: the theorems that use X's VALUE

The predicted sets below were written before the first run of this script. The consistency witness `consistent`
instantiates the postulate with the literal value 1/2 (or 541/100), so it is predicted to fail in K and X.

    python3 drv1_mutate.py   (from this folder; writes drv1_mutate.out)
"""
import os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.abspath(os.path.join(HERE, "..", "..", "fable_independent_2026", "lean_2026"))
SPINE = os.path.join(LEAN, "DRV1", "Spine.lean")

PREDICTED = {
    "K0": set(),
    "K": {"FormB.a0_alt_value", "FormB.a0_canonical_value", "FormB.a0_lambda_value", "FormB.consistent"},
    "X": {"FormB.hot_baryon_fraction", "FormB.consistent"},
}
MUTATIONS = {
    "K0": [],
    "K": [("κ_fitted : κ = 1 / 2", "κ_fitted : κ = 1 / 3")],
    "X": [("X_fitted : X = 541 / 100", "X_fitted : X = 6")],
}

out = []
def P(s=""):
    print(s, flush=True); out.append(s)


def make_twin(tag):
    src = open(SPINE).read()
    src = src.replace("import DRV1.Cosmo", "import DRV1.Cosmo\n\nopen DRV1", 1)
    src = src.replace("namespace DRV1\n", "namespace DRV1M\n", 1)
    src = re.sub(r"\nend DRV1\s*$", "\nend DRV1M\n", src)
    for old, new in MUTATIONS[tag]:
        assert src.count(old) == 1, (tag, old)
        src = src.replace(old, new)
    path = os.path.join(LEAN, f"DRV1_MUTATE_{tag}.lean")
    open(path, "w").write(src)
    return path, src.splitlines()


def decl_at(lines, lineno):
    """the declaration (namespace-qualified, without the DRV1M root) that contains line `lineno` (1-based)"""
    ns, name = [], None
    for i, ln in enumerate(lines[:lineno], start=1):
        m = re.match(r"^namespace (\S+)", ln)
        if m:
            ns.append(m.group(1)); continue
        m = re.match(r"^end (\S+)", ln)
        if m and ns and ns[-1] == m.group(1):
            ns.pop(); continue
        m = re.match(r"^\s*(?:noncomputable )?(?:theorem|def|structure|inductive)\s+([^\s({:]+)", ln)
        if m:
            name = ".".join([n for n in ns if n != "DRV1M"] + [m.group(1)])
    return name


def theorems(lines):
    res, ns = set(), []
    for ln in lines:
        m = re.match(r"^namespace (\S+)", ln)
        if m:
            ns.append(m.group(1)); continue
        m = re.match(r"^end (\S+)", ln)
        if m and ns and ns[-1] == m.group(1):
            ns.pop(); continue
        m = re.match(r"^\s*theorem\s+([^\s({:]+)", ln)
        if m:
            res.add(".".join([n for n in ns if n != "DRV1M"] + [m.group(1)]))
    return res


ok_all = True
for tag in ("K0", "K", "X"):
    path, lines = make_twin(tag)
    r = subprocess.run(["lake", "env", "lean", os.path.basename(path)], cwd=LEAN, capture_output=True, text=True,
                       env={**os.environ, "LEAN_NUM_THREADS": "2"})
    text = r.stdout + r.stderr
    open(os.path.join(HERE, f"drv1_mutate_{tag}_lean.out"), "w").write(text)
    failed = set()
    for m in re.finditer(r"DRV1_MUTATE_%s\.lean:(\d+):\d+: error" % tag, text):
        failed.add(decl_at(lines, int(m.group(1))))
    allthm = theorems(lines)
    ok = failed == PREDICTED[tag]
    ok_all &= ok
    P(f"[{tag}] mutation: {MUTATIONS[tag] or 'none (control)'}")
    P(f"[{tag}] lean exit {r.returncode}; theorems in twin {len(allthm)}; failed {len(failed)}; still checked {len(allthm - failed)}")
    P(f"[{tag}] failed    : {sorted(failed)}")
    P(f"[{tag}] predicted : {sorted(PREDICTED[tag])}")
    P(f"[{tag}] {'MATCH' if ok else 'MISMATCH'}")
    P()
    os.remove(path)

P(f"MUTATE VERDICT: {'every twin fails exactly its predicted theorems' if ok_all else 'MISMATCH (see above)'}")
open(os.path.join(HERE, "drv1_mutate.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
