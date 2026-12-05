#!/usr/bin/env python3
"""H2N5 audit (criteria FROZEN_CRITERIA.md, bc824056cc).

1. Every copied H2N4 / H2N2 declaration in H2N5.lean equals, byte for byte, its block in the pinned file (5c27df068b).
2. H2N5.lean has no `sorry`, `admit` or `axiom` declaration.
3. Compiles H2N5.lean (output H2N5_compile.txt, first line the file's sha256) and the mutants M1-M3, generated here by
   one exact string replacement each (H2N5_MUTATE_M<k>.lean, outputs H2N5_MUTATE_M<k>_compile.txt). A mutant passes the
   audit if lean exits non-zero with an error inside the mutated theorem. One Lean process at a time.
Writes h2n5_audit.json. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, re, sys, json, hashlib, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from h2n5_sources import pinned, block, H2N4_PATH, H2N2_PATH, H2N4_DECLS, H2N2_DECLS, HERE, ROOT, PIN

LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
REL = "../../closure_2026_12_04/H2N5_g8b_chain_certificate/"

MUTANTS = {
    "M1": ("C1_chain",
           "(hAiF : (K⁻¹ • F - Ai).PosSemidef)\n    (S : Matrix c c ℝ) (g : c → ℝ) (c0 : ℝ) (hc0 : 0 < c0) (hg : ∀ i, c0 ≤ g i) :\n    (Vop K D F Ai S g - diagonal g)",
           "(hAiF : (Ai - K⁻¹ • F).PosSemidef)\n    (S : Matrix c c ℝ) (g : c → ℝ) (c0 : ℝ) (hc0 : 0 < c0) (hg : ∀ i, c0 ≤ g i) :\n    (Vop K D F Ai S g - diagonal g)",
           "H >= K reversed to H <= K (Ai - K^-1 F PSD)"),
    "M2": ("C1_chain",
           "(c0 : ℝ) (hc0 : 0 < c0) (hg : ∀ i, c0 ≤ g i) :\n    (Vop K D F Ai S g - diagonal g)",
           "(c0 : ℝ) (hc0 : 0 < c0) :\n    (Vop K D F Ai S g - diagonal g)",
           "g_i >= c0 dropped"),
    "M3": ("Cont_inverse_step",
           "(hTK : (T : W →L[ℂ] W) ≤ (K⁻¹ : ℂ) • (1 : W →L[ℂ] W)) :\n    (K : ℂ) • (J ∘L adjoint J) ≤",
           "(hTK : (K⁻¹ : ℂ) • (1 : W →L[ℂ] W) ≤ (T : W →L[ℂ] W)) :\n    (K : ℂ) • (J ∘L adjoint J) ≤",
           "continuum T <= K^-1 reversed to T >= K^-1"),
}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def theorem_range(text, name):
    lines = text.split("\n")
    i = [k for k, l in enumerate(lines) if re.match(r"^theorem " + re.escape(name) + r"\b", l)][0]
    e = i
    while e + 1 < len(lines) and lines[e + 1].strip() != "":
        e += 1
    return i + 1, e + 1  # 1-based inclusive


def compile_lean(fname):
    mp = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().split("\n")[-1]
    free = int(re.search(r"(\d+)%", mp).group(1))
    if free < 20:
        raise SystemExit(f"memory free {free} % < 20 %: not compiling")
    r = subprocess.run(["caffeinate", "-i", "nice", "-n", "17", "lake", "env", "lean", REL + fname], cwd=LEAN_DIR,
                       capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr, mp


def main():
    res = dict(pin=PIN, blocks={}, forbidden={}, compile={}, mutants={})
    main_path = os.path.join(HERE, "H2N5.lean")
    text = open(main_path, encoding="utf-8").read()
    t4 = pinned(H2N4_PATH).decode()
    t2 = pinned(H2N2_PATH).decode()
    ok_blocks = True
    for src, t, names in (("H2N4", t4, H2N4_DECLS), ("H2N2", t2, H2N2_DECLS)):
        for n in names:
            b = block(t, n)
            mine = block(text, n)
            eq = (b == mine) and (b in text)
            res["blocks"][f"{src}.{n}"] = dict(equal=eq, sha256_pinned=sha(b.encode()), sha256_copy=sha(mine.encode()),
                                               lines=b.count("\n") + 1)
            ok_blocks &= eq
    res["blocks_all_equal"] = ok_blocks
    code = re.sub(r"/-.*?-/", "", text, flags=re.S)          # block and doc comments removed
    code = re.sub(r"--[^\n]*", "", code)                      # line comments removed
    for word in ("sorry", "admit"):
        res["forbidden"][word] = len(re.findall(r"\b" + word + r"\b", code))
    res["forbidden"]["axiom_decl"] = len(re.findall(r"^\s*axiom\b", code, flags=re.M))
    res["forbidden_ok"] = all(v == 0 for v in res["forbidden"].values())
    print("blocks equal:", ok_blocks, "forbidden:", res["forbidden"], flush=True)

    rc, out, mp = compile_lean("H2N5.lean")
    fsha = sha(open(main_path, "rb").read())
    open(os.path.join(HERE, "H2N5_compile.txt"), "w").write(f"sha256 H2N5.lean {fsha}\nexit {rc}\n{out}")
    axioms_ok = all("[propext, Classical.choice, Quot.sound]" in l for l in out.split("\n") if "depends on axioms" in l)
    n_ax = sum(1 for l in out.split("\n") if "depends on axioms" in l)
    res["compile"] = dict(sha256=fsha, exit=rc, errors=out.count(": error"), axioms_lines=n_ax, axioms_ok=axioms_ok,
                          sorry_warnings=out.count("declaration uses 'sorry'"), memory=mp)
    axioms_ok = axioms_ok and n_ax == 7 and res["compile"]["sorry_warnings"] == 0
    print("main exit", rc, "errors", out.count(": error"), "axiom lines", n_ax, axioms_ok, flush=True)

    all_mut = True
    for k, (thm, old, new, what) in MUTANTS.items():
        assert text.count(old) == 1, (k, text.count(old))
        mt = text.replace(old, new)
        mf = f"H2N5_MUTATE_{k}.lean"
        open(os.path.join(HERE, mf), "w", encoding="utf-8").write(mt)
        lo, hi = theorem_range(mt, thm)
        rc, out, mp = compile_lean(mf)
        msha = sha(mt.encode())
        open(os.path.join(HERE, f"H2N5_MUTATE_{k}_compile.txt"), "w").write(f"sha256 {mf} {msha}\nexit {rc}\n{out}")
        err_lines = [int(m.group(1)) for m in re.finditer(r"\.lean:(\d+):\d+: error", out)]
        inside = [l for l in err_lines if lo <= l <= hi]
        bites = rc != 0 and len(inside) > 0
        first = next((l for l in out.split("\n") if ": error" in l), "")
        res["mutants"][k] = dict(theorem=thm, change=what, exit=rc, error_lines=err_lines, theorem_lines=[lo, hi],
                                 errors_inside=len(inside), bites=bites, first_error=first[:300], sha256=msha)
        all_mut &= bites
        print(k, what, "exit", rc, "errors at", err_lines, "theorem lines", (lo, hi), "BITES" if bites else "DOES NOT BITE",
              flush=True)
    res["mutants_all_bite"] = all_mut
    res["word"] = ("PASS" if (ok_blocks and res["forbidden_ok"] and res["compile"]["exit"] == 0
                              and res["compile"]["errors"] == 0 and axioms_ok and all_mut) else "FAIL")
    print("AUDIT", res["word"])
    json.dump(res, open(os.path.join(HERE, "h2n5_audit.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
