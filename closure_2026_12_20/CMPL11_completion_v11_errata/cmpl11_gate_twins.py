#!/usr/bin/env python3
"""CMPL11 false twins of the errata-only gates. Nothing on disk is changed: the kit's two readers (file on disk, file at
HEAD) are wrapped so that one file reads as altered and committed, and --prepare is run. Each twin must be refused.
  T1  one byte appended to a script that version 10 published (not an errata file)
  T2  a sentence added to THE_COMPLETION.md outside the marked v11 block
  T3  a sentence added to the paper's TeX outside the marked v11 block
  T4  a second paragraph slipped into the metadata description
Exit 0 when all four are refused and the unaltered kit passes. No network; the deposit path is never run."""
import contextlib, importlib.util, io, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
def load():
    spec = importlib.util.spec_from_file_location("cmpl11", os.path.join(HERE, "CMPL11_publish.py")); K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K); return K
def run(target=None, edit=None):
    K = load(); rd0, head0 = K.rd, K.head
    if target:
        K.rd = lambda rel: edit(rd0(rel)) if rel == target else rd0(rel)
        K.head = lambda rel: edit(head0(rel)) if rel == target else head0(rel)
    out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out): K.gates(["--prepare"])
        return "PASSED", out.getvalue().strip().splitlines()[-1]
    except SystemExit as e: return "REFUSED", str(e.code)
P = "opus_48_extended_research/papers"
twins = [("T1", "real_research/reviews/mi_dbi_khronon_2026.py", lambda b: b + b"\n"),
         ("T2", f"{P}/THE_COMPLETION.md", lambda b: b.replace(b"## 6. Credit", b"## 6. Credit\nAn added sentence.", 1)),
         ("T3", f"{P}/THE_COMPLETION_PAPER.tex", lambda b: b.replace(b"\\section{Introduction}", b"\\section{Introduction}\nAn added sentence.", 1)),
         ("T4", f"{P}/THE_COMPLETION.zenodo.json", lambda b: b.replace(b"<p><strong>v10 (2026-10-12)", b"<p>An added paragraph.</p><p><strong>v10 (2026-10-12)", 1))]
ok = True
w, line = run(); print(f"unaltered kit: {w}: {line}"); ok &= w == "PASSED"
for name, target, edit in twins:
    w, line = run(target, edit); print(f"{name} {os.path.basename(target)}: {w}: {line}"); ok &= w == "REFUSED"
print("CMPL11 twins:", "4/4 refused, unaltered passes" if ok else "FAIL"); sys.exit(0 if ok else 1)
