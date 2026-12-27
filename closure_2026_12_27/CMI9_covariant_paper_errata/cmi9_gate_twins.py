#!/usr/bin/env python3
"""CMI9 false twins of the errata-only gates. Nothing on disk is changed: the kit's two readers (file on disk, file at
HEAD) are wrapped so that one file reads as altered and committed, and --prepare is run. Each twin must be refused, the
unaltered kit must pass. No network; the deposit path is never run. Exit 0 when all are as they should be."""
import contextlib, importlib.util, io, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
def run(target=None, edit=None):
    spec = importlib.util.spec_from_file_location("cmi9pub", os.path.join(HERE, "CMI9_publish.py")); K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
    rd0, head0 = K.rd, K.head
    if target:
        t = getattr(K, target) if hasattr(K, target) else f"{K.REL}/{target}"; assert edit(rd0(t)) != rd0(t)
        K.rd = lambda rel: edit(rd0(rel)) if rel == t else rd0(rel)
        K.head = lambda rel: edit(head0(rel)) if rel == t else head0(rel)
    try:
        with contextlib.redirect_stdout(io.StringIO()): K.gates(["--prepare"], run_scripts=False)
        return "PASSED", "all gates"
    except SystemExit as e: return "REFUSED", str(e.code)
R = lambda a, b: lambda s: s.replace(a, b, 1)
twins = [("a sentence added outside the block", "MD", R(b"\n## 1. ", b"\nAn added sentence.\n\n## 1. ")),
         ("the matter notice softened", "MD", R(b"are withdrawn for matter", b"are qualified for matter")),
         ("a sentence of the version 8 notices changed", "MD", R(b"that it is no\n   longer a viable field theory", b"that it is a\n   viable field theory")),
         ("a second paragraph in the description", "META", R(b"<p><strong>v8 (2026-12-20)", b"<p>Added.</p><p><strong>v8 (2026-12-20)")),
         ("the version string not raised", "META", R(b'"2026-12-27-v9"', b'"2026-12-20-v8"')),
         ("an old sentence of the notes changed", "META", R(b"EXCLUDED AT 21 SIGMA", b"DISFAVOURED")),
         ("a PDF the build did not check", "PDF", lambda s: s + b"\n"),
         ("a failed build check", "cmi9_build.out", R(b"PASS  TeX", b"FAIL  TeX")),
         ("a home path in the script", "cmi9_checks.py", lambda s: s + b"# /" + b"Users/x\n")]
w, line = run(); ok = w == "PASSED"; print("unaltered:", w, line)
for name, target, edit in twins:
    w, line = run(target, edit); ok &= w == "REFUSED"; print(f"{name}: {w}: {line}")
print(f"CMI9 twins: {len(twins)} of {len(twins)} refused, unaltered passes" if ok else "FAIL"); sys.exit(0 if ok else 1)
