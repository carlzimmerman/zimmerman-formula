#!/usr/bin/env python3
"""CMI9 false twins of the errata-only gates. Nothing on disk is changed: the kit's two readers (file on disk, file at
HEAD) are wrapped so that one file reads as altered and committed, and --prepare is run. Each twin must be refused BY THE GATE
IT IS MEANT FOR (its words are listed), the unaltered kit must pass, and the
pattern for a leftover draft mark must catch such marks and leave the paper's own "A first draft of" alone. No network; the deposit path is never run. Exit 0 when all are as they should be."""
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
        if any(not K.DRAFT_RE.search(x) for x in ("draft of 2026-12-27", "Draft of version 9", "prepared, not deposited")) or K.DRAFT_RE.search("A first draft of this paper"): return "FAILED", "draft-mark pattern"
        with contextlib.redirect_stdout(io.StringIO()): K.gates(["--prepare"], run_scripts=False)
        return "PASSED", "all gates"
    except SystemExit as e: return "REFUSED", str(e.code)
R = lambda a, b: lambda s: s.replace(a, b, 1)
twins = [("a sentence added outside the block", "MD", R(b"\n## 1. ", b"\nAn added sentence.\n\n## 1. "), "not version 8 plus the marked"),
         ("the matter notice softened", "MD", R(b"are withdrawn for matter", b"are qualified for matter"), "does not carry 'are withdrawn for matter'"),
         ("a sentence of the version 8 notices changed", "MD", R(b"that it is no\n   longer a viable field theory", b"that it is a\n   viable field theory"), "not version 8 plus the marked"),
         ("a second paragraph in the description", "META", R(b"<p><strong>v8 (2026-12-20)", b"<p>Added.</p><p><strong>v8 (2026-12-20)"), "exactly one v9 paragraph"),
         ("the version string not raised", "META", R(b'"2026-12-27-v9"', b'"2026-12-20-v8"'), "version is not raised"),
         ("an old sentence of the notes changed", "META", R(b"EXCLUDED AT 21 SIGMA", b"DISFAVOURED"), "not version 8's file plus"),
         ("a PDF the build did not check", "PDF", lambda s: s + b"\n", "does not certify"),
         ("a failed build check", "cmi9_build.out", R(b"PASS  TeX", b"FAIL  TeX"), "does not certify"),
         ("a home path in the script", "cmi9_checks.py", lambda s: s + b"# /" + b"Users/x\n", "home path in")]
w, line = run(); ok = w == "PASSED"; print("unaltered:", w, line)
for name, target, edit, why in twins:
    w, line = run(target, edit); ok &= w == "REFUSED" and why in line; print(f"{name}: {w}: {line}")
print(f"CMI9 twins: {len(twins)} of {len(twins)} refused, unaltered passes" if ok else "FAIL"); sys.exit(0 if ok else 1)
