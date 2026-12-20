#!/usr/bin/env python3
"""CMPL12 false twins of the errata-only gates, for both records. Nothing on disk is changed: the kit's two readers (file on
disk, file at HEAD) are wrapped so that one file reads as altered and committed, and --prepare is run. Each twin must be
refused; the unaltered kit must pass.
  T1  a sentence added to the paper outside the marked erratum block
  T2  the erratum block no longer names Blanchet & Skordis's Sec. 4.3.3
  T3  a second paragraph slipped into the metadata description
  T4  the metadata version string not raised
Exit 0 when all eight are refused and both unaltered runs pass. No network; the deposit path is never run."""
import contextlib, importlib.util, io, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
def load():
    spec = importlib.util.spec_from_file_location("cmpl12", os.path.join(HERE, "CMPL12_publish.py")); K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K); return K
def run(key, target=None, edit=None):
    K = load(); rd0, head0 = K.rd, K.head
    if target:
        K.rd = lambda rel: edit(rd0(rel)) if rel == target else rd0(rel)
        K.head = lambda rel: edit(head0(rel)) if rel == target else head0(rel)
    out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out): K.gates(["--record", key, "--prepare"])
        return "PASSED", out.getvalue().strip().splitlines()[-1]
    except SystemExit as e: return "REFUSED", str(e.code)
ok = True
for key in ("FE", "CMI"):
    pin = json.load(open(os.path.join(HERE, f"{key}_previous_record_files.json")))
    md = [f["path"] for f in pin["files"] if f["changed_in_new_version"] and f["name"].endswith(".md")][0]; meta = pin["metadata_file"]
    start = pin["description_prev_start"].encode(); vn, vo = pin["new_version"].encode(), pin["version"].encode()
    twins = [("T1", md, lambda b: b.replace(b"\n## 1. ", b"\nAn added sentence.\n\n## 1. ", 1)),
             ("T2", md, lambda b: b.replace(b"4.3.3", b"4.3.9")),
             ("T3", meta, lambda b: b.replace(start, b"<p>An added paragraph.</p>" + start, 1)),
             ("T4", meta, lambda b: b.replace(b'"version": "' + vn + b'"', b'"version": "' + vo + b'"', 1))]
    w, line = run(key); print(f"{key} unaltered: {w}: {line}"); ok &= w == "PASSED"
    for name, target, edit in twins:
        w, line = run(key, target, edit); print(f"{key} {name} {os.path.basename(target)}: {w}: {line}"); ok &= w == "REFUSED"
print("CMPL12 twins:", "8/8 refused, both unaltered runs pass" if ok else "FAIL"); sys.exit(0 if ok else 1)
