#!/usr/bin/env python3
"""Build version 9 (errata only) of COVARIANT_MI_FIELD_THEORY. Publishes nothing. Without an argument it writes a draft in
this folder; with --final it writes the paper, its PDF and the metadata in the papers folder. Version 8 is read from the commit that deposited it; taking the block and the longer version line
out again must give it back byte for byte. The converter is the paper's own; one bold sigma that the version 8 PDF printed as
an empty box (Sec. 8, "21 sigma") is repaired on the way to TeX, not in the text. Usage: python3 cmi9_build.py [--final]      exit 0 only if every check passes
"""
import difflib
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "RGV7_rapidity_gap_errata"))
import rgv7_build as R                                    # noqa: E402  dropped(), words()

STEM, COMMIT, V8_MD5 = "COVARIANT_MI_FIELD_THEORY", "68057fce0c", ("8aaf8711af1c1ac2ebcd555575198614", "308c52574a5850088ba2fa028848c6c4")
WHEN = "2026-12-27"
OLD = "*Version 7 (2026-08-09); version 8 (2026-12-20, errata only). Changes from earlier versions are listed in §12.*\n"
NEW = "*Version 7 (2026-08-09); versions 8 (2026-12-20) and 9 (" + WHEN + "), errata only. Changes from earlier versions are listed in §12.*\n"
BEGIN, END = "<!-- v9 erratum begin -->\n", "<!-- v9 erratum end -->\n"
md5 = lambda b: hashlib.md5(b).hexdigest()
check, bad = R.check, R.bad


def v8(name):
    return subprocess.run(["git", "-C", os.path.join(HERE, "..", ".."), "show", COMMIT + ":opus_48_extended_research/papers/" + name],
                          capture_output=True, check=True).stdout


raw, rawpdf = v8(STEM + ".md"), v8("pdf/" + STEM + ".pdf")
check("the starting text and PDF are version 8 as Zenodo serves them", (md5(raw), md5(rawpdf)) == V8_MD5)
old = raw.decode()
block = open(os.path.join(HERE, "CMI9_BLOCK.md")).read().replace("{WHEN}", WHEN)
check("the version line occurs exactly once", old.count(OLD) == 1)
new = old.replace(OLD, NEW + "\n" + BEGIN + block + END)
i, j = new.index("\n" + BEGIN), new.index(END) + len(END)
check("without the block and the longer version line it is version 8, byte for byte", (new[:i] + new[j:]).replace(NEW, OLD) == old)
odd = [ln for ln in block.splitlines() if re.match(r"\s*(\(?(\d+|[A-Za-z]|[ivxlcdm]+)\)|#)\s", ln)]
check("no line of the block starts like a list item by accident", not odd, repr(odd) if odd else "")
check("the notices are numbered 1 to 6", re.findall(r"^(\d+)\. ", block, re.M) == list("123456"))
check("no formula of the block runs over a line end", all(ln.count("$") % 2 == 0 for ln in block.splitlines()))

spec = importlib.util.spec_from_file_location("conv", os.path.join(R.PAPERS, "build_covariant_mi_pdf.py"))
conv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(conv)
lost = R.dropped(conv, old)
print("symbols the version 8 PDF dropped:", " ".join("U+%04X" % ord(c) for c in lost) or "none")
SIG = r"\mathbf{21\sigma}"
check("the bold sigma to repair occurs once", new.count(SIG) == 1)
plain = conv.cleanmath
conv.cleanmath = lambda s: plain(s.replace(SIG, r"\mathbf{21}\symbf{\sigma}"))
left = R.dropped(conv, new)
check("no character of the paper or the block is dropped", not left, repr(left) if left else "")

FINAL = "--final" in sys.argv
if FINAL:
    src, out = os.path.join(R.PAPERS, STEM + ".md"), os.path.join(R.PAPERS, "pdf", STEM + ".pdf")
    mt = v8(STEM + ".zenodo.json").decode()
    say = open(os.path.join(HERE, "CMI9_DESCRIPTION.html")).read().strip(), open(os.path.join(HERE, "CMI9_NOTES_POINTER.txt")).read().strip() + " "
    at = ('"description": "', '"notes": "', '"version": "2026-12-20-v8"')
    check("the version 8 metadata is laid out as expected", all(mt.count(x) == 1 for x in at) and not any('"' in x or "\\" in x or "\n" in x for x in say))
    mt = mt.replace(at[0], at[0] + say[0]).replace(at[1], at[1] + say[1]).replace(at[2], '"version": "' + WHEN + '-v9"')
    m = json.loads(mt)["metadata"]
    check("the new metadata is valid and starts with the version 9 paragraph", m["description"].startswith("<p><strong>v9 (" + WHEN) and m["notes"].startswith("VERSION 9. "))
    open(os.path.join(R.PAPERS, STEM + ".zenodo.json"), "w").write(mt)
else:
    src, out = os.path.join(HERE, STEM + "_v9_DRAFT.md"), os.path.join(HERE, STEM + "_v9_DRAFT.pdf")
open(src, "w").write(new)
conv.SRC, conv.OUT = src, out
log = tempfile.NamedTemporaryFile("w+", suffix=".log", delete=False)
fd1, fd2, cwd = os.dup(1), os.dup(2), os.getcwd()
sys.stdout.flush()
os.chdir(tempfile.mkdtemp())
os.dup2(log.fileno(), 1), os.dup2(log.fileno(), 2)
try:
    conv.main()
    sys.stdout.flush()
finally:
    os.dup2(fd1, 1), os.dup2(fd2, 2)
    os.chdir(cwd)
check("TeX reports no missing glyph and no error", not re.search(r"could not represent|Missing character|^error", open(log.name).read(), re.M))
with tempfile.NamedTemporaryFile(suffix=".pdf") as f:
    f.write(rawpdf)
    f.flush()
    a = R.words(f.name)
b = R.words(out)
check("no stray dollar sign in the PDF", "$" not in b)
mark = "The theory in one box"
a, b = a[a.rindex(mark):], b[b.rindex(mark):]
check("no empty box is left in the text", "\ufffd" not in b and "\ufffd" in a, f"the version 8 PDF had {a.count(chr(0xfffd))}")
wa, wb = re.findall(r"[A-Za-z]{3,}", a), re.findall(r"[A-Za-z]{3,}", b)
sm = difflib.SequenceMatcher(None, wa, wb, autojunk=False)
h = [(" ".join(wa[i1:i2]), " ".join(wb[j1:j2])) for t, i1, i2, j1, j2 in sm.get_opcodes() if t != "equal"]
for x in h[:12]:
    print("   words differ:  version 8 PDF", repr(x[0]), "  new PDF", repr(x[1]))
# the table of Sec. 5.2 crosses a page in the version 8 PDF, so TeX prints its heading twice there
h = [x for x in h if x not in (("setting", ""), ("", "setting"))]
h = [x for x in h if x[0].replace(" ", "") != x[1].replace(" ", "")]      # a word that TeX broke at the foot of a page
check("the words after the block are those of the version 8 PDF", not h, f"{len(wa)} and {len(wb)} words, {len(h)} differences")
for p in (src, out):
    print("wrote", os.path.basename(p), os.path.getsize(p), "bytes, md5", md5(open(p, "rb").read()))
print("ALL CHECKS PASS" if not bad else f"{len(bad)} CHECK(S) FAILED")
sys.exit(1 if bad else 0)
